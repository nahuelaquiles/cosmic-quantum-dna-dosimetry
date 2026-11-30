#!/usr/bin/env python3
"""
Module 9: High-Resolution Continuous Pelagic Drift Core Spectral Audit (ODP Site 983 & IODP Site U1308)
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna (read-only baselines: spaceflight_quantum_somatic_paper, cosci/run-2)

Evaluates verified open PANGAEA continuous North Atlantic drift-core records spanning the
Laschamp excursion (~41 ka) and Brunhes-Matuyama polarity reversal (~773-780 ka):
  - ODP Site 162-983 (Gardar Drift):
      * Relative paleointensity RPI (PANGAEA.808977; n=19,155; 4.6-1,528.1 ka)
      * Planktic foraminifera abundance, N. pachyderma (s) %, IRD, & local sedimentation rate
        (PANGAEA.904398; Barker et al. 2019; n=4,740; 0.06-805.1 ka)
  - IODP Site 303-U1308:
      * Relative paleointensity RPI (PANGAEA.808945; Hodell/Channell; n=10,763; 0.6-1,528.1 ka)
      * Benthic Cibicidoides d18O & d13C (PANGAEA.871936; Hodell & Channell 2016; n=6,877)
      * Scanning XRF biogenic carbonate Ca/Sr & detrital Si/Sr (PANGAEA.831743; Hodell et al. 2008; n=9,531)

Performs:
  1. Sedimentation rate & bioturbation time-smearing audit (T_bioturb = L_mix / S_sed for L_mix = 8, 10 cm).
  2. AR(1) pre-whitened & Milankovitch-conditioned (benthic d18O + 19/23/41/100 ka harmonic removal)
     Multi-Taper Method (MTM, DPSS NW=3, K=5) cross-spectral coherence benchmarked against
     10,000 phase-randomized Fourier surrogates (exact marginal spectrum preservation).
  3. Direct Laschamp (~41 ka) and Brunhes-Matuyama (~773-780 ka) reversal-window anomaly audit.

Writes:
  - terrestrial_cosmic_quantum_dna/data/m9_drift_core_sedimentation_bioturbation.csv
  - terrestrial_cosmic_quantum_dna/data/m9_mtm_coherence_10k_surrogates.csv
  - terrestrial_cosmic_quantum_dna/data/m9_reversal_window_event_audit.csv
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import signal, stats
from statsmodels.stats.multitest import multipletests

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
PROJ_DIR = PROJ_ROOT
DATA_DIR = PROJ_DIR / "data"
SCRATCH = (PROJ_ROOT / "raw_cache")
PANG_DIR = SCRATCH / "pangaea"
DATA_DIR.mkdir(parents=True, exist_ok=True)

SEED = 20261129
N_SURR = 10_000
DT_KA = 0.50  # 500-year uniform grid (coarser than native 80-250 yr spacing -> zero upsampling artifact)


def read_pangaea_tab(path: Path) -> pd.DataFrame:
    lines = path.read_text(errors="replace").splitlines()
    hdr = 0
    for i, ln in enumerate(lines[:300]):
        if ln.strip() == "*/":
            hdr = i + 1
            break
    return pd.read_csv(path, sep="\t", skiprows=hdr, low_memory=False)


def clean_series(df: pd.DataFrame, age_col: str, val_col: str) -> Tuple[np.ndarray, np.ndarray]:
    sub = df[[age_col, val_col]].copy()
    sub[age_col] = pd.to_numeric(sub[age_col], errors="coerce")
    sub[val_col] = pd.to_numeric(sub[val_col], errors="coerce")
    sub = sub.dropna().sort_values(age_col)
    # Collapse duplicate ages by mean
    sub = sub.groupby(age_col, as_index=False)[val_col].mean()
    return sub[age_col].values.astype(float), sub[val_col].values.astype(float)


def ar1_prewhiten(x: np.ndarray) -> Tuple[np.ndarray, float]:
    """Detrend, z-score, estimate lag-1 autocorrelation phi1, and return AR(1) pre-whitened residual."""
    x_dt = signal.detrend(x, type="linear")
    sd = float(np.std(x_dt))
    if sd > 0:
        x_dt = x_dt / sd
    phi1 = float(np.corrcoef(x_dt[:-1], x_dt[1:])[0, 1])
    phi1 = max(-0.99, min(0.99, phi1))
    res = x_dt[1:] - phi1 * x_dt[:-1]
    res = (res - np.mean(res)) / max(float(np.std(res)), 1e-12)
    return res, phi1


def remove_milankovitch_and_d18o(
    age_ka: np.ndarray,
    y: np.ndarray,
    d18o_grid: np.ndarray | None = None,
) -> np.ndarray:
    """
    Regress out exact Milankovitch orbital harmonics (19, 23, 41, 100 ka sin/cos terms)
    and optional core-matched benthic d18O (orbital ice-volume/climate control).
    """
    cols = [np.ones_like(age_ka)]
    for per in (19.0, 23.0, 41.0, 100.0):
        w = 2.0 * math.pi * age_ka / per
        cols.append(np.cos(w))
        cols.append(np.sin(w))
    if d18o_grid is not None:
        d = (d18o_grid - np.mean(d18o_grid)) / max(float(np.std(d18o_grid)), 1e-12)
        cols.append(d)
    X = np.column_stack(cols)
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    return resid


def mtm_coherence_vectorized(
    x_pw: np.ndarray,
    y_pw: np.ndarray,
    dt_ka: float = DT_KA,
    nw: float = 3.0,
    k_tapers: int = 5,
    n_surr: int = N_SURR,
    seed: int = SEED,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, Dict[str, float]]]:
    """
    Compute exact Multi-Taper Method (DPSS) magnitude-squared coherence C_xy^2(f) between
    AR(1) pre-whitened x_pw and y_pw, benchmarked against n_surr = 10,000 exact
    phase-randomized Fourier surrogates of x_pw (preserving exact power spectrum).
    """
    n = len(x_pw)
    tapers = signal.windows.dpss(n, NW=nw, Kmax=k_tapers)  # shape (K, n)
    freqs = np.fft.rfftfreq(n, d=dt_ka)                    # cycles / kyr
    n_f = len(freqs)

    # Observed tapered spectra
    Y_t = np.fft.rfft(tapers * y_pw[None, :], axis=1)      # (K, n_f)
    S_yy = np.sum(np.abs(Y_t) ** 2, axis=0)                # (n_f,)

    X_t = np.fft.rfft(tapers * x_pw[None, :], axis=1)      # (K, n_f)
    S_xx = np.sum(np.abs(X_t) ** 2, axis=0)
    S_xy = np.sum(X_t * np.conj(Y_t), axis=0)
    coh_obs = (np.abs(S_xy) ** 2) / np.maximum(S_xx * S_yy, 1e-30)

    # Define frequency bands (cycles / kyr = 1 / period_ka)
    bands = {
        "SubOrbital_2_15ka": (freqs >= 1.0 / 15.0) & (freqs <= 1.0 / 2.0),
        "Precession_19_25ka_Milankovitch": (freqs >= 1.0 / 25.0) & (freqs <= 1.0 / 19.0),
        "NonOrbital_26_36ka": (freqs >= 1.0 / 36.0) & (freqs <= 1.0 / 26.0),
        "Obliquity_37_45ka_Milankovitch": (freqs >= 1.0 / 45.0) & (freqs <= 1.0 / 37.0),
        "NonOrbital_48_80ka": (freqs >= 1.0 / 80.0) & (freqs <= 1.0 / 48.0),
        "Eccentricity_85_120ka_Milankovitch": (freqs >= 1.0 / 120.0) & (freqs <= 1.0 / 85.0),
    }

    obs_stats = {}
    for bname, mask in bands.items():
        vals = coh_obs[mask]
        if len(vals) == 0:
            obs_stats[bname] = {"mean": 0.0, "max": 0.0, "peak_period_ka": float("nan"), "n_bins": 0}
        else:
            pidx = int(np.argmax(vals))
            f_peak = float(freqs[mask][pidx])
            obs_stats[bname] = {
                "mean": float(np.mean(vals)),
                "max": float(np.max(vals)),
                "peak_period_ka": float(1.0 / f_peak) if f_peak > 0 else float("nan"),
                "n_bins": int(len(vals)),
            }

    # Exact 10,000 phase-randomized Fourier surrogates in vectorized batches of 250
    rng = np.random.default_rng(seed)
    X_fft = np.fft.rfft(x_pw)
    mag = np.abs(X_fft)
    n_pos = len(X_fft)
    is_even = (n % 2 == 0)

    ge_mean = {b: 0 for b in bands}
    ge_max = {b: 0 for b in bands}
    surr_mean_samples = {b: [] for b in bands}
    surr_max_samples = {b: [] for b in bands}

    batch_size = 250
    n_done = 0
    while n_done < n_surr:
        bs = min(batch_size, n_surr - n_done)
        phases = rng.uniform(0.0, 2.0 * math.pi, size=(bs, n_pos))
        phases[:, 0] = 0.0
        if is_even:
            phases[:, -1] = 0.0
        surr_fft = mag[None, :] * np.exp(1j * phases)
        surr_x = np.fft.irfft(surr_fft, n=n, axis=1)  # (bs, n)

        # Apply K DPSS tapers: (bs, K, n) -> rfft -> (bs, K, n_f)
        S_xx_b = np.zeros((bs, n_f), dtype=float)
        S_xy_b = np.zeros((bs, n_f), dtype=np.complex128)
        for k in range(k_tapers):
            Xk = np.fft.rfft(surr_x * tapers[k][None, :], axis=1)
            S_xx_b += np.abs(Xk) ** 2
            S_xy_b += Xk * np.conj(Y_t[k])[None, :]
        coh_b = (np.abs(S_xy_b) ** 2) / np.maximum(S_xx_b * S_yy[None, :], 1e-30)

        for bname, mask in bands.items():
            if not np.any(mask):
                continue
            sub_b = coh_b[:, mask]
            m_b = np.mean(sub_b, axis=1)
            mx_b = np.max(sub_b, axis=1)
            ge_mean[bname] += int(np.sum(m_b >= obs_stats[bname]["mean"]))
            ge_max[bname] += int(np.sum(mx_b >= obs_stats[bname]["max"]))
            surr_mean_samples[bname].append(m_b)
            surr_max_samples[bname].append(mx_b)
        n_done += bs

    out_bands = {}
    for bname in bands:
        sm = np.concatenate(surr_mean_samples[bname]) if surr_mean_samples[bname] else np.array([0.0])
        sx = np.concatenate(surr_max_samples[bname]) if surr_max_samples[bname] else np.array([0.0])
        out_bands[bname] = {
            "n_freq_bins": obs_stats[bname]["n_bins"],
            "obs_mean_coh": obs_stats[bname]["mean"],
            "surr_mean_p95": float(np.percentile(sm, 95)),
            "p_mean_10k": float((1 + ge_mean[bname]) / (n_surr + 1)),
            "obs_max_coh": obs_stats[bname]["max"],
            "peak_period_ka": obs_stats[bname]["peak_period_ka"],
            "surr_max_p95": float(np.percentile(sx, 95)),
            "p_max_10k": float((1 + ge_max[bname]) / (n_surr + 1)),
        }
    return freqs, coh_obs, out_bands


def audit_sedimentation_bioturbation(df_983_foram: pd.DataFrame, df_u1308_d18o: pd.DataFrame) -> pd.DataFrame:
    """Compute local sedimentation rate S_sed (cm/kyr) and bioturbation smoothing windows T_bioturb."""
    rows = []
    # ODP 983 direct SR [cm/ka] column
    d983 = df_983_foram[["Age [ka BP]", "SR [cm/ka]"]].apply(pd.to_numeric, errors="coerce").dropna().sort_values("Age [ka BP]")
    # IODP U1308 compute dz/dt from Depth comp r mean [rmcd] and Age [ka BP]
    du = df_u1308_d18o[["Age [ka BP]", "Depth comp r mean [rmcd]"]].apply(pd.to_numeric, errors="coerce").dropna().sort_values("Age [ka BP]")
    du = du.groupby("Age [ka BP]", as_index=False)["Depth comp r mean [rmcd]"].mean()
    # Smooth 20-pt finite difference to avoid micro-jitter
    step = 15
    ages_u = du["Age [ka BP]"].values
    depths_u = du["Depth comp r mean [rmcd]"].values
    sr_u = ((depths_u[step:] - depths_u[:-step]) * 100.0) / np.maximum(ages_u[step:] - ages_u[:-step], 1e-6)
    age_mid_u = 0.5 * (ages_u[step:] + ages_u[:-step])
    du_sr = pd.DataFrame({"age": age_mid_u, "sr": sr_u})
    du_sr = du_sr[(du_sr["sr"] > 0.5) & (du_sr["sr"] < 100.0)]

    windows = [
        ("Full_Overlap", 0.0, 1500.0),
        ("Laschamp_Window_25_55ka", 25.0, 55.0),
        ("Brunhes_Matuyama_720_820ka", 720.0, 820.0),
    ]
    for core, df_s, acol, scol in [
        ("ODP_Site_162_983_GardarDrift", d983, "Age [ka BP]", "SR [cm/ka]"),
        ("IODP_Site_303_U1308_NorthAtlantic", du_sr, "age", "sr"),
    ]:
        for wname, a0, a1 in windows:
            sub = df_s[(df_s[acol] >= a0) & (df_s[acol] <= a1)]
            if len(sub) < 3:
                continue
            med_sr = float(sub[scol].median())
            iqr_sr = float(sub[scol].quantile(0.75) - sub[scol].quantile(0.25))
            dt_nat_yr = float(np.median(np.diff(np.sort(sub[acol].unique()))) * 1000.0)
            tb_8cm_yr = (8.0 / med_sr) * 1000.0
            tb_10cm_yr = (10.0 / med_sr) * 1000.0
            rows.append({
                "core_site": core,
                "time_window": wname,
                "age_min_ka": round(float(sub[acol].min()), 2),
                "age_max_ka": round(float(sub[acol].max()), 2),
                "n_points": int(len(sub)),
                "median_sed_rate_cm_per_ka": round(med_sr, 2),
                "iqr_sed_rate_cm_per_ka": round(iqr_sr, 2),
                "median_native_dt_yr": round(dt_nat_yr, 1),
                "bioturb_window_8cm_yr": round(tb_8cm_yr, 1),
                "bioturb_window_10cm_yr": round(tb_10cm_yr, 1),
                "resolves_sub_2000yr": bool(tb_10cm_yr <= 2000.0),
            })
    df_out = pd.DataFrame(rows)
    df_out.to_csv(DATA_DIR / "m9_drift_core_sedimentation_bioturbation.csv", index=False)
    return df_out


def audit_reversal_event_windows(
    age_983_rpi: np.ndarray, val_983_rpi: np.ndarray,
    age_983_foram: np.ndarray, val_983_foram: np.ndarray,
    age_983_nps: np.ndarray, val_983_nps: np.ndarray,
    age_u_rpi: np.ndarray, val_u_rpi: np.ndarray,
    age_u_casr: np.ndarray, val_u_casr: np.ndarray,
    age_u_d13c: np.ndarray, val_u_d13c: np.ndarray,
) -> pd.DataFrame:
    """Direct reversal/excursion window audit around Laschamp (~41 ka) and Brunhes-Matuyama (~773-780 ka)."""
    events = [
        ("Laschamp_Excursion_41ka", 36.0, 46.0, 15.0, 70.0),
        ("Brunhes_Matuyama_Reversal_775ka", 765.0, 790.0, 725.0, 804.0),
    ]
    pairs = [
        ("ODP_983", "RPI", age_983_rpi, val_983_rpi, "log1p_Planktic_Foram_per_g", age_983_foram, np.log1p(np.maximum(val_983_foram, 0.0))),
        ("ODP_983", "RPI", age_983_rpi, val_983_rpi, "N_pachyderma_sinistral_pct", age_983_nps, val_983_nps),
        ("IODP_U1308", "RPI", age_u_rpi, val_u_rpi, "Biogenic_Ca_Sr_ratio", age_u_casr, val_u_casr),
        ("IODP_U1308", "RPI", age_u_rpi, val_u_rpi, "Benthic_Cibicidoides_d13C", age_u_d13c, val_u_d13c),
    ]
    rows = []
    rng = np.random.default_rng(SEED + 77)
    for ev_name, e0, e1, b0, b1 in events:
        grid = np.arange(b0, b1 + 1e-9, 0.25)
        for site, p_lbl, a_p, v_p, r_lbl, a_r, v_r in pairs:
            if a_p.min() > e0 or a_p.max() < e1 or a_r.min() > e0 or a_r.max() < e1:
                continue
            g0 = max(b0, a_p.min(), a_r.min())
            g1 = min(b1, a_p.max(), a_r.max())
            g = np.arange(g0, g1, 0.25)
            if len(g) < 40:
                continue
            rpi_g = np.interp(g, a_p, v_p)
            resp_g = np.interp(g, a_r, v_r)
            in_ev = (g >= e0) & (g <= e1)
            out_ev = ~in_ev
            rpi_min_ev = float(np.min(rpi_g[in_ev]))
            rpi_bg_mean = float(np.mean(rpi_g[out_ev]))
            rpi_bg_sd = max(float(np.std(rpi_g[out_ev])), 1e-9)
            rpi_med_bg = float(np.median(rpi_g[out_ev]))
            # Because Channell PANGAEA RPI series can be zero-centered / z-normalized, report exact SD drop
            rpi_min_z = float((rpi_min_ev - rpi_bg_mean) / rpi_bg_sd)

            # Biogenic proxy z-score during event window vs flanking background
            bg_mean = float(np.mean(resp_g[out_ev]))
            bg_sd = max(float(np.std(resp_g[out_ev])), 1e-9)
            ev_z_mean = float((np.mean(resp_g[in_ev]) - bg_mean) / bg_sd)
            ev_z_maxabs = float(np.max(np.abs((resp_g[in_ev] - bg_mean) / bg_sd)))

            # AR(1) pre-whitened lag-0 correlation across the window + 2000 phase-randomized surrogates
            x_pw, phi_x = ar1_prewhiten(rpi_g)
            y_pw, phi_y = ar1_prewhiten(resp_g)
            r_obs = float(np.corrcoef(x_pw, y_pw)[0, 1])
            X_f = np.fft.rfft(x_pw)
            mag = np.abs(X_f)
            ge = 0
            for _ in range(2000):
                ph = rng.uniform(0.0, 2.0 * math.pi, size=len(X_f))
                ph[0] = 0.0
                if len(x_pw) % 2 == 0:
                    ph[-1] = 0.0
                sx = np.fft.irfft(mag * np.exp(1j * ph), n=len(x_pw))
                if abs(float(np.corrcoef(sx, y_pw)[0, 1])) >= abs(r_obs):
                    ge += 1
            p_surr = float((1 + ge) / 2001)
            rows.append({
                "event_window": ev_name,
                "core_site": site,
                "response_proxy": r_lbl,
                "n_grid_0_25ka": int(len(g)),
                "rpi_min_in_event": round(rpi_min_ev, 4),
                "rpi_bg_median": round(rpi_med_bg, 4),
                "rpi_min_z_vs_bg": round(rpi_min_z, 4),
                "proxy_mean_z_in_event": round(ev_z_mean, 4),
                "proxy_max_abs_z_in_event": round(ev_z_maxabs, 4),
                "ar1_phi_rpi": round(phi_x, 4),
                "ar1_phi_proxy": round(phi_y, 4),
                "ar1_prewhitened_r": round(r_obs, 4),
                "surrogate_p_2k": round(p_surr, 5),
            })
    df_ev = pd.DataFrame(rows)
    if len(df_ev) > 0:
        _, qv, _, _ = multipletests(df_ev["surrogate_p_2k"].values, method="fdr_bh")
        df_ev["surrogate_q_fdr"] = qv
    df_ev.to_csv(DATA_DIR / "m9_reversal_window_event_audit.csv", index=False)
    return df_ev


def main() -> None:
    print("=== Module 9: ODP Site 983 & IODP Site U1308 Pelagic Drift-Core 10,000-Surrogate Spectral Audit ===")
    df_983_rpi = read_pangaea_tab(PANG_DIR / "ODP983_paleoint_matuyama_808977.tab")
    df_983_for = read_pangaea_tab(PANG_DIR / "ODP983_foram_IRD_904398.tab")
    df_u_rpi = read_pangaea_tab(PANG_DIR / "U1308_paleoint_808945.tab")
    df_u_iso = read_pangaea_tab(PANG_DIR / "U1308_benthic_d18O_871936.tab")
    df_u_xrf = read_pangaea_tab(PANG_DIR / "U1308_heinrich_XRF_831743/datasets/303-U1308_Ca_Si_ratio.tab")

    # 1. Sedimentation & bioturbation audit
    df_sed = audit_sedimentation_bioturbation(df_983_for, df_u_iso)
    print("\n--- TABLE 9.1: Sedimentation Rate & Bioturbation Window Audit ---")
    print(df_sed.to_markdown(index=False))

    # Clean paired series
    a983_rpi, v983_rpi = clean_series(df_983_rpi, "Age [ka BP]", "RPI")
    a983_for, v983_for = clean_series(df_983_for, "Age [ka BP]", "Foram plankt whole [#/g]")
    a983_nps, v983_nps = clean_series(df_983_for, "Age [ka BP]", "N. pachyderma s [%]")
    au_rpi, vu_rpi = clean_series(df_u_rpi, "Age [ka BP]", "RPI")
    au_d18o, vu_d18o = clean_series(df_u_iso, "Age [ka BP]", "Cibicidoides sp. δ18O [‰ PDB]")
    au_d13c, vu_d13c = clean_series(df_u_iso, "Age [ka BP]", "Cibicidoides sp. δ13C [‰ PDB]")
    au_casr, vu_casr = clean_series(df_u_xrf, "Age [ka BP]", "Ca/Sr")

    # 2. Full continuous MTM coherence vs 10,000 phase-randomized Fourier surrogates
    #    Primary tests: AR(1)-prewhitened + Milankovitch/d18O conditioned
    #    Positive controls: (a) cross-core geomagnetic RPI (ODP 983 vs IODP U1308, AR(1)-prewhitened)
    #                       (b) cross-core orbital climate-biology (U1308 d18O vs ODP 983 N. pachyderma %, AR(1)-prewhitened)
    analyses = [
        ("ODP983_RPI_vs_PlankticForam_log1p", "PRIMARY_PALEOMAG", a983_rpi, v983_rpi, a983_for, np.log1p(np.maximum(v983_for, 0.0)), True),
        ("ODP983_RPI_vs_Npachyderma_pct", "PRIMARY_PALEOMAG", a983_rpi, v983_rpi, a983_nps, v983_nps, True),
        ("IODP_U1308_RPI_vs_Biogenic_CaSr", "PRIMARY_PALEOMAG", au_rpi, vu_rpi, au_casr, vu_casr, True),
        ("IODP_U1308_RPI_vs_Benthic_d13C", "PRIMARY_PALEOMAG", au_rpi, vu_rpi, au_d13c, vu_d13c, True),
        ("ODP983_RPI_vs_U1308_RPI_GeomagneticPosCtrl", "GEOMAG_POS_CTRL", a983_rpi, v983_rpi, au_rpi, vu_rpi, False),
        ("U1308_d18O_vs_ODP983_Npachyderma_OrbitalPosCtrl", "ORBITAL_POS_CTRL", au_d18o, vu_d18o, a983_nps, v983_nps, False),
    ]

    coh_rows = []
    for idx_a, (aname, role, ax, vx, ay, vy, do_orbital_ctrl) in enumerate(analyses):
        t0 = max(ax.min(), ay.min(), au_d18o.min())
        t1 = min(ax.max(), ay.max(), au_d18o.max())
        grid = np.arange(math.ceil(t0 / DT_KA) * DT_KA, math.floor(t1 / DT_KA) * DT_KA + 1e-9, DT_KA)
        xg = np.interp(grid, ax, vx)
        yg = np.interp(grid, ay, vy)
        d18o_g = np.interp(grid, au_d18o, vu_d18o)

        if do_orbital_ctrl:
            xg_use = remove_milankovitch_and_d18o(grid, xg, d18o_g)
            yg_use = remove_milankovitch_and_d18o(grid, yg, d18o_g)
            conditioning = "Milankovitch_19_23_41_100ka_plus_d18O_removed"
        else:
            xg_use = xg
            yg_use = yg
            conditioning = "Unconditioned_Positive_Control"

        x_pw, phi_x = ar1_prewhiten(xg_use)
        y_pw, phi_y = ar1_prewhiten(yg_use)

        _, _, band_res = mtm_coherence_vectorized(
            x_pw, y_pw, dt_ka=DT_KA, nw=3.0, k_tapers=5, n_surr=N_SURR, seed=SEED + idx_a * 101
        )
        for bname, binfo in band_res.items():
            is_orb = "Milankovitch" in bname
            coh_rows.append({
                "analysis_pair": aname,
                "analysis_role": role,
                "conditioning": conditioning,
                "age_span_ka": f"{grid[0]:.1f}-{grid[-1]:.1f}",
                "n_uniform_pts": int(len(grid)),
                "dt_ka": DT_KA,
                "ar1_phi_x": round(phi_x, 4),
                "ar1_phi_y": round(phi_y, 4),
                "freq_band": bname,
                "is_milankovitch_band": is_orb,
                "n_freq_bins": binfo["n_freq_bins"],
                "obs_mean_coh": round(binfo["obs_mean_coh"], 5),
                "surr10k_mean_p95": round(binfo["surr_mean_p95"], 5),
                "p_mean_10k": round(binfo["p_mean_10k"], 6),
                "obs_max_coh": round(binfo["obs_max_coh"], 5),
                "peak_period_ka": round(binfo["peak_period_ka"], 2),
                "surr10k_max_p95": round(binfo["surr_max_p95"], 5),
                "p_max_10k": round(binfo["p_max_10k"], 6),
            })

    df_coh = pd.DataFrame(coh_rows)
    # Apply BH-FDR across all primary paleomagnetic tests (both mean & max)
    prim_mask = df_coh["analysis_role"] == "PRIMARY_PALEOMAG"
    df_coh["q_mean_fdr_primary"] = np.nan
    df_coh["q_max_fdr_primary"] = np.nan
    _, qm, _, _ = multipletests(df_coh.loc[prim_mask, "p_mean_10k"].values, method="fdr_bh")
    _, qx, _, _ = multipletests(df_coh.loc[prim_mask, "p_max_10k"].values, method="fdr_bh")
    df_coh.loc[prim_mask, "q_mean_fdr_primary"] = qm
    df_coh.loc[prim_mask, "q_max_fdr_primary"] = qx
    df_coh.to_csv(DATA_DIR / "m9_mtm_coherence_10k_surrogates.csv", index=False)

    print("\n--- TABLE 9.2: AR(1) Pre-Whitened MTM Coherence vs. 10,000 Fourier Surrogates (Non-Orbital + Positive Controls) ---")
    show_m = (
        ((df_coh["analysis_role"] == "PRIMARY_PALEOMAG") & (~df_coh["is_milankovitch_band"]))
        | ((df_coh["analysis_role"] == "GEOMAG_POS_CTRL") & (~df_coh["is_milankovitch_band"]))
        | ((df_coh["analysis_role"] == "ORBITAL_POS_CTRL") & (df_coh["is_milankovitch_band"]))
    )
    print(df_coh.loc[show_m, ["analysis_pair", "freq_band", "obs_mean_coh", "surr10k_mean_p95", "p_mean_10k", "q_mean_fdr_primary", "obs_max_coh", "peak_period_ka", "p_max_10k", "q_max_fdr_primary"]].to_markdown(index=False))

    # 3. Direct Laschamp & Brunhes-Matuyama reversal window audit
    df_ev = audit_reversal_event_windows(
        a983_rpi, v983_rpi, a983_for, v983_for, a983_nps, v983_nps,
        au_rpi, vu_rpi, au_casr, vu_casr, au_d13c, vu_d13c,
    )
    print("\n--- TABLE 9.3: Laschamp (~41 ka) & Brunhes-Matuyama (~775 ka) Event-Window Audit ---")
    print(df_ev[["event_window", "core_site", "response_proxy", "rpi_min_z_vs_bg", "proxy_mean_z_in_event", "ar1_prewhitened_r", "surrogate_p_2k", "surrogate_q_fdr"]].to_markdown(index=False))

    n_prim_nonorb = int(((df_coh["analysis_role"] == "PRIMARY_PALEOMAG") & (~df_coh["is_milankovitch_band"])).sum())
    n_pass_q05 = int(((df_coh["analysis_role"] == "PRIMARY_PALEOMAG") & (~df_coh["is_milankovitch_band"]) & (df_coh["q_mean_fdr_primary"] < 0.05)).sum())
    n_pass_p001 = int(((df_coh["analysis_role"] == "PRIMARY_PALEOMAG") & (~df_coh["is_milankovitch_band"]) & (df_coh["p_max_10k"] < 0.001)).sum())
    print(f"\nSUMMARY: Primary non-orbital tests={n_prim_nonorb} | q_mean<0.05: {n_pass_q05} | p_max<0.001: {n_pass_p001}")


if __name__ == "__main__":
    main()
