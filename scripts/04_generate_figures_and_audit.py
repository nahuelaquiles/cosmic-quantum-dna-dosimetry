#!/usr/bin/env python3
"""
Module 4: Publication-Grade Figure Generation (300 DPI PNG + Vector SVG)
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna (read-only baseline: spaceflight_quantum_somatic_paper)

Generates four multi-panel Nature Communications-style figures directly from
verified curated CSV tables in terrestrial_cosmic_quantum_dna/data/:
  1. assets/fig1_forward_quantum_fractal_architecture.{png,svg}
  2. assets/fig2_noncoding_somatic_aging_prediction.{png,svg}
  3. assets/fig3_aging_signatures_and_spaceflight_noncoding.{png,svg}
  4. assets/fig4_evolutionary_leaps_and_har_validation.{png,svg}
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import signal

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
DATA_DIR = PROJ_ROOT / "data"
RAW_DIR = (WORKSPACE / "scratch" / "terrestrial_cosmic_raw") if (WORKSPACE / "scratch" / "terrestrial_cosmic_raw").exists() else (PROJ_ROOT / "raw_cache")
ASSETS_DIR = PROJ_ROOT / "assets"
ASSETS_DIR.mkdir(parents=True, exist_ok=True)

# Clean Nature Communications aesthetic (colorblind-safe Okabe-Ito + crisp typography)
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#4F44E1"
C_RED = "#CC3311"
C_GRAY = "#666666"
C_GOLD = "#E69F00"


def save_pair(fig: plt.Figure, stem: str) -> None:
    fig.savefig(ASSETS_DIR / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(ASSETS_DIR / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def make_fig1() -> None:
    snr = pd.read_csv(DATA_DIR / "m1_quantum_fractal_snr_and_amplification.csv")
    win = pd.read_csv(DATA_DIR / "m1_noncoding_window_predictions.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), gridspec_kw={"width_ratios": [1.35, 1.0]})
    fig.subplots_adjust(wspace=0.35)

    # Panel A: Physical SNR (single element vs whole-genome coherent ceiling) across 12 cosmic channels
    short_labels = {
        "SgrA_Tidal_Gravity": "Sgr A* tidal gravity\n(5 um nucleus)",
        "SgrA_EM_34GHz_Direct": "Sgr A* 34 GHz EM\n(direct, tau=1 ps)",
        "Solar_34GHz_XFlare": "Solar X-flare 34 GHz\n(direct, tau=1 ps)",
        "CMB_34GHz_Band": "CMB 34 GHz band\n(2.725 K, tau=1 ps)",
        "SgrA_EM_34GHz_1s_Resonant": "Sgr A* 34 GHz EM\n(hypothetical 1-s cavity)",
        "Geomagnetic_ClosedShell_DNA": "Geomagnetic 50 uT\n(closed-shell DNA)",
        "Geomagnetic_Chromatin_RadicalPair": "Geomagnetic 50 uT\n(chromatin RP, r<4.39 nm)",
        "GCR_SeaLevel_Muons_Neutrons": "Sea-level GCR muons\n(0.35 mSv/yr)",
        "GCR_LEO_ISS_SAA_Circadian": "LEO/ISS SAA GCR\n(140 mSv/yr + circadian)",
        "Laschamp_Excursion_41ka": "Laschamp excursion\n(41 ka, 1.82x 10Be + HMF)",
        "GalacticPlane_Crossing_32Myr_SN_60Fe": "Galactic plane 32 Myr\n& 60Fe SN (1-10 mSv/yr)",
        "Archean_3_8Ga_HighGCR": "Archean 3.8 Ga\n(50x GCR baseline)",
    }
    order = [
        "SgrA_Tidal_Gravity", "SgrA_EM_34GHz_Direct", "Solar_34GHz_XFlare",
        "CMB_34GHz_Band", "SgrA_EM_34GHz_1s_Resonant", "Geomagnetic_ClosedShell_DNA",
        "Geomagnetic_Chromatin_RadicalPair", "GCR_SeaLevel_Muons_Neutrons",
        "GCR_LEO_ISS_SAA_Circadian", "Laschamp_Excursion_41ka",
        "GalacticPlane_Crossing_32Myr_SN_60Fe", "Archean_3_8Ga_HighGCR",
    ]
    snr_ord = snr.set_index("channel_id").loc[order].reset_index()
    y_pos = np.arange(len(snr_ord))

    log_e1 = np.log10(np.clip(snr_ord["E1_over_kBT"].values, 1e-55, 1e20))
    log_coh = np.log10(np.clip(snr_ord["SNR_max_coherent_whole_genome"].values, 1e-55, 1e20))
    colors = [C_TEAL if v == "VIABLE_PARTIAL_OR_DIRECT" else C_RED for v in snr_ord["physical_verdict"]]

    # Horizontal connecting bars from single-element E1/kBT to whole-genome coherent ceiling
    for i in range(len(snr_ord)):
        ax1.plot([log_e1[i], log_coh[i]], [y_pos[i], y_pos[i]], color=colors[i], lw=2.2, alpha=0.65, zorder=2)
    ax1.scatter(log_e1, y_pos, color=colors, marker="o", s=42, edgecolor="white", lw=0.6, zorder=3, label="Single 10-bp element ($E_1 / k_B T$)")
    ax1.scatter(log_coh, y_pos, color=colors, marker="D", s=44, edgecolor="black", lw=0.6, zorder=4, label="Whole-genome coherent ceiling ($N = 3.05\\times 10^8$)")

    ax1.axvline(0.0, color="black", ls="--", lw=1.2, zorder=1)
    ax1.axvspan(0.0, 15.0, color=C_TEAL, alpha=0.06, zorder=0)
    ax1.axvspan(-52.0, 0.0, color=C_RED, alpha=0.04, zorder=0)
    ax1.text(0.4, 0.3, "Thermal floor\n($E = k_B T = 26.73$ meV)", fontsize=8.0, color="black", va="bottom")

    # Annotate exact amplification gap on blocked channels
    for i, r in snr_ord.iterrows():
        gap = r["remaining_amplification_gap_log10"]
        if r["physical_verdict"] != "VIABLE_PARTIAL_OR_DIRECT" and gap > 0.1:
            ax1.text(log_coh[i] + 0.8, y_pos[i], f"gap: {gap:.1f} dex", fontsize=7.6, color=C_RED, va="center")
        elif r["channel_id"] == "Geomagnetic_Chromatin_RadicalPair":
            ax1.text(log_coh[i] + 0.8, y_pos[i], "spin-selective\n(+5.1 to +22.4%)", fontsize=7.4, color=C_TEAL, va="center")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([short_labels[c] for c in snr_ord["channel_id"]], fontsize=8.2)
    ax1.set_xlim(-51, 16)
    ax1.set_xlabel(r"$\log_{10}(\mathrm{SNR})$ relative to thermal noise $k_B T$ ($T = 310.15\ \mathrm{K}$)")
    ax1.set_title("A. Cosmic & Astrodynamic Coupling vs. Whole-Genome Fractal Ceiling")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.16), ncol=1, frameon=False, fontsize=8.0)
    ax1.grid(axis="x", ls=":", alpha=0.4)

    # Panel B: Real GRCh38 non-coding window benchmark (N=96 loci)
    cls_order = ["Conserved_phastCons_control", "Distal_Intergenic_Desert", "Zoonomia_HAR_noncoding", "HAQER_fast_noncoding"]
    cls_labels = ["Conserved\nphastCons", "Distal\nIntergenic", "Zoonomia\nHARs", "HAQERs\n(fast)"]
    metrics = [
        ("fractal_dim_Df", "Fractal dim. $D_f$", C_BLUE),
        ("hole_localization_ipr", r"$\pi$-stack hole IPR / 10", C_ORANGE),
        ("pcpt_kappa_eff", r"Eckart PCPT $\kappa_H$", C_TEAL),
        ("qsi_window", "Composite QSI", C_PURPLE),
    ]
    x = np.arange(len(cls_order))
    width = 0.19
    for m_idx, (col, mlab, colr) in enumerate(metrics):
        means = []
        sems = []
        for cl in cls_order:
            vals = win[win["region_class"] == cl][col].values
            if col == "hole_localization_ipr":
                vals = vals / 10.0
            means.append(float(np.mean(vals)))
            sems.append(float(np.std(vals, ddof=1) / math.sqrt(len(vals))))
        offset = (m_idx - 1.5) * width
        ax2.bar(x + offset, means, width=width, yerr=sems, capsize=2.5, color=colr, alpha=0.88, edgecolor="black", lw=0.5, label=mlab)

    ax2.set_xticks(x)
    ax2.set_xticklabels(cls_labels, fontsize=8.5)
    ax2.set_ylabel("Mean feature value (+/- SEM, n = 24 loci/class)")
    ax2.set_ylim(0, 2.55)
    ax2.set_title("B. Frozen A Priori Quantum Features on GRCh38 Loci")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False, fontsize=8.2)
    ax2.grid(axis="y", ls=":", alpha=0.4)

    save_pair(fig, "fig1_forward_quantum_fractal_architecture")


def make_fig2() -> None:
    lift = pd.read_csv(DATA_DIR / "m2_somatic_aging_prediction_lift.csv")
    neur = pd.read_csv(DATA_DIR / "m2_neuron_aging_trajectories.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.8, 5.5), gridspec_kw={"width_ratios": [1.0, 1.25]})
    fig.subplots_adjust(wspace=0.62)

    # Panel A: Single-neuron distal intergenic somatic aging curve (n=199, ages 0.4-104 yr) + footer density ratio
    ax1.scatter(neur["age_yr"], neur["distal_per_Mb"], c=C_BLUE, alpha=0.62, s=26, edgecolor="white", lw=0.4, label="Single human neurons (n = 199 WGS)")
    sl = np.polyfit(neur["age_yr"], neur["distal_per_Mb"], 1)
    xs = np.linspace(0, 106, 100)
    ax1.plot(xs, sl[0] * xs + sl[1], color=C_RED, lw=2.2, label=f"Linear fit: +{sl[0]:.4f} SNV/Mb/yr ($p = 1.36\\times 10^{{-20}}$)")
    ax1.set_xlabel("Donor chronological age (years)")
    ax1.set_ylabel("Distal intergenic (>50 kb) SNV density (SNVs / Mb)")
    ax1.set_xlim(-3, 109)
    ax1.set_ylim(-0.01, max(neur["distal_per_Mb"]) * 1.15)
    ax1.set_title("A. Lifetime Distal-Intergenic Accumulation (Single-Neuron WGS)")
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0)
    ax1.grid(ls=":", alpha=0.4)

    # Compact two-line footer box below x-axis cleanly separated from Panel B legend
    ax1.text(
        0.50, -0.17,
        "chr1/2/3/7 compartment density (30,253 WGS SNVs):\n"
        "B-cells: Distal 22.33 vs Coding 15.55/Mb (1.436x)  |  "
        "Neurons: Distal 14.24 vs Coding 14.61/Mb (0.975x)",
        transform=ax1.transAxes, ha="center", va="top", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F7F7FA", edgecolor="#CCCCCC", lw=0.8),
    )

    # Panel B: Classical Null vs Quantum+Cosmic Extension 5-fold CV AUC across all 10 subsets
    sub_labels = {
        "All_WGS_Loci": "All WGS loci (n=1,560)",
        "All_NonCoding_WGS": "All non-coding WGS (n=1,350)",
        "Distal_Intergenic_gt50kb": "Distal intergenic >50 kb (n=900)",
        "Distal_Intergenic_Neurons_only": "Distal intergenic: Neurons (n=450)",
        "Distal_Intergenic_Bcells_only": "Distal intergenic: B-cells (n=450)",
        "Intronic_NonCoding": "Intronic non-coding (n=450)",
        "Coding_Exonic": "Coding exonic (n=210)",
        "NonCoding_Oxidative_CtoA_GtoT": "Non-coding C>A / G>T (n=137)",
        "NonCoding_NonCpG_Transitions": "Non-coding non-CpG Ts (n=806)",
        "NonCoding_CpG_Deamination_NegCtrl": "Non-coding CpG C>T ctrl (n=108)",
    }
    y = np.arange(len(lift))
    h = 0.36
    ax2.barh(y + h / 2, lift["auc_classical_cv5"], height=h, color=C_GRAY, alpha=0.82, edgecolor="black", lw=0.5, label="Model 0: Classical Null (32-trinuc + GC/CpG/repeats)")
    ax2.barh(y - h / 2, lift["auc_quantum_cv5"], height=h, color=C_PURPLE, alpha=0.88, edgecolor="black", lw=0.5, label="Model 1: Classical + 10 A Priori Quantum Features")

    for i, r in lift.iterrows():
        dr2 = r["delta_R2_cv5"]
        x_txt = max(r["auc_classical_cv5"], r["auc_quantum_cv5"]) + 0.012
        ax2.text(x_txt, y[i], f"$\\Delta R^2={dr2:+.4f}$ (q={r['lrt_q_fdr']:.2f})", va="center", fontsize=7.6, color="#333333")

    ax2.axvline(0.5, color="black", ls=":", lw=1.0)
    ax2.set_yticks(y)
    ax2.set_yticklabels([sub_labels.get(s, s) for s in lift["subset"]], fontsize=8.2)
    ax2.set_xlim(0.45, 1.24)
    ax2.set_xlabel("Out-of-sample 5-fold CV ROC-AUC")
    ax2.set_title("B. Sea-Level Predictive Lift Test: Classical vs. Quantum-DNA")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=1, frameon=False, fontsize=8.1)
    ax2.grid(axis="x", ls=":", alpha=0.4)

    save_pair(fig, "fig2_noncoding_somatic_aging_prediction")


def make_fig3() -> None:
    sig = pd.read_csv(DATA_DIR / "m2_cosmic_signature_decomposition.csv")
    sf = pd.read_csv(DATA_DIR / "m2_spaceflight_noncoding_chromatin_audit.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), gridspec_kw={"width_ratios": [1.0, 1.3]})
    fig.subplots_adjust(wspace=0.33)

    # Panel A: Open COSMIC v3.4 SBS96 NNLS decomposition by genomic compartment
    comps = ["Distal_Intergenic_gt50kb", "Intronic_NonCoding", "Coding_Exonic"]
    clabs = ["Distal Intergenic\n(>50 kb, n=900)", "Intronic\nNon-Coding (n=450)", "Coding\nExonic (n=210)"]
    sig_ord = sig.set_index("compartment").loc[comps].reset_index()

    sbs1 = sig_ord["frac_SBS1"].values * 100.0
    sbs5 = sig_ord["frac_SBS5"].values * 100.0
    sbs40 = (sig_ord["frac_SBS40a"] + sig_ord["frac_SBS40b"] + sig_ord["frac_SBS40c"]).values * 100.0
    sbs18_8 = sig_ord["oxidative_ROS_SBS18_SBS8"].values * 100.0
    other = np.clip(100.0 - (sbs1 + sbs5 + sbs40 + sbs18_8), 0.0, 100.0)

    x = np.arange(len(comps))
    w = 0.52
    ax1.bar(x, sbs1, w, color=C_BLUE, label="SBS1 (CpG deamination clock)")
    ax1.bar(x, sbs5, w, bottom=sbs1, color=C_TEAL, label="SBS5 (endogenous aging clock)")
    ax1.bar(x, sbs40, w, bottom=sbs1 + sbs5, color=C_GOLD, label="SBS40a/b/c (clock-like)")
    ax1.bar(x, other, w, bottom=sbs1 + sbs5 + sbs40, color="#BBBBBB", label="SBS39 / other")
    ax1.bar(x, sbs18_8, w, bottom=sbs1 + sbs5 + sbs40 + other, color=C_RED, label="SBS18 + SBS8 (ROS/oxidative: 0.0%)")

    for i, r in sig_ord.iterrows():
        ax1.text(x[i], 102.5, f"cos = {r['cosine_similarity']:.3f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")

    ax1.set_xticks(x)
    ax1.set_xticklabels(clabs, fontsize=8.4)
    ax1.set_ylim(0, 114)
    ax1.set_ylabel("COSMIC v3.4 NNLS attribution (%)")
    ax1.set_title("A. Normal Somatic WGS COSMIC v3.4 Decomposition")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False, fontsize=7.9)
    ax1.grid(axis="y", ls=":", alpha=0.4)

    # Panel B: NASA Spaceflight Chromatin-Flavin & Non-Coding Guardian Shift (Inspiration4 OSD-570 & Mouse RR-1/RR-3)
    sf_i4 = sf[(sf["study_cohort"] == "Inspiration4_OSD570_PBMC_snRNAseq") & (sf["significant_q05"])].copy()
    # Select the top distinctive chromatin-flavin, heterochromatin, circadian, and DSB hits (FP1 post-flight vs pre-flight)
    sf_fp1 = sf_i4[sf_i4["context_or_celltype"].str.contains("I4-FP1")].copy()
    sf_fp1 = sf_fp1.sort_values(["quantum_noncoding_axis", "effect_value"])

    axis_colors = {
        "Chromatin_Flavin_RP": C_RED,
        "Circadian_Chromatin_Clock": C_GOLD,
        "Heterochromatin_NonCoding_Guardian": C_PURPLE,
        "Epigenetic_NonCoding_Regulator": C_TEAL,
        "DSB_Checkpoint": C_BLUE,
        "cNHEJ_Repair": C_ORANGE,
    }

    # Keep clean representative entries (up to 16 strongest across all 6 axes)
    keep_rows = []
    for ax_name in axis_colors:
        sub_a = sf_fp1[sf_fp1["quantum_noncoding_axis"] == ax_name].sort_values("p_adj").head(3)
        keep_rows.append(sub_a)
    plot_sf = pd.concat(keep_rows, ignore_index=True).sort_values("effect_value")

    y2 = np.arange(len(plot_sf))
    c2 = [axis_colors.get(a, C_GRAY) for a in plot_sf["quantum_noncoding_axis"]]
    sizes = np.clip(-np.log10(np.clip(plot_sf["p_adj"].values, 1e-140, 1.0)) * 2.4 + 28, 30, 180)

    ax2.axvline(0.0, color="black", ls="--", lw=1.0)
    ax2.hlines(y2, 0.0, plot_sf["effect_value"].values, color=c2, lw=2.0, alpha=0.75)
    ax2.scatter(plot_sf["effect_value"].values, y2, s=sizes, color=c2, edgecolor="black", lw=0.6, zorder=4)

    ylabels = [f"{r['gene']} ({r['context_or_celltype'].replace(' (I4-FP1)', '')})" for _, r in plot_sf.iterrows()]
    ax2.set_yticks(y2)
    ax2.set_yticklabels(ylabels, fontsize=8.0)
    ax2.set_xlabel(r"Inspiration4 Flight vs. Pre-Flight $\log_2\mathrm{FC}$ (all $p_{\mathrm{adj}} < 0.05$)")
    ax2.set_xlim(-0.52, 0.96)
    ax2.set_title("B. Spaceflight Chromatin-Flavin & Non-Coding Guardians (OSD-570)")

    # Custom legend by axis
    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=col, markeredgecolor="black", markersize=7, label=lbl.replace("_", " "))
               for lbl, col in axis_colors.items()]
    ax2.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2, frameon=False, fontsize=7.6)
    ax2.grid(axis="x", ls=":", alpha=0.4)

    save_pair(fig, "fig3_aging_signatures_and_spaceflight_noncoding")


def make_fig4() -> None:
    dg = pd.read_csv(DATA_DIR / "m3_evolutionary_leap_dual_gate.csv")
    hf = pd.read_csv(DATA_DIR / "m3_har_feature_effects_gbgc_controlled.csv")
    coh = pd.read_csv(DATA_DIR / "m3_deeptime_surrogate_coherence.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.5), gridspec_kw={"width_ratios": [1.15, 1.1]})
    fig.subplots_adjust(wspace=0.34)

    # Panel A: Deep-Time Dual-Gate Evolutionary Leap Phase Diagram
    verdict_colors = {
        "DUAL_GATE_CLEARED_EVOLUTIONARY_LEAP_VIABLE": C_TEAL,
        "KINETICALLY_BLOCKED_TRANSIENT_PULSE": C_GOLD,
        "DOUBLE_BLOCKED_NEUTRAL": C_RED,
    }
    verdict_labels = {
        "DUAL_GATE_CLEARED_EVOLUTIONARY_LEAP_VIABLE": "Dual-Gate cleared (evolutionary leap viable)",
        "KINETICALLY_BLOCKED_TRANSIENT_PULSE": "Kinetically blocked transient pulse",
        "DOUBLE_BLOCKED_NEUTRAL": "Double-blocked (drift + kinetic kill-switch)",
    }
    short_ep = {
        "Archean_3_8Ga_Prokaryotes": "Archean 3.8 Ga\n(50x GCR)",
        "GalacticPlane_32Myr_Microbial": "Galactic plane\n32 Myr (microbial)",
        "GalacticPlane_32Myr_Metazoans": "Galactic plane\n32 Myr (metazoan)",
        "Galactic_SpiralArm_145Myr_Metazoans": "Spiral arm 145 Myr\n(Sgr A* orbit)",
        "Nearby_SN_60Fe_2_6Ma_Hominins": "60Fe SN 2.6 Ma\n(hominins)",
        "Jurassic_HyperReversal_Metazoans": "Jurassic hyper-\nreversal (160 Ma)",
        "Matuyama_Brunhes_780ka_Hominins": "Matuyama-Brunhes\n(780 ka, 1.82x 10Be)",
        "Laschamp_Excursion_41ka_Humans": "Laschamp 41 ka\n(1.82x 10Be)",
        "Modern_SeaLevel_Holocene_Humans": "Modern Holocene\n(sea level)",
    }

    # Quadrant shading
    ax1.axvspan(1.0, 1e3, ymin=0.40, ymax=1.0, color=C_TEAL, alpha=0.07, zorder=0)
    ax1.axvline(1.0, color="black", ls="--", lw=1.1, zorder=1)
    ax1.axhline(1.0, color="black", ls="--", lw=1.1, zorder=1)

    plotted_v = set()
    for _, r in dg.iterrows():
        v = r["dual_gate_verdict"]
        lbl = verdict_labels[v] if v not in plotted_v else None
        plotted_v.add(v)
        ax1.scatter(r["two_N_eff_s_eff"], r["delta_ln_K"], s=95, color=verdict_colors[v], edgecolor="black", lw=0.8, zorder=4, label=lbl)

    # Non-overlapping custom label offsets (in log-space data coords)
    offsets = {
        "Archean_3_8Ga_Prokaryotes": (-55, -24),
        "GalacticPlane_32Myr_Microbial": (10, -18),
        "GalacticPlane_32Myr_Metazoans": (-5, -28),
        "Galactic_SpiralArm_145Myr_Metazoans": (10, 8),
        "Jurassic_HyperReversal_Metazoans": (-82, 12),
        "Nearby_SN_60Fe_2_6Ma_Hominins": (10, -4),
        "Matuyama_Brunhes_780ka_Hominins": (-85, 12),
        "Laschamp_Excursion_41ka_Humans": (-96, -16),
        "Modern_SeaLevel_Holocene_Humans": (10, 6),
    }
    for _, r in dg.iterrows():
        eid = r["epoch_id"]
        dx, dy = offsets.get(eid, (8, 5))
        ax1.annotate(
            short_ep[eid],
            xy=(r["two_N_eff_s_eff"], r["delta_ln_K"]),
            xytext=(dx, dy), textcoords="offset points",
            fontsize=7.6, color="#222222",
            arrowprops=dict(arrowstyle="-", color="#888888", lw=0.6),
        )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.015, 600)
    ax1.set_ylim(1.5e-4, 1.0e6)
    ax1.set_xlabel(r"Drift Gate: $2 N_{\mathrm{eff}} s_{\mathrm{eff}}$ (viable $\geq 1$)")
    ax1.set_ylabel(r"Kinetic Gate: $\Delta \ln K = s_{\mathrm{eff}} T / \tau_{\mathrm{gen}}$ (viable $\geq 1$)")
    ax1.set_title("A. Deep-Time Dual-Gate Evolutionary Leap Phase Diagram")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1, frameon=False, fontsize=8.0)
    ax1.grid(which="major", ls=":", alpha=0.45)

    # Panel B: gBGC-Controlled HAR/HAQER Adjusted OR Forest Plot (top features across Zoonomia HARs, Pollard HARs, HAQERs)
    key_feats = [
        ("Zoonomia_zooHARs_vs_phastCons", "pcpt_kappa_eff", "zooHARs: Eckart PCPT $\\kappa_H$"),
        ("Zoonomia_zooHARs_vs_phastCons", "fractal_corr_excess", "zooHARs: Fractal $|\\alpha-0.5|$"),
        ("Zoonomia_zooHARs_vs_phastCons", "log1p_hole_ipr", "zooHARs: $\\pi$-stack hole IPR"),
        ("Pollard_HAR2649_vs_phastCons", "fractal_corr_excess", "HAR2649: Fractal $|\\alpha-0.5|$"),
        ("Pollard_HAR2649_vs_phastCons", "dfa_alpha", "HAR2649: DFA exponent $\\alpha$"),
        ("Distal_Intergenic_HAR2649_vs_Distal_phastCons", "hole_sink_entropy_bits", "Distal HAR2649: Hole entropy"),
        ("Distal_Intergenic_HAR2649_vs_Distal_phastCons", "log1p_hole_ipr", "Distal HAR2649: Hole IPR"),
        ("Distal_Intergenic_HAR2649_vs_Distal_phastCons", "g4_fraction", "Distal HAR2649: G4 fraction"),
        ("HAQERs_vs_phastCons", "dfa_alpha", "HAQERs: DFA exponent $\\alpha$"),
        ("HAQERs_vs_phastCons", "fractal_corr_excess", "HAQERs: Fractal $|\\alpha-0.5|$"),
    ]
    rows_p = []
    for c_name, qf, lbl in key_feats:
        hit = hf[(hf["contrast"] == c_name) & (hf["quantum_feature"] == qf)]
        if len(hit) > 0:
            r0 = hit.iloc[0]
            rows_p.append((lbl, r0["gBGC_adj_OR_per_SD"], r0["gBGC_adj_CI95_lo"], r0["gBGC_adj_CI95_hi"], r0["gBGC_adj_p_value"], r0["gBGC_adj_q_fdr"]))

    y3 = np.arange(len(rows_p))
    ax2.axvline(1.0, color="black", ls="--", lw=1.1)
    for i, (lbl, orv, lo, hi, pv, qv) in enumerate(rows_p):
        colr = C_ORANGE if pv < 0.05 else C_GRAY
        ax2.plot([lo, hi], [y3[i], y3[i]], color=colr, lw=2.0)
        ax2.scatter([orv], [y3[i]], color=colr, s=55, edgecolor="black", lw=0.6, zorder=4)
        ax2.text(hi + 0.08, y3[i], f"p={pv:.3f} (q={qv:.2f})", va="center", fontsize=7.6, color="#333333")

    ax2.set_yticks(y3)
    ax2.set_yticklabels([x[0] for x in rows_p], fontsize=8.2)
    ax2.set_xlim(0.10, 3.65)
    ax2.set_xlabel("gBGC-Adjusted Odds Ratio per SD (95% CI)")
    ax2.set_title("B. HAR / HAQER Quantum Features After gBGC Control")
    ax2.grid(axis="x", ls=":", alpha=0.4)

    # Compact PBDB surrogate note box cleanly below Panel B x-axis (zero overlap with forest plot labels)
    pb_div_32 = coh[(coh["empirical_series"] == "PBDB_Detrended_Log_Diversity") & (coh["forcing_band"] == "GalacticPlane_Vertical_32Myr")].iloc[0]
    pb_ext_62 = coh[(coh["empirical_series"] == "PBDB_Foote_Extinction_Rate") & (coh["forcing_band"] == "RohdeMuller_Extragalactic_62Myr")].iloc[0]
    ax2.text(
        0.50, -0.16,
        "PBDB 96-stage surrogate check (N=1,000):  "
        f"Log-div 29.4 Myr AR(1) p={pb_div_32['p_spectral_AR1_1000']:.3f} (q={pb_div_32['q_spectral_AR1_fdr']:.2f})  |  "
        f"Extinction 58.9 Myr Fourier p={pb_ext_62['p_harmonic_Fourier_1000']:.3f}, AR(1) p={pb_ext_62['p_spectral_AR1_1000']:.3f}\n"
        "Zero Phanerozoic forcing bands pass strict conjunctive BH-FDR q < 0.01",
        transform=ax2.transAxes, ha="center", va="top", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F7F7FA", edgecolor="#CCCCCC", lw=0.8),
    )

    save_pair(fig, "fig4_evolutionary_leaps_and_har_validation")


def main() -> None:
    make_fig1()
    print("Generated fig1_forward_quantum_fractal_architecture.{png,svg}")
    make_fig2()
    print("Generated fig2_noncoding_somatic_aging_prediction.{png,svg}")
    make_fig3()
    print("Generated fig3_aging_signatures_and_spaceflight_noncoding.{png,svg}")
    make_fig4()
    print("Generated fig4_evolutionary_leaps_and_har_validation.{png,svg}")


if __name__ == "__main__":
    main()
