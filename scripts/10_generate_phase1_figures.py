#!/usr/bin/env python3
"""
Module 10: Publication-Grade Phase 1 Figures (Figures 5-8, 300 DPI PNG + Vector SVG)
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna

Generates Figures 5-8 directly from verified deterministic CSV outputs in
terrestrial_cosmic_quantum_dna/data/ (zero hardcoded data arrays):
  - assets/fig5_fractal_globule_microdosimetry_and_rp_exclusion.{png,svg}
  - assets/fig6_osdr_spaceflight_noncoding_and_id8_audit.{png,svg}
  - assets/fig7_1000g_noncoding_id8_rigidity_audit.{png,svg}
  - assets/fig8_pelagic_drift_cores_10k_surrogates.{png,svg}
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
PROJ = PROJ_ROOT
DATA_DIR = PROJ / "data"
ASSETS_DIR = PROJ / "assets"
ASSETS_DIR.mkdir(parents=True, exist_ok=True)

# Nature Communications clean styling & Okabe-Ito colorblind-safe palette
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "savefig.dpi": 300,
    "svg.fonttype": "none",
})

C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#CC79A7"
C_AMBER = "#E69F00"
C_SKY = "#56B4E9"
C_DARK = "#2B2D42"
C_GRAY = "#7F8C8D"


def save_pair(fig: plt.Figure, stem: str) -> None:
    png = ASSETS_DIR / f"{stem}.png"
    svg = ASSETS_DIR / f"{stem}.svg"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(svg, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {png.name} ({png.stat().st_size:,} B) & {svg.name} ({svg.stat().st_size:,} B)")


# ---------------------------------------------------------------------------
# FIGURE 5: 3D Fractal-Globule Track Interception, Microdosimetry & RP Exclusion
# ---------------------------------------------------------------------------
def make_fig5() -> None:
    df_fg = pd.read_csv(DATA_DIR / "m6_fractal_globule_track_interception.csv")
    df_md = pd.read_csv(DATA_DIR / "m6_microdosimetry_vs_endogenous_baselines.csv")
    df_rp = pd.read_csv(DATA_DIR / "m6_radical_pair_exclusion_boundary.csv")

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    fig.subplots_adjust(wspace=0.34, top=0.84, bottom=0.18)

    # Panel A: 3D Polymer Track Interception
    ax = axes[0]
    order = ["Open_Random_Walk_Null", "Fractal_Globule_HiC", "Equilibrium_Globule_Null"]
    sub = df_fg.set_index("architecture").loc[order]
    labels = [
        f"Open Random\nWalk Null\n(hit {sub.loc['Open_Random_Walk_Null','track_hit_fraction_mean']*100:.0f}%)",
        f"Fractal Globule\n(P(s)~s⁻¹·¹⁹)\n(hit {sub.loc['Fractal_Globule_HiC','track_hit_fraction_mean']*100:.0f}%)",
        f"Equilibrium\nGlobule Null\n(hit {sub.loc['Equilibrium_Globule_Null','track_hit_fraction_mean']*100:.0f}%)",
    ]
    x = np.arange(len(order))
    w = 0.36
    b1 = ax.bar(
        x - w / 2, sub["mean_loci_per_hitting_track"], w,
        yerr=sub["sd_loci_per_hitting_track"], capsize=3,
        color=C_BLUE, edgecolor="black", linewidth=0.5, label="Loci / hitting track",
    )
    b2 = ax.bar(
        x + w / 2, sub["mean_distal_100kb_pairs_per_hit"], w,
        yerr=sub["sd_distal_100kb_pairs_per_hit"], capsize=3,
        color=C_ORANGE, edgecolor="black", linewidth=0.5, label="Distal (≥100 kb) pairs / hit",
    )
    for bar, err in zip(list(b1) + list(b2), list(sub["sd_loci_per_hitting_track"]) + list(sub["sd_distal_100kb_pairs_per_hit"])):
        h = bar.get_height() + err
        ax.text(bar.get_x() + bar.get_width() / 2, h + 1.2, f"{bar.get_height():.1f}", ha="center", va="bottom", fontsize=7.2)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.4)
    ax.set_ylabel("Mean count per hitting track (± SD, n=10)")
    ax.set_ylim(0, max(sub["mean_distal_100kb_pairs_per_hit"] + sub["sd_distal_100kb_pairs_per_hit"]) * 1.24)
    ax.set_title("A  3D Fractal-Globule Track Interception", loc="left", pad=8)
    fg_dist = float(sub.loc["Fractal_Globule_HiC", "mean_distal_100kb_pairs_per_hit"])
    rw_dist = float(sub.loc["Open_Random_Walk_Null", "mean_distal_100kb_pairs_per_hit"])
    eq_dist = float(sub.loc["Equilibrium_Globule_Null", "mean_distal_100kb_pairs_per_hit"])
    mwu_p = float(sub.loc["Open_Random_Walk_Null", "mwu_p_vs_fractal_distal_pairs"])
    fg_all = float(sub.loc["Fractal_Globule_HiC", "mean_distal_100kb_pairs_per_all_tracks"])
    rw_all = float(sub.loc["Open_Random_Walk_Null", "mean_distal_100kb_pairs_per_all_tracks"])
    mwu_all_p = float(sub.loc["Open_Random_Walk_Null", "mwu_p_vs_fractal_distal_pairs_all_tracks"])
    ax.annotate(
        f"Per hit: {fg_dist / rw_dist:.2f}× vs RW (p={mwu_p:.1e})\n"
        f"  {fg_dist / eq_dist:.2f}× vs Equil. Globule\n"
        f"Per incident track: {fg_all / rw_all:.2f}× vs RW\n"
        f"  (p={mwu_all_p:.3f}, NS; hits trade off)",
        xy=(1 + w / 2, fg_dist + 4),
        xytext=(-0.38, 43.0), fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F7F9FC", ec=C_BLUE, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.8),
    )
    ax.legend(loc="upper left", frameon=False, fontsize=7.0)

    # Panel B: Clustered DSBs/cell/yr vs Endogenous 40K Floor (log scale)
    ax = axes[1]
    reg_order = [
        ("Endogenous_14C_Intragenomic", "Endogenous ¹⁴C\n(0.15 atoms/cell)", C_GRAY),
        ("SeaLevel_GCR_Muons", "Sea-Level\nGCR Muons", C_SKY),
        ("SeaLevel_GCR_FastNeutrons", "Sea-Level\nFast Neutrons", C_BLUE),
        ("HighAlt_4500m_FastNeutrons", "4,500 m Altitude\nFast Neutrons", C_AMBER),
        ("Endogenous_40K_Beta_Floor", "Endogenous ⁴⁰K\nBeta Floor", C_DARK),
        ("LEO_ISS_GCR_HZE", "LEO / ISS\nGCR & Protons", C_ORANGE),
        ("DeepSpace_Mars_GCR_HZE", "Deep-Space / Mars\nGCR HZE Ions", "#A61C1C"),
    ]
    md_idx = df_md.set_index("regime_id")
    vals = [md_idx.loc[k, "clustered_DSB_per_cell_per_yr"] for k, _, _ in reg_order]
    ratios = [md_idx.loc[k, "ratio_to_40K_beta_floor"] for k, _, _ in reg_order]
    cols = [c for _, _, c in reg_order]
    ylabs = [lbl for _, lbl, _ in reg_order]
    y = np.arange(len(reg_order))
    floor_val = md_idx.loc["Endogenous_40K_Beta_Floor", "clustered_DSB_per_cell_per_yr"]
    ax.barh(y, vals, color=cols, edgecolor="black", linewidth=0.5, height=0.65)
    ax.axvline(floor_val, color=C_DARK, linestyle="--", linewidth=1.1, label="⁴⁰K beta floor (1.44×10⁻³)")
    ax.set_xscale("log")
    ax.set_xlim(1e-6, 18.0)
    for yi, v, r in zip(y, vals, ratios):
        tag = f"{r:.3g}×" if r < 10 else f"{r:.0f}×"
        ax.text(v * 1.25, yi, tag, va="center", ha="left", fontsize=7.2, fontweight="bold" if r >= 1 else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels(ylabs)
    ax.set_xlabel("Modeled clustered DSBs / cell / yr (log)")
    ax.set_title("B  Microdosimetry vs. Endogenous ⁴⁰K Floor", loc="left", pad=8)
    ax.legend(loc="lower right", frameon=False)

    # Panel C: Radical-Pair Spatial Exclusion Boundary
    ax = axes[2]
    r_nm = df_rp["separation_nm"].values
    eed_z = df_rp["eed_to_zeeman_ratio"].values
    oh_surv = df_rp["oh_survival_prob"].values

    ax.axvspan(0.3, 0.80, color="#FADBD8", alpha=0.55, label="Dipolar-locked (<0.8 nm)")
    ax.axvspan(0.80, 4.204, color="#FEF9E7", alpha=0.70, label="Dipolar > Zeeman (0.8–4.20 nm)")
    ax.axvspan(4.204, 4.39, color="#D5F5E3", alpha=0.90, label="Uncomp. window (4.20–4.39 nm)")
    ax.axvspan(4.39, 1200, color="#EAECEE", alpha=0.55, label="•OH-quenched (>4.39 nm)")

    l1, = ax.plot(r_nm, eed_z, color=C_ORANGE, marker="o", ms=3.5, lw=1.6, label="|2D|/ν_Z (50 μT)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.3, 1200)
    ax.set_ylim(1e-8, 1e4)
    ax.axhline(1.0, color=C_ORANGE, ls=":", lw=0.9)
    ax.axvline(4.204, color=C_ORANGE, ls="-.", lw=0.9)
    ax.axvline(4.39, color=C_TEAL, ls="--", lw=1.1)
    ax.set_xlabel("Spin-pair r_AB or •OH distance r_DNA (nm)")
    ax.set_ylabel("Axial dipolar / Zeeman ratio (50 μT)", color=C_ORANGE)
    ax.tick_params(axis="y", labelcolor=C_ORANGE)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    l2, = ax2.plot(r_nm, np.maximum(oh_surv, 1e-6), color=C_BLUE, marker="s", ms=3.2, lw=1.5, ls="-", label="•OH survival prob.")
    ax2.set_ylabel("•OH survival probability", color=C_BLUE)
    ax2.set_ylim(-0.04, 1.05)
    ax2.tick_params(axis="y", labelcolor=C_BLUE)
    ax.text(5.2, 220, "|2D|=ν_Z: 4.20 nm\nr_crit(•OH): 4.39 nm", fontsize=6.8, color=C_TEAL, fontweight="bold")
    ax.set_title("C  Radical-Pair Exclusion Boundaries", loc="left", pad=8)

    handles1, labels1 = ax.get_legend_handles_labels()
    handles2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(handles1 + handles2, labels1 + labels2, loc="lower left", fontsize=6.1, frameon=True, facecolor="white", framealpha=0.90)

    fig.suptitle("Figure 5: 3D Fractal-Globule Track Interception, Microdosimetry vs. Endogenous Floors, and Radical-Pair Exclusion",
                 fontsize=10.5, fontweight="bold", y=0.97)
    save_pair(fig, "fig5_fractal_globule_microdosimetry_and_rp_exclusion")


# ---------------------------------------------------------------------------
# FIGURE 6: Open NASA OSDR Spaceflight Chromatin, Brain DNA-Repair, & COSMIC ID8
# ---------------------------------------------------------------------------
def make_fig6() -> None:
    df_atac = pd.read_csv(DATA_DIR / "m7_osdr_noncoding_snatac_compartments.csv")
    df_rep = pd.read_csv(DATA_DIR / "m7_osdr_noncoding_indel_and_repair_audit.csv")
    df_id = pd.read_csv(DATA_DIR / "m7_cosmic_v34_id8_benchmark.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5))
    fig.subplots_adjust(wspace=0.36, top=0.84, bottom=0.18)

    # Panel A: OSD-570 Inspiration4 snATAC-seq Compartment Enrichment & chr22 Repeat Overlap
    ax = axes[0]
    sub = df_atac[df_atac["contrast_id"].isin(["I4-FP1", "I4-RP1"])].copy()
    comps = ["Coding_Exonic", "Proximal_Intergenic_le50kb", "Intronic", "Distal_Intergenic_gt50kb"]
    clabs = ["Coding\nExonic", "Proximal\nInterg.", "Intronic", "Distal\nInterg."]
    x = np.arange(len(comps))
    w = 0.36
    fp1 = sub[sub["contrast_id"] == "I4-FP1"].set_index("compartment").loc[comps]
    rp1 = sub[sub["contrast_id"] == "I4-RP1"].set_index("compartment").loc[comps]
    ax.bar(x - w / 2, fp1["enrichment_vs_territory"], w, color=C_BLUE, edgecolor="black", lw=0.5, label="I4-FP1 (Flight Post-1; 87.8% non-coding)")
    ax.bar(x + w / 2, rp1["enrichment_vs_territory"], w, color=C_SKY, edgecolor="black", lw=0.5, label="I4-RP1 (Recovery-1; 93.0% non-coding)")
    ax.axhline(1.0, color="black", ls="--", lw=0.8)
    for xi, v1, v2 in zip(x, fp1["enrichment_vs_territory"], rp1["enrichment_vs_territory"]):
        ax.text(xi - w / 2, v1 + 0.25, f"{v1:.2f}×", ha="center", va="bottom", fontsize=6.7)
        ax.text(xi + w / 2, v2 + 0.25, f"{v2:.2f}×", ha="center", va="bottom", fontsize=6.7)
    ax.set_xticks(x)
    ax.set_xticklabels(clabs)
    ax.set_ylabel("DAR enrichment vs. genomic territory (fold)")
    ax.set_ylim(0, max(fp1["enrichment_vs_territory"].max(), rp1["enrichment_vs_territory"].max()) * 1.24)
    ax.set_title("A  OSD-570 Spaceflight snATAC Compartments", loc="left", pad=8)
    ax.text(1.45, 7.6, "chr22 RepeatMasker overlap:\nI4-FP1: 90.0% | I4-RP1: 90.3%\n(vs. 51.9% genomic background)",
            fontsize=6.9, bbox=dict(boxstyle="round,pad=0.35", fc="#FEF9E7", ec=C_AMBER, lw=0.8))
    ax.legend(loc="upper right", frameon=False, fontsize=7.0)

    # Panel B: Multi-Mission ISS Mouse Brain DNA-Repair & Heterochromatin Volcano
    ax = axes[1]
    grp_col = {
        "cNHEJ_ID8_Pathway": C_ORANGE,
        "AltEJ_MMEJ": C_AMBER,
        "HR_Repair": C_BLUE,
        "Heterochromatin_Repeat_Guardian": C_TEAL,
        "Chromatin_Flavin_RP": C_PURPLE,
    }
    grp_lbl = {
        "cNHEJ_ID8_Pathway": "c-NHEJ (ID8)",
        "AltEJ_MMEJ": "Alt-EJ / MMEJ",
        "HR_Repair": "HR Repair",
        "Heterochromatin_Repeat_Guardian": "Heterochromatin",
        "Chromatin_Flavin_RP": "Flavin Spin (Cry/Lsd1)",
    }
    df_rep["neglog10p"] = -np.log10(np.maximum(df_rep["p_value"].astype(float), 1e-12))
    for g, col in grp_col.items():
        dg = df_rep[df_rep["pathway_group"] == g]
        sig_m = dg["panel_q_fdr"] < 0.05
        ax.scatter(dg.loc[~sig_m, "log2FC_flight_vs_ground"], dg.loc[~sig_m, "neglog10p"],
                   c=col, alpha=0.35, s=22, edgecolors="none")
        ax.scatter(dg.loc[sig_m, "log2FC_flight_vs_ground"], dg.loc[sig_m, "neglog10p"],
                   c=col, alpha=0.95, s=48, edgecolors="black", linewidths=0.7, label=grp_lbl[g])
    ax.axvline(0, color=C_GRAY, ls=":", lw=0.8)
    ax.axhline(-np.log10(0.05), color=C_GRAY, ls="--", lw=0.8)
    # Cleanly separated annotations for all 7 panel-FDR significant hits
    sig_hits = df_rep[df_rep["panel_q_fdr"] < 0.05].sort_values("p_value")
    label_specs = {
        ("Trp53bp1", "OSD-613_RRRM2_Brain_12week"): (0.05, -0.05, "left"),
        ("Cbx5", "OSD-613_RRRM2_Brain_12week"): (0.05, -0.15, "left"),
        ("Cry1", "OSD-612_RR10_Brain"): (0.05, 0.14, "left"),
        ("Rad51", "OSD-612_RR10_Brain"): (-0.02, -0.34, "left"),
        ("Cry2", "OSD-612_RR10_Brain"): (0.05, 0.14, "left"),
        ("Cry1", "OSD-613_RRRM2_Brain_12week"): (0.05, 0.18, "left"),
        ("Trim28", "OSD-612_RR10_Brain"): (-0.04, -0.34, "center"),
    }
    for _, r in sig_hits.iterrows():
        mtag = "RR10" if "612" in r["mission_cohort"] else "RRRM2"
        dx, dy, ha = label_specs.get((r["gene_symbol"], r["mission_cohort"]), (0.04, 0.1, "left"))
        ax.text(r["log2FC_flight_vs_ground"] + dx, r["neglog10p"] + dy,
                f"{r['gene_symbol']} ({mtag})", fontsize=6.7, fontweight="bold", ha=ha)
    ax.set_xlim(-1.12, 1.18)
    ax.set_ylim(-0.1, df_rep["neglog10p"].max() * 1.16)
    ax.set_xlabel("log₂FC (ISS Spaceflight vs. Ground Control)")
    ax.set_ylabel("-log₁₀(p-value)  [88 gene-mission tests]")
    ax.set_title("B  ISS Mouse Brain Repair & Flavin Audit", loc="left", pad=8)
    ax.legend(loc="upper left", fontsize=6.5, frameon=True, facecolor="white", framealpha=0.88)

    # Panel C: COSMIC v3.4 ID83 Reference Channel Decomposition (Top 6 Signatures)
    ax = axes[2]
    top6 = df_id.head(6).copy()
    y = np.arange(len(top6))[::-1]
    blunt = top6["blunt_5bp_Del_R0_frac"].values
    mh1 = top6["mh1_5bp_Del_M1_frac"].values
    mmej = top6["mmej_5bp_Del_M2plus_frac"].values
    other = np.maximum(0.0, 1.0 - blunt - mh1 - mmej)

    ax.barh(y, blunt, color="#A61C1C", edgecolor="black", lw=0.4, height=0.62, label="5:Del:R:0 (Blunt ≥5 bp)")
    ax.barh(y, mh1, left=blunt, color=C_ORANGE, edgecolor="black", lw=0.4, height=0.62, label="5:Del:M:1 (1-bp MH)")
    ax.barh(y, mmej, left=blunt + mh1, color=C_BLUE, edgecolor="black", lw=0.4, height=0.62, label="5:Del:M:2+ (MMEJ)")
    ax.barh(y, other, left=blunt + mh1 + mmej, color="#D5D8DC", edgecolor="black", lw=0.4, height=0.62, label="Other ID83 channels")
    for yi, tot in zip(y, blunt + mh1):
        ax.text(min(tot + 0.02, 0.80), yi, f"{tot*100:.1f}%", va="center", ha="left",
                fontsize=7.2, fontweight="bold" if tot > 0.3 else "normal",
                color="white" if tot > 0.45 else "black")
    ax.set_yticks(y)
    ax.set_yticklabels(top6["cosmic_id_signature"])
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("Fraction of COSMIC v3.4 ID83 probability mass")
    ax.set_title("C  COSMIC v3.4 ID83 Channel Specificity", loc="left", pad=8)
    ax.legend(loc="lower right", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.92)

    fig.suptitle("Figure 6: Open NASA OSDR Spaceflight Chromatin Remodeling, Brain DNA-Repair Shifts, and COSMIC ID8 Specificity",
                 fontsize=10.5, fontweight="bold", y=0.97)
    save_pair(fig, "fig6_osdr_spaceflight_noncoding_and_id8_audit")


# ---------------------------------------------------------------------------
# FIGURE 7: Open 1000 Genomes High-Coverage Non-Coding ID8 & Cutoff Rigidity Audit
# ---------------------------------------------------------------------------
def make_fig7() -> None:
    df_pop = pd.read_csv(DATA_DIR / "m8_1000g_population_rigidity_metadata.csv")
    df_comp = pd.read_csv(DATA_DIR / "m8_1000g_noncoding_vs_coding_id8_audit.csv")
    df_reg = pd.read_csv(DATA_DIR / "m8_1000g_rigidity_altitude_regression.csv")

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.6), gridspec_kw={"width_ratios": [1.0, 1.25, 1.05]})
    fig.subplots_adjust(wspace=0.58, top=0.82, bottom=0.18)

    # Panel A: Non-Coding vs Coding Purifying Selection Asymmetry (chr22 10.00 Mb)
    ax = axes[0]
    order = ["Coding_Exonic", "NonCoding_Repeat_Retrotransposon", "NonCoding_Unique_Intronic_Intergenic"]
    clabs = ["Coding\nExonic\n(0.21 Mb)", "Non-Coding\nRepeat/TE\n(4.56 Mb)", "Non-Coding\nUnique\n(5.23 Mb)"]
    sub = df_comp.set_index("compartment").loc[order]
    x = np.arange(len(order))
    cols = [C_GRAY, C_AMBER, C_BLUE]
    bars = ax.bar(x, sub["all_id8_per_Mb"], width=0.56, color=cols, edgecolor="black", lw=0.6)
    for xi, (b, mod3, n_id8) in enumerate(zip(bars, sub["all_id8_inframe_mod3_frac"], sub["all_id8_count"])):
        h = b.get_height()
        ax.text(xi, h + 4, f"{h:.1f}/Mb\n(n={int(n_id8)})\nmod3={mod3*100:.1f}%", ha="center", va="bottom", fontsize=6.9)
    ax.set_xticks(x)
    ax.set_xticklabels(clabs)
    ax.set_ylabel("ID8-like (blunt/M1 ≥5 bp) deletions / Mb")
    ax.set_ylim(0, sub["all_id8_per_Mb"].max() * 1.33)
    ax.set_title("A  Non-Coding Neutral Dosimeter (chr22)", loc="left", pad=10)
    c_reg = df_reg[df_reg["test_id"] == "Compartment_NonCoding_vs_Coding_ID8_Depletion"].iloc[0]
    ax.text(0.05, 134, f"Non-coding vs. Coding:\n{c_reg['spearman_rho']:.1f}× enrichment\n(p = {c_reg['controlled_p']:.2e})\nNeutral mod3 ≈ 33.3%",
            fontsize=7.0, bbox=dict(boxstyle="round,pad=0.35", fc="#EBF5FB", ec=C_BLUE, lw=0.8))

    # Panel B: Cutoff Rigidity Rc vs Rare Non-Coding ID8/1000-SNV across 26 Populations
    ax = axes[1]
    sp_col = {"EUR": C_BLUE, "EAS": C_TEAL, "SAS": C_PURPLE, "AFR": C_ORANGE, "AMR": C_AMBER}
    for sp, col in sp_col.items():
        ds = df_pop[df_pop["superpopulation"] == sp]
        sl_m = ds["sea_level_Rc_eligible"].astype(bool)
        ma_m = ds["moderate_altitude_flag"].astype(bool)
        pel_m = ds["population"] == "PEL"
        ax.scatter(ds.loc[sl_m, "cutoff_rigidity_Rc_GV"], ds.loc[sl_m, "nc_rare_id8_per_1000_snv"],
                   c=col, s=44, edgecolors="black", lw=0.5, label=sp, zorder=3)
        if ma_m.any():
            ax.scatter(ds.loc[ma_m, "cutoff_rigidity_Rc_GV"], ds.loc[ma_m, "nc_rare_id8_per_1000_snv"],
                       c=col, marker="^", s=62, edgecolors="black", lw=0.8, zorder=4)
        if pel_m.any():
            ax.scatter(ds.loc[pel_m, "cutoff_rigidity_Rc_GV"], ds.loc[pel_m, "nc_rare_id8_per_1000_snv"],
                       c="#A61C1C", marker="X", s=78, edgecolors="black", lw=0.8, zorder=5)
    for ptag, dx, dy, ha in [
        ("FIN", 0.35, 0.18, "left"), ("GBR", -0.25, -0.34, "center"), ("IBS", 0.35, -0.18, "left"),
        ("YRI", -0.55, 0.25, "right"), ("LWK", -0.45, 0.24, "right"), ("CLM", -0.45, 0.16, "right"),
        ("PEL", 0.40, 0.15, "left"), ("PUR", -0.35, 0.24, "right"), ("KHV", 0.30, -0.15, "left"),
    ]:
        row = df_pop[df_pop["population"] == ptag]
        if len(row) == 1:
            r = row.iloc[0]
            ax.text(r["cutoff_rigidity_Rc_GV"] + dx, r["nc_rare_id8_per_1000_snv"] + dy,
                    ptag, fontsize=6.7, fontweight="bold", ha=ha)
    r_row = df_reg[df_reg["test_id"] == "SeaLevel_Rc_vs_nc_rare_id8_per_1000_snv"].iloc[0]
    ax.set_xlabel("Geomagnetic vertical cutoff rigidity R_c (GV)")
    ax.set_ylabel("Rare (AC 2–10) NC ID8 per 1,000 rare SNVs")
    ax.set_xlim(0, 18.8)
    ax.set_ylim(4.55, 10.15)
    ax.set_title("B  Sea-Level Rigidity & Altitude Audit (n=26)", loc="left", pad=10)
    ax.text(0.45, 4.75, f"Controlled OLS (n=22 sea-level):\nβ = +{r_row['controlled_beta_per_GV']:.3f}/GV, p = {r_row['controlled_p']:.3f}\n(q = {r_row['geo_q_fdr']:.3f}; null vs. GCR pred.)\n▲ Mod. alt (1.3–1.5 km) | ✕ PEL (Lima)",
            fontsize=6.5, bbox=dict(boxstyle="round,pad=0.3", fc="#FDFEFE", ec=C_GRAY, lw=0.7))
    ax.legend(loc="upper left", ncol=5, bbox_to_anchor=(0.0, 1.01), columnspacing=0.8, handletextpad=0.3,
              fontsize=6.6, frameon=True, facecolor="white", framealpha=0.92)

    # Panel C: Within-Continent & Altitude Rate Ratios
    ax = axes[2]
    c_ids = [
        ("EUR_LowRc_FIN_GBR_vs_MidRc_IBS_TSI", "EUR Low vs Mid R_c\n(FIN+GBR vs IBS+TSI)"),
        ("EAS_MidRc_CHB_JPT_vs_HighRc_KHV_CDX_CHS", "EAS Mid vs High R_c\n(CHB+JPT vs Equat.)"),
        ("SAS_MidRc_PJL_vs_Equat_STU_ITU", "SAS Mid vs Equat. R_c\n(PJL vs STU+ITU)"),
        ("ModAlt_CLM_Medellin1495m_vs_PUR_SeaLevel", "Mod. Alt. Non-Hypoxic\n(CLM 1.5 km vs PUR)"),
        ("ModAlt_LWK_Webuye1520m_vs_YRI_ESN_SeaLevel", "Mod. Alt. Non-Hypoxic\n(LWK 1.5 km vs YRI/ESN)"),
        ("Quarantined_PEL_LimaSeaLevel_vs_CLM_PUR", "Quarantined PEL\n(Lima 150 m vs CLM/PUR)"),
    ]
    reg_i = df_reg.set_index("test_id")
    y = np.arange(len(c_ids))[::-1]
    rrs = [reg_i.loc[cid, "spearman_rho"] for cid, _ in c_ids]
    qvs = [reg_i.loc[cid, "geo_q_fdr"] for cid, _ in c_ids]
    ylabs = [lbl for _, lbl in c_ids]
    cols_c = [C_BLUE if r > 1.0 else C_ORANGE for r in rrs]
    cols_c[-1] = "#A61C1C"
    ax.axvline(1.0, color="black", ls="--", lw=0.9)
    ax.hlines(y, 1.0, rrs, color=cols_c, lw=2.0)
    ax.scatter(rrs, y, color=cols_c, s=55, edgecolors="black", lw=0.6, zorder=4)
    for yi, rr, q in zip(y, rrs, qvs):
        ax.text(max(rr, 1.0) + 0.04, yi, f"RR={rr:.2f} (q={q:.2f})", va="center", ha="left", fontsize=6.9)
    ax.set_yticks(y)
    ax.set_yticklabels(ylabs, fontsize=7.2)
    ax.set_xlim(0.65, 1.58)
    ax.set_xlabel("Rare non-coding ID8 / SNV rate ratio (RR)")
    ax.set_title("C  Within-Continent & Altitude Contrasts", loc="left", pad=10)

    fig.suptitle("Figure 7: Open 1000 Genomes High-Coverage Non-Coding ID8 Audit Across 2,590 Unrelated Founders (10 Mb chr22)",
                 fontsize=10.5, fontweight="bold", y=0.97)
    save_pair(fig, "fig7_1000g_noncoding_id8_rigidity_audit")


# ---------------------------------------------------------------------------
# FIGURE 8: High-Resolution Pelagic Drift Cores (ODP 983 & IODP U1308) 10k Surrogates
# ---------------------------------------------------------------------------
def make_fig8() -> None:
    df_sed = pd.read_csv(DATA_DIR / "m9_drift_core_sedimentation_bioturbation.csv")
    df_coh = pd.read_csv(DATA_DIR / "m9_mtm_coherence_10k_surrogates.csv")
    df_ev = pd.read_csv(DATA_DIR / "m9_reversal_window_event_audit.csv")

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 4.7), gridspec_kw={"width_ratios": [1.0, 1.15, 1.15]})
    fig.subplots_adjust(wspace=0.72, top=0.83, bottom=0.19)

    # Panel A: Bioturbation Time-Smearing Window vs 2,000-yr Excursion Threshold
    ax = axes[0]
    w_order = ["Full_Overlap", "Laschamp_Window_25_55ka", "Brunhes_Matuyama_720_820ka"]
    wlabs = ["Full Overlap\nRecord", "Laschamp\n(25–55 ka)", "Brunhes–Matuyama\n(720–820 ka)"]
    s983 = df_sed[df_sed["core_site"] == "ODP_Site_162_983_GardarDrift"].set_index("time_window").loc[w_order]
    su13 = df_sed[df_sed["core_site"] == "IODP_Site_303_U1308_NorthAtlantic"].set_index("time_window").loc[w_order]
    x = np.arange(len(w_order))
    w = 0.35
    ax.bar(x - w / 2, s983["bioturb_window_10cm_yr"], w, color=C_BLUE, edgecolor="black", lw=0.5, label="ODP 983 (Gardar Drift, 10 cm)")
    ax.bar(x + w / 2, su13["bioturb_window_10cm_yr"], w, color=C_TEAL, edgecolor="black", lw=0.5, label="IODP U1308 (N. Atlantic, 10 cm)")
    ax.axhline(2000.0, color="#A61C1C", ls="--", lw=1.1, label="Excursion resolution limit (2,000 yr)")
    for xi, v1, sr1, v2, sr2 in zip(x, s983["bioturb_window_10cm_yr"], s983["median_sed_rate_cm_per_ka"],
                                    su13["bioturb_window_10cm_yr"], su13["median_sed_rate_cm_per_ka"]):
        ax.text(xi - w / 2, v1 + 35, f"{v1:.0f} yr\n({sr1:.1f})", ha="center", va="bottom", fontsize=6.5)
        ax.text(xi + w / 2, v2 + 35, f"{v2:.0f} yr\n({sr2:.1f})", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks(x)
    ax.set_xticklabels(wlabs)
    ax.set_ylabel("Bioturbation window T_bioturb (yr; 10 cm)")
    ax.set_ylim(0, 2480)
    ax.set_title("A  Drift-Core Temporal Resolution Audit", loc="left", pad=8)
    ax.legend(loc="upper left", fontsize=6.6, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B: 10,000-Surrogate MTM Coherence (Primary Non-Orbital vs Positive Controls)
    ax = axes[1]
    show_rows = [
        ("ODP983_RPI_vs_U1308_RPI_GeomagneticPosCtrl", "NonOrbital_48_80ka", "POS: 983 vs U1308 RPI\n(48–80 ka)", C_TEAL),
        ("U1308_d18O_vs_ODP983_Npachyderma_OrbitalPosCtrl", "Eccentricity_85_120ka_Milankovitch", "POS: d18O vs N.pach.\n(100 ka Eccentricity)", C_BLUE),
        ("U1308_d18O_vs_ODP983_Npachyderma_OrbitalPosCtrl", "Obliquity_37_45ka_Milankovitch", "POS: d18O vs N.pach.\n(41 ka Obliquity)", C_BLUE),
        ("ODP983_RPI_vs_Npachyderma_pct", "NonOrbital_48_80ka", "983 RPI vs N.pach.\n(48–80 ka; best prim.)", C_ORANGE),
        ("IODP_U1308_RPI_vs_Benthic_d13C", "SubOrbital_2_15ka", "U1308 RPI vs d13C\n(2–15 ka)", C_ORANGE),
        ("IODP_U1308_RPI_vs_Biogenic_CaSr", "NonOrbital_48_80ka", "U1308 RPI vs Ca/Sr\n(48–80 ka)", C_ORANGE),
        ("ODP983_RPI_vs_PlankticForam_log1p", "SubOrbital_2_15ka", "983 RPI vs Foram\n(2–15 ka)", C_ORANGE),
    ]
    y = np.arange(len(show_rows))[::-1]
    obs_v, p95_v, p_v, q_v, labs, cols_b = [], [], [], [], [], []
    for pair, band, lbl, col in show_rows:
        r = df_coh[(df_coh["analysis_pair"] == pair) & (df_coh["freq_band"] == band)].iloc[0]
        obs_v.append(r["obs_mean_coh"])
        p95_v.append(r["surr10k_mean_p95"])
        p_v.append(r["p_mean_10k"])
        q_v.append(r["q_mean_fdr_primary"])
        labs.append(lbl)
        cols_b.append(col)
    ax.barh(y, obs_v, height=0.58, color=cols_b, edgecolor="black", lw=0.5, alpha=0.88, label="Observed mean MTM coherence")
    ax.scatter(p95_v, y, color="black", marker="|", s=140, linewidths=2.0, zorder=5, label="10,000-surrogate 95th pct")
    for yi, o, p95, p, q in zip(y, obs_v, p95_v, p_v, q_v):
        txt = f"p={p:.4f}" if pd.isna(q) else f"q={q:.2f}"
        ax.text(max(o, p95) + 0.025, yi, txt, va="center", ha="left", fontsize=6.8,
                fontweight="bold" if pd.isna(q) and p < 0.01 else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels(labs, fontsize=6.9)
    ax.set_xlim(0, 1.12)
    ax.set_xlabel("AR(1) pre-whitened MTM mean coherence")
    ax.set_title("B  MTM Coherence vs. 10,000 Surrogates", loc="left", pad=8)
    ax.legend(loc="lower right", fontsize=6.5, frameon=True, facecolor="white", framealpha=0.92)

    # Panel C: Laschamp (~41 ka) & Brunhes-Matuyama (~775 ka) Event Windows
    ax = axes[2]
    y = np.arange(len(df_ev))[::-1]
    ev_labs = []
    for _, r in df_ev.iterrows():
        ev_s = "Laschamp" if "Laschamp" in r["event_window"] else "B–M 775ka"
        pr_s = r["response_proxy"].replace("log1p_Planktic_Foram_per_g", "Foram").replace("N_pachyderma_sinistral_pct", "N.pach%").replace("Biogenic_Ca_Sr_ratio", "Ca/Sr").replace("Benthic_Cibicidoides_d13C", "d13C")
        st_s = "983" if "983" in r["core_site"] else "U1308"
        ev_labs.append(f"{ev_s}\n{st_s} {pr_s}")
    r_vals = df_ev["ar1_prewhitened_r"].values
    q_ev = df_ev["surrogate_q_fdr"].values
    z_rpi = df_ev["rpi_min_z_vs_bg"].values
    cols_e = [C_BLUE if "Laschamp" in e else C_PURPLE for e in df_ev["event_window"]]
    ax.axvline(0.0, color="black", ls="--", lw=0.8)
    ax.barh(y, r_vals, height=0.58, color=cols_e, edgecolor="black", lw=0.5)
    # Place every annotation cleanly to the right of max(0, rv) so nothing crosses the y-axis spine
    for yi, rv, qv, zr in zip(y, r_vals, q_ev, z_rpi):
        pos_x = max(rv, 0.0) + 0.015
        ax.text(pos_x, yi, f"r={rv:+.2f} (q={qv:.2f}; RPI {zr:.1f}σ)", va="center", ha="left", fontsize=6.6)
    ax.set_yticks(y)
    ax.set_yticklabels(ev_labs, fontsize=6.9)
    ax.set_xlim(-0.18, 0.36)
    ax.set_xlabel("AR(1) pre-whitened RPI–biogenic correlation r")
    ax.set_title("C  Laschamp & Brunhes–Matuyama Windows", loc="left", pad=8)

    fig.suptitle("Figure 8: High-Resolution North Atlantic Drift Cores (ODP 983 & IODP U1308) — Positive Controls vs. Null Paleomagnetic Coupling",
                 fontsize=10.5, fontweight="bold", y=0.97)
    save_pair(fig, "fig8_pelagic_drift_cores_10k_surrogates")


def main() -> None:
    print("=== Module 10: Generating Publication-Grade Phase 1 Figures (Figures 5-8) ===")
    make_fig5()
    make_fig6()
    make_fig7()
    make_fig8()


if __name__ == "__main__":
    main()
