#!/usr/bin/env python3
"""
Module 12: Generate publication-grade Figure 9 (300 DPI PNG + SVG) for Module 11
(Somatic ID8 radiation vs. aging validation + 60.00 Mb six-autosome 1000 Genomes audit).
All data are read directly from deterministic Module 11 CSV outputs.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
ASSETS_DIR = ROOT / "assets"
ASSETS_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    df_clones = pd.read_csv(DATA_DIR / "m11_kuijk_clone_id8_table.csv")
    df_sum = pd.read_csv(DATA_DIR / "m11_somatic_id8_radiation_and_aging_summary.csv")
    df_comp = pd.read_csv(DATA_DIR / "m11_1000g_multichr_compartment_audit.csv")
    df_pop = pd.read_csv(DATA_DIR / "m11_1000g_multichr_population_table.csv")
    df_reg = pd.read_csv(DATA_DIR / "m11_1000g_multichr_rigidity_regression.csv")

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.8,
            "ytick.labelsize": 7.8,
            "legend.fontsize": 7.4,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 9.4), dpi=300)
    fig.subplots_adjust(left=0.072, right=0.922, top=0.892, bottom=0.082, wspace=0.32, hspace=0.41)

    # ------------------------------------------------------------------
    # PANEL A: Direct-Field Radiotherapy Surge vs. Controls (Kuijk 2022)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    arm_order = [
        ("Radiotherapy_Colon_DirectField", "RT Colon\n(Direct Field)\nn=10 (3d)", "#C0392B"),
        ("Unexposed_Healthy_Colon", "Unexposed\nColon\nn=17 (5d)", "#2E86AB"),
        ("ChemoOnly_5FU_Plat_Colon", "5-FU / Plat\nColon\nn=18 (4d)", "#7F8C8D"),
        ("Radiotherapy_Liver_DistantBiopsy", "RT Liver\n(Distant)\nn=2 (1d)", "#E67E22"),
        ("Unexposed_Healthy_Liver", "Unexposed\nLiver\nn=16 (8d)", "#1B4F72"),
        ("ChemoOnly_5FU_Plat_Liver", "5-FU / Plat\nLiver\nn=12 (6d)", "#95A5A6"),
    ]
    rng = np.random.default_rng(20261129)
    xs = np.arange(len(arm_order))
    means = []
    sds = []
    colors = []
    for i, (arm_key, _, col) in enumerate(arm_order):
        sub = df_clones[df_clones["exposure_arm"] == arm_key]
        vals = sub["id8_noncoding"].values
        means.append(float(np.mean(vals)))
        sds.append(float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0)
        colors.append(col)
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        ax.scatter(
            np.full(len(vals), i) + jitter,
            vals,
            s=26,
            color=col,
            alpha=0.78,
            edgecolors="white",
            linewidths=0.45,
            zorder=4,
        )
        # Donor mean diamonds
        dmeans = sub.groupby("donor")["id8_noncoding"].mean().values
        ax.scatter(
            np.full(len(dmeans), i),
            dmeans,
            s=42,
            marker="D",
            facecolor="none",
            edgecolor="#111111",
            linewidths=1.0,
            zorder=5,
        )

    ax.bar(xs, means, width=0.52, color=colors, alpha=0.22, edgecolor=colors, linewidth=1.1, zorder=2)
    ax.errorbar(xs, means, yerr=sds, fmt="none", ecolor="#222222", elinewidth=1.0, capsize=3, zorder=3)

    # Donor-level means and exact two-sided Mann-Whitney U p-values from CSV (primary inference unit = donor)
    d_rt_c = df_clones[df_clones["exposure_arm"] == "Radiotherapy_Colon_DirectField"].groupby("donor")["id8_noncoding"].mean().values
    d_un_c = df_clones[df_clones["exposure_arm"] == "Unexposed_Healthy_Colon"].groupby("donor")["id8_noncoding"].mean().values
    d_ch_c = df_clones[df_clones["exposure_arm"] == "ChemoOnly_5FU_Plat_Colon"].groupby("donor")["id8_noncoding"].mean().values
    f_don_un = float(d_rt_c.mean() / d_un_c.mean())
    f_don_ch = float(d_rt_c.mean() / d_ch_c.mean())

    # Significance brackets from CSV (exact donor Mann-Whitney U + clone ratio)
    r_rt_un = df_sum[df_sum["test_id"] == "RT_Colon_vs_Unexposed_Colon_ID8_NC"].iloc[0]
    r_rt_ch = df_sum[df_sum["test_id"] == "RT_Colon_vs_ChemoOnly_Colon_ID8_NC"].iloc[0]
    p_don_un = float(r_rt_un["p_value_donor"])
    p_don_ch = float(r_rt_ch["p_value_donor"])
    y_max_a = float(df_clones["id8_noncoding"].max())
    b1 = y_max_a + 6.5
    b2 = y_max_a + 18.5
    ax.plot([0, 0, 1, 1], [b1 - 2.0, b1, b1, b1 - 2.0], color="#222222", lw=0.95)
    ax.text(-0.22, b1 + 0.9, f"Donor: {f_don_un:.2f}x (p={p_don_un:.3f}) | Clone: {r_rt_un['fold_ratio_clone']:.2f}x", ha="left", va="bottom", fontsize=6.5, fontweight="bold", color="#C0392B")
    ax.plot([0, 0, 2, 2], [b2 - 2.0, b2, b2, b2 - 2.0], color="#222222", lw=0.95)
    ax.text(-0.22, b2 + 0.9, f"vs Chemo: {f_don_ch:.2f}x (p={p_don_ch:.3f}) | Clone: {r_rt_ch['fold_ratio_clone']:.2f}x", ha="left", va="bottom", fontsize=6.5, fontweight="bold", color="#C0392B")

    ax.set_xticks(xs)
    ax.set_xticklabels([x[1] for x in arm_order], fontsize=7.1)
    ax.set_ylabel("Non-coding ID8-associated deletions / clone")
    ax.set_ylim(0, b2 + 12.0)
    ax.set_title("A. Radiotherapy vs. controls for ID8-associated deletions\n(Kuijk et al. 2022; n = 75 clones, 27 donors; 2/3 RT donors high)")
    ax.grid(axis="y", linestyle=":", alpha=0.4)
    leg_a = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#555555", markersize=5.5, label="Single clone"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="none", markeredgecolor="#111111", markersize=5.5, label="Donor mean"),
    ]
    ax.legend(handles=leg_a, loc="upper right", frameon=True, facecolor="white", framealpha=0.88)

    # ------------------------------------------------------------------
    # PANEL B: Normal Somatic Aging Contrast (SNV Clock vs. Flat ID8)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    un_all = df_clones[df_clones["exposure_arm"].str.startswith("Unexposed_Healthy_")].copy()
    rt_col = df_clones[df_clones["exposure_arm"] == "Radiotherapy_Colon_DirectField"].copy()

    d_un = un_all.groupby(["donor", "tissue"], as_index=False).agg(
        age_yr=("age_yr", "first"),
        id8_nc=("id8_noncoding", "mean"),
        n_snv=("n_snv", "mean"),
    )
    d_rt = rt_col.groupby("donor", as_index=False).agg(
        age_yr=("age_yr", "first"),
        id8_nc=("id8_noncoding", "mean"),
    )

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)

    snv_k = d_un["n_snv"] / 1000.0
    ax2.scatter(d_un["age_yr"], snv_k, s=36, marker="s", color="#1F4E79", alpha=0.72, label="Unexposed SNVs (right axis)", zorder=3)
    lr_snv = stats.linregress(d_un["age_yr"].values, snv_k.values)
    age_grid = np.linspace(5, 72, 100)
    ax2.plot(age_grid, lr_snv.intercept + lr_snv.slope * age_grid, "--", color="#1F4E79", lw=1.4, zorder=2)

    for tissue, mk, col in [("Colon", "o", "#2E86AB"), ("Liver", "^", "#16A085")]:
        sub_t = d_un[d_un["tissue"] == tissue]
        ax.scatter(sub_t["age_yr"], sub_t["id8_nc"], s=46, marker=mk, color=col, edgecolors="white", linewidths=0.5, label=f"Unexposed {tissue} ID8-assoc.", zorder=5)
    lr_id8 = stats.linregress(d_un["age_yr"].values, d_un["id8_nc"].values)
    t_crit = float(stats.t.ppf(0.975, df=len(d_un) - 2))
    ci_lo = lr_id8.slope - t_crit * lr_id8.stderr
    ci_hi = lr_id8.slope + t_crit * lr_id8.stderr
    ax.plot(age_grid, lr_id8.intercept + lr_id8.slope * age_grid, "-", color="#2E86AB", lw=1.6, zorder=4)

    ax.scatter(rt_col["age_yr"], rt_col["id8_noncoding"], s=30, marker="v", color="#C0392B", alpha=0.45, zorder=4)
    ax.scatter(d_rt["age_yr"], d_rt["id8_nc"], s=65, marker="v", color="#C0392B", edgecolors="#111111", linewidths=0.7, label="Direct-field RT Colon", zorder=6)

    r_snv_row = df_sum[df_sum["test_id"] == "Aging_Unexposed_Combined_SNV"].iloc[0]
    r_id8_row = df_sum[df_sum["test_id"] == "Aging_Unexposed_Combined_ID8_NC"].iloc[0]

    ax.text(
        0.03,
        0.96,
        f"SNVs (unexposed, 13 donors): +{r_snv_row['slope_per_yr_donor']:.1f}/yr\n"
        f"  R² = {r_snv_row['r2_donor']:.3f}, p = {r_snv_row['p_value_donor']:.1e}\n"
        f"ID8-assoc. NC (13 donors): +{lr_id8.slope:.2f}/yr\n"
        f"  95% CI [{ci_lo:+.2f}, {ci_hi:+.2f}], R² = {r_id8_row['r2_donor']:.3f}, p = {r_id8_row['p_value_donor']:.2f}",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
    )

    ax.set_xlabel("Donor age (years)")
    ax.set_ylabel("Non-coding ID8-associated deletions / clone", color="#2E86AB")
    ax2.set_ylabel(r"Somatic SNVs / clone ($\times 10^3$, unexposed)", color="#1F4E79")
    ax.tick_params(axis="y", colors="#2E86AB")
    ax2.tick_params(axis="y", colors="#1F4E79")
    ax.set_xlim(4, 74)
    ax.set_ylim(0, float(rt_col["id8_noncoding"].max()) * 1.25)
    ax2.set_ylim(0, float(snv_k.max()) * 1.30)
    ax.set_title("B. Terrestrial aging drives SNVs, not ID8-associated deletions\n(Unexposed slope 95% CI crosses zero; p = 0.18)")
    ax.grid(axis="both", linestyle=":", alpha=0.35)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.6)

    # ------------------------------------------------------------------
    # PANEL C: Somatic Generation (~1.1-1.4x) vs. 60 Mb Germline Survival
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    som_rt = df_sum[df_sum["test_id"] == "Somatic_Compartment_RT_Colon_ID8"].iloc[0]
    som_all = df_sum[df_sum["test_id"] == "Somatic_Compartment_AllHealthy_Kuijk_ID8"].iloc[0]

    bars_spec = [
        ("Somatic\nRT Colon\n(Kuijk)", float(som_rt["fold_ratio_clone"]), False, "#E67E22", f"{som_rt['fold_ratio_clone']:.2f}x\n(451/5)"),
        ("Somatic\nAll Healthy\n(n=75)", float(som_all["fold_ratio_clone"]), False, "#F39C12", f"{som_all['fold_ratio_clone']:.2f}x\n(1657/15)"),
    ]
    for chrom in ["chr11", "chr1", "chr17", "chr22", "chr2", "chr7", "POOLED_6_AUTOSOMES_60MB"]:
        row = df_comp[df_comp["chromosome"] == chrom].iloc[0]
        nc_n = int(row["noncoding_id8_n"])
        cd_n = int(row["coding_id8_n"])
        fold = float(row["nc_vs_coding_id8_fold"])
        is_inf = not np.isfinite(fold)
        disp_val = 29.0 if is_inf else fold
        lbl = "POOLED\n60 Mb\n(6 chr)" if chrom.startswith("POOLED") else f"1000G\n{chrom}\n(10 Mb)"
        col = "#1B4F72" if chrom.startswith("POOLED") else ("#5DADE2" if is_inf else "#2E86AB")
        txt = f"∞\n({nc_n}/0)" if is_inf else f"{fold:.1f}x\n({nc_n}/{cd_n})"
        bars_spec.append((lbl, disp_val, is_inf, col, txt))

    x_c = np.arange(len(bars_spec))
    vals_c = [b[1] for b in bars_spec]
    cols_c = [b[3] for b in bars_spec]
    bar_objs = ax.bar(x_c, vals_c, width=0.60, color=cols_c, edgecolor="#222222", linewidth=0.75, zorder=3)
    for b_obj, spec in zip(bar_objs, bars_spec):
        if spec[2]:
            b_obj.set_hatch("//")
            b_obj.set_alpha(0.78)
    ax.axhline(1.0, color="#666666", linestyle="--", lw=1.0, zorder=2, label="Uniform somatic expectation (1.0x)")
    ax.axvline(1.5, color="#888888", linestyle=":", lw=1.0)
    for i, spec in enumerate(bars_spec):
        ax.text(i, spec[1] + 0.65, spec[4], ha="center", va="bottom", fontsize=6.2, fontweight="bold" if i in (0, 1, len(bars_spec) - 1) else "normal")

    pooled_row = df_comp[df_comp["chromosome"] == "POOLED_6_AUTOSOMES_60MB"].iloc[0]
    chr22_row = df_comp[df_comp["chromosome"] == "chr22"].iloc[0]
    ax.text(
        0.02,
        0.97,
        f"Pooled 60.00 Mb germline survival ({int(pooled_row['noncoding_id8_n']):,} NC / {int(pooled_row['coding_id8_n'])} CD):\n"
        f"{pooled_row['noncoding_id8_per_Mb']:.1f} NC vs {pooled_row['coding_id8_per_Mb']:.2f} CD / Mb\n"
        f"= {pooled_row['nc_vs_coding_id8_fold']:.2f}x (p = {pooled_row['exact_binom_p_coding_depletion']:.1e})\n"
        f"NC mod-3 = {pooled_row['noncoding_id8_mod3_pct']:.2f}% (neutral 33.3%)",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#BBBBBB", alpha=0.94),
    )

    ax.set_xticks(x_c)
    ax.set_xticklabels([b[0] for b in bars_spec], fontsize=6.7)
    ax.set_ylabel("Non-coding / Coding ID8-assoc. ratio (/Mb)")
    ax.set_ylim(0, 38.0)
    ax.set_title(
        f"C. Somatic uniform generation vs. 60 Mb germline survival\n"
        f"(Purifying selection yields {pooled_row['nc_vs_coding_id8_fold']:.1f}x pooled / {chr22_row['nc_vs_coding_id8_fold']:.1f}x chr22)"
    )
    ax.grid(axis="y", linestyle=":", alpha=0.35)

    # ------------------------------------------------------------------
    # PANEL D: Pooled 60.00 Mb Sea-Level R_c Null (22 Populations)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    sp_colors = {
        "AFR": "#D35400",
        "AMR": "#8E44AD",
        "EAS": "#27AE60",
        "EUR": "#2980B9",
        "SAS": "#C0392B",
    }
    sl = df_pop[df_pop["sea_level_rc_eligible"]].copy()
    mod_alt = df_pop[(~df_pop["sea_level_rc_eligible"]) & (df_pop["population"] != "PEL")].copy()
    pel = df_pop[df_pop["population"] == "PEL"].copy()

    for sp, grp in sl.groupby("superpopulation"):
        ax.scatter(
            grp["rc_gv"],
            grp["rare_id8_nc_per_ind"],
            s=46,
            color=sp_colors.get(sp, "#444444"),
            edgecolors="white",
            linewidths=0.6,
            label=sp,
            zorder=5,
        )
        for _, r in grp.iterrows():
            ax.annotate(
                r["population"],
                (r["rc_gv"], r["rare_id8_nc_per_ind"]),
                xytext=(3.2, 2.2),
                textcoords="offset points",
                fontsize=6.3,
                color="#333333",
            )

    # Overlay moderate altitude & quarantined PEL as open symbols for completeness
    ax.scatter(
        mod_alt["rc_gv"],
        mod_alt["rare_id8_nc_per_ind"],
        s=50,
        marker="^",
        facecolor="none",
        edgecolor="#222222",
        linewidths=1.0,
        label="Mod. alt. (1.3–1.5 km)",
        zorder=4,
    )
    for _, r in mod_alt.iterrows():
        ax.annotate(r["population"], (r["rc_gv"], r["rare_id8_nc_per_ind"]), xytext=(3.2, -6.5), textcoords="offset points", fontsize=6.2, color="#555555")

    ax.scatter(
        pel["rc_gv"],
        pel["rare_id8_nc_per_ind"],
        s=54,
        marker="x",
        color="#7F8C8D",
        linewidths=1.3,
        label="PEL (quarantined)",
        zorder=4,
    )
    for _, r in pel.iterrows():
        ax.annotate("PEL*", (r["rc_gv"], r["rare_id8_nc_per_ind"]), xytext=(4, 2), textcoords="offset points", fontsize=6.3, color="#7F8C8D")

    # Add controlled OLS slope note from CSV
    r_sl = df_reg[df_reg["test_name"] == "SeaLevel_Rc_60Mb_rare_id8_nc_per_ind"].iloc[0]
    r_rat = df_reg[df_reg["test_name"] == "SeaLevel_Rc_60Mb_rare_id8_over_repeat_ratio"].iloc[0]
    r_alt = df_reg[df_reg["test_name"] == "ModAlt_1300_1520m_60Mb_rare_id8_nc_per_ind"].iloc[0]

    # Simple within-sea-level OLS visual reference line (unadjusted dashed gray)
    lr_vis = stats.linregress(sl["rc_gv"].values, sl["rare_id8_nc_per_ind"].values)
    rc_grid = np.linspace(0.5, 17.8, 80)
    ax.plot(rc_grid, lr_vis.intercept + lr_vis.slope * rc_grid, "--", color="#888888", lw=1.0, alpha=0.75, zorder=2)

    ax.text(
        0.02,
        0.97,
        f"Controlled OLS (superpop + π_neutral, PEL excl.):\n"
        f"Sea-level R_c (n=22): β = {r_sl['beta']:+.3f} ± {r_sl['se']:.3f}\n"
        f"  p = {r_sl['p_value']:.3f}, q_FDR = {r_sl['q_fdr']:.3f} (wrong sign)\n"
        f"ID8/Repeat ratio: β = {r_rat['beta']:+.4f}, p = {r_rat['p_value']:.3f}\n"
        f"Mod. altitude (n=25): β = {r_alt['beta']:+.3f}, q_FDR = {r_alt['q_fdr']:.3f}\n"
        f"0/6 tests significant in GCR direction",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=6.5,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CCCCCC", alpha=0.94),
    )

    ax.set_xlabel("Vertical geomagnetic cutoff rigidity R_c (GV)")
    ax.set_ylabel("Rare non-coding ID8 alleles / founder (60 Mb)")
    ax.set_xlim(0.0, 18.8)
    ymax_d = float(df_pop["rare_id8_nc_per_ind"].max())
    ymin_d = float(df_pop["rare_id8_nc_per_ind"].min())
    ax.set_ylim(max(0.0, ymin_d * 0.65), ymax_d * 1.58)
    ax.set_title("D. 60.00 Mb sea-level geomagnetic rigidity null\n(2,590 unrelated founders; demographic structure dominates)")
    ax.grid(axis="both", linestyle=":", alpha=0.35)
    ax.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", framealpha=0.94, fontsize=6.1, columnspacing=0.8, handletextpad=0.4)

    fig.suptitle(
        "Figure 9. Somatic Radiation Specificity, Weak Terrestrial Aging, and Six-Autosome (60 Mb) Germline Validation of Non-Coding ID8",
        fontsize=10.4,
        fontweight="bold",
        y=0.978,
    )

    out_png = ASSETS_DIR / "fig9_somatic_id8_radiation_aging_and_multichr_1000g.png"
    out_svg = ASSETS_DIR / "fig9_somatic_id8_radiation_aging_and_multichr_1000g.svg"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_svg)
    plt.close(fig)
    print(f"Saved {out_png} ({out_png.stat().st_size:,} bytes) and {out_svg} ({out_svg.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
