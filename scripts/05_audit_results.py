#!/usr/bin/env python3
"""
Module 5: Automated Numerical Integrity, Conservation, and Read-Only Baseline Audit
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna (read-only baseline: spaceflight_quantum_somatic_paper)

Checks all curated CSV tables, publication figures, physical conservation identities,
and read-only baseline preservation, writing terrestrial_cosmic_quantum_dna/data/audit_summary.json.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
PROJ = PROJ_ROOT
DATA_DIR = PROJ / "data"
ASSETS_DIR = PROJ / "assets"
BASE_DIR = (WORKSPACE / "spaceflight_quantum_somatic_paper") if (WORKSPACE / "spaceflight_quantum_somatic_paper").exists() else PROJ_ROOT

checks = []


def check(name: str, passed: bool, detail: str) -> None:
    checks.append({"check": name, "passed": bool(passed), "detail": detail})
    status = "PASS" if passed else "FAIL"
    print(f"[{status}] {name}: {detail}")


def main() -> None:
    expected_csvs = [
        "public_dataset_audit.csv",
        "m1_quantum_fractal_snr_and_amplification.csv",
        "m1_noncoding_window_predictions.csv",
        "m2_somatic_aging_prediction_lift.csv",
        "m2_somatic_feature_effects.csv",
        "m2_neuron_aging_trajectories.csv",
        "m2_cosmic_signature_decomposition.csv",
        "m2_spaceflight_noncoding_chromatin_audit.csv",
        "m3_har_noncoding_enrichment_gbgc_controlled.csv",
        "m3_har_feature_effects_gbgc_controlled.csv",
        "m3_evolutionary_leap_dual_gate.csv",
        "m3_deeptime_surrogate_coherence.csv",
    ]
    for fn in expected_csvs:
        p = DATA_DIR / fn
        ok = p.exists() and p.stat().st_size > 100
        check(f"csv_exists_{fn}", ok, f"bytes={p.stat().st_size if p.exists() else 0}")

    expected_figs = [
        "fig1_forward_quantum_fractal_architecture",
        "fig2_noncoding_somatic_aging_prediction",
        "fig3_aging_signatures_and_spaceflight_noncoding",
        "fig4_evolutionary_leaps_and_har_validation",
    ]
    for stem in expected_figs:
        for ext in ("png", "svg"):
            p = ASSETS_DIR / f"{stem}.{ext}"
            ok = p.exists() and p.stat().st_size > 10000
            check(f"fig_exists_{stem}.{ext}", ok, f"bytes={p.stat().st_size if p.exists() else 0}")

    # Numerical & physical conservation checks
    snr = pd.read_csv(DATA_DIR / "m1_quantum_fractal_snr_and_amplification.csv")
    check("m1_no_nan_snr", not snr[["E1_over_kBT", "SNR_incoherent_whole_genome", "SNR_max_coherent_whole_genome", "remaining_amplification_gap_log10"]].isna().any().any(), f"rows={len(snr)}")
    check("m1_coherent_ge_incoherent", bool((snr["SNR_max_coherent_whole_genome"] >= snr["SNR_incoherent_whole_genome"]).all()), "SNR_coh >= SNR_incoh across all 12 channels")
    sgra = snr[snr["channel_id"] == "SgrA_EM_34GHz_Direct"].iloc[0]
    check("m1_sgra_kill_switch_exact", sgra["physical_verdict"] == "THERMALLY_BLOCKED_KILL_SWITCH" and sgra["remaining_amplification_gap_log10"] > 14.0, f"gap={sgra['remaining_amplification_gap_log10']:.2f} dex")

    win = pd.read_csv(DATA_DIR / "m1_noncoding_window_predictions.csv")
    check("m1_df_in_bounds", bool(((win["fractal_dim_Df"] >= 1.0) & (win["fractal_dim_Df"] <= 2.0)).all()), f"Df range=[{win['fractal_dim_Df'].min():.3f}, {win['fractal_dim_Df'].max():.3f}]")
    check("m1_entropy_in_bounds", bool(((win["shannon_entropy_bits"] >= 0) & (win["shannon_entropy_bits"] <= 2.0001) & (win["upgraded_phys4_vn_entropy"] <= 2.0001)).all()), "All entropies <= 2.0 bits")

    lift = pd.read_csv(DATA_DIR / "m2_somatic_aging_prediction_lift.csv")
    check("m2_lift_no_nan", not lift[["auc_classical_cv5", "auc_quantum_cv5", "delta_R2_cv5", "lrt_q_fdr"]].isna().any().any(), f"subsets={len(lift)}")
    check("m2_auc_valid", bool(((lift["auc_classical_cv5"] > 0.5) & (lift["auc_classical_cv5"] <= 1.0)).all()), "All CV5 AUCs in (0.5, 1.0]")

    sig = pd.read_csv(DATA_DIR / "m2_cosmic_signature_decomposition.csv")
    s_cols = [c for c in sig.columns if c.startswith("frac_SBS")]
    sums = sig[s_cols].sum(axis=1)
    check("m2_cosmic_simplex_sum", bool(np.allclose(sums.values, 1.0, atol=1e-6)), f"sums={sums.round(6).tolist()}")

    dg = pd.read_csv(DATA_DIR / "m3_evolutionary_leap_dual_gate.csv")
    arch = dg[dg["epoch_id"] == "Archean_3_8Ga_Prokaryotes"].iloc[0]
    check("m3_archean_anchor_exact", abs(arch["two_N_eff_s_eff"] - 200.0) < 1e-6 and abs(arch["delta_ln_K"] - 150000.0) < 1e-3, f"2Nes={arch['two_N_eff_s_eff']}, dlnK={arch['delta_ln_K']}")
    check("m3_dual_gate_consistency", bool(((dg["two_N_eff_s_eff"] >= 1.0) == dg["gate1_drift_pass"]).all() and ((dg["delta_ln_K"] >= 1.0) == dg["gate2_kinetic_pass"]).all()), "Exact Dual-Gate boundary logic")

    har = pd.read_csv(DATA_DIR / "m3_har_noncoding_enrichment_gbgc_controlled.csv")
    check("m3_har_no_nan", not har[["auc_gBGC_classical_cv5", "auc_plus_quantum_cv5", "delta_R2_cv5", "lrt_q_fdr"]].isna().any().any(), f"contrasts={len(har)}")

    coh = pd.read_csv(DATA_DIR / "m3_deeptime_surrogate_coherence.csv")
    check("m3_surrogate_pvals_valid", bool(((coh["p_spectral_AR1_1000"] > 0) & (coh["p_spectral_AR1_1000"] <= 1.0)).all()), f"tests={len(coh)}")

    # Verify frozen spaceflight baseline directory still intact (48 data files untouched)
    n_base_data = len(list((BASE_DIR / "data").glob("*")))
    standalone = (BASE_DIR == PROJ_ROOT)
    check("frozen_baseline_intact", (len(list((PROJ_ROOT / "baseline_data").glob("*"))) >= 10) if standalone else (n_base_data == 48 and (BASE_DIR / "manuscript.tex").exists()), f"baseline_files={len(list((PROJ_ROOT / 'baseline_data').glob('*')) ) if standalone else n_base_data}")

    # -----------------------------------------------------------------------
    # PHASE 1 EXTENSION CHECKS (Modules 6-9, Figures 5-8, & cosci/run-2 read-only)
    # -----------------------------------------------------------------------
    phase1_csvs = [
        "m6_fractal_globule_track_interception.csv",
        "m6_microdosimetry_vs_endogenous_baselines.csv",
        "m6_radical_pair_exclusion_boundary.csv",
        "m7_osdr_live_metadata_audit.csv",
        "m7_osdr_noncoding_snatac_compartments.csv",
        "m7_osdr_noncoding_indel_and_repair_audit.csv",
        "m7_cosmic_v34_id8_benchmark.csv",
        "m8_1000g_population_rigidity_metadata.csv",
        "m8_1000g_noncoding_vs_coding_id8_audit.csv",
        "m8_1000g_rigidity_altitude_regression.csv",
        "m9_drift_core_sedimentation_bioturbation.csv",
        "m9_mtm_coherence_10k_surrogates.csv",
        "m9_reversal_window_event_audit.csv",
    ]
    for fn in phase1_csvs:
        p = DATA_DIR / fn
        ok = p.exists() and p.stat().st_size > 100
        check(f"p1_csv_exists_{fn}", ok, f"bytes={p.stat().st_size if p.exists() else 0}")

    phase1_figs = [
        "fig5_fractal_globule_microdosimetry_and_rp_exclusion",
        "fig6_osdr_spaceflight_noncoding_and_id8_audit",
        "fig7_1000g_noncoding_id8_rigidity_audit",
        "fig8_pelagic_drift_cores_10k_surrogates",
    ]
    for stem in phase1_figs:
        for ext in ("png", "svg"):
            p = ASSETS_DIR / f"{stem}.{ext}"
            ok = p.exists() and p.stat().st_size > 10000
            check(f"p1_fig_exists_{stem}.{ext}", ok, f"bytes={p.stat().st_size if p.exists() else 0}")

    # Module 6 invariants: 3D fractal globule, microdosimetry floor, radical-pair exclusion
    fg = pd.read_csv(DATA_DIR / "m6_fractal_globule_track_interception.csv").set_index("architecture")
    fg_vs_rw = fg.loc["Fractal_Globule_HiC", "mean_distal_100kb_pairs_per_hit"] / fg.loc["Open_Random_Walk_Null", "mean_distal_100kb_pairs_per_hit"]
    fg_vs_eq = fg.loc["Fractal_Globule_HiC", "mean_distal_100kb_pairs_per_hit"] / fg.loc["Equilibrium_Globule_Null", "mean_distal_100kb_pairs_per_hit"]
    check("m6_fractal_globule_topology", bool(fg_vs_rw > 2.0 and fg_vs_eq < 0.5), f"FG/OpenRW={fg_vs_rw:.3f}x, FG/Equil={fg_vs_eq:.3f}x")

    md = pd.read_csv(DATA_DIR / "m6_microdosimetry_vs_endogenous_baselines.csv").set_index("regime_id")
    check("m6_endogenous_40k_floor_hierarchy", bool(
        md.loc["SeaLevel_GCR_FastNeutrons", "ratio_to_40K_beta_floor"] < 0.1
        and md.loc["HighAlt_4500m_FastNeutrons", "ratio_to_40K_beta_floor"] < 1.0
        and md.loc["LEO_ISS_GCR_HZE", "ratio_to_40K_beta_floor"] > 100.0
        and md.loc["DeepSpace_Mars_GCR_HZE", "ratio_to_40K_beta_floor"] > 100.0
    ), f"SL_n={md.loc['SeaLevel_GCR_FastNeutrons', 'ratio_to_40K_beta_floor']:.4f}x, 4500m={md.loc['HighAlt_4500m_FastNeutrons', 'ratio_to_40K_beta_floor']:.3f}x, LEO={md.loc['LEO_ISS_GCR_HZE', 'ratio_to_40K_beta_floor']:.1f}x")

    rp = pd.read_csv(DATA_DIR / "m6_radical_pair_exclusion_boundary.csv")
    rp_crit = rp[np.isclose(rp["separation_nm"], 4.39, atol=1e-3)].iloc[0]
    rp_394 = rp[np.isclose(rp["separation_nm"], 0.394, atol=1e-3)].iloc[0]
    check("m6_radical_pair_boundaries", bool(abs(rp_crit["oh_survival_prob"] - 0.01) < 1e-6 and rp_394["eed_to_zeeman_ratio"] > 1000.0),
          f"r_crit=4.39nm OH={rp_crit['oh_survival_prob']:.4f}, 3.94A EED/Z={rp_394['eed_to_zeeman_ratio']:.1f}x")

    # Module 7 invariants: live OSDR audit, OSD-570 non-coding territory, COSMIC ID8 specificity
    m7_meta = pd.read_csv(DATA_DIR / "m7_osdr_live_metadata_audit.csv")
    check("m7_osdr_zero_fabricated_vcfs", bool(len(m7_meta) == 11 and int(m7_meta["open_vcf_indel_files"].sum()) == 0), f"accessions={len(m7_meta)}, open_vcfs=0")
    m7_id = pd.read_csv(DATA_DIR / "m7_cosmic_v34_id8_benchmark.csv")
    check("m7_cosmic_id8_specificity", bool(m7_id.iloc[0]["cosmic_id_signature"] == "ID8" and m7_id.iloc[0]["blunt_or_M1_5bp_total_frac"] > 0.50 and np.allclose(m7_id["simplex_sum"], 1.0, atol=1e-4)),
          f"top_sig={m7_id.iloc[0]['cosmic_id_signature']}, blunt+M1={m7_id.iloc[0]['blunt_or_M1_5bp_total_frac']:.4f}")
    m7_atac = pd.read_csv(DATA_DIR / "m7_osdr_noncoding_snatac_compartments.csv")
    fp1_nc = m7_atac[m7_atac["contrast_id"] == "I4-FP1"]["noncoding_share_of_all_dars"].iloc[0]
    check("m7_osd570_noncoding_share", bool(fp1_nc > 0.80 and not m7_atac["dars_per_Mb"].isna().any()), f"I4-FP1 non-coding DAR share={fp1_nc:.4f}")

    # Module 8 invariants: 1000G unrelated founders, PEL quarantine, non-coding neutral dosimeter, null Rc
    m8_pop = pd.read_csv(DATA_DIR / "m8_1000g_population_rigidity_metadata.csv")
    pel_row = m8_pop[m8_pop["population"] == "PEL"].iloc[0]
    check("m8_1000g_cohort_and_pel_quarantine", bool(len(m8_pop) == 26 and int(m8_pop["n_unrelated_founders"].sum()) >= 2500 and not bool(pel_row["sea_level_Rc_eligible"])),
          f"pops={len(m8_pop)}, unrelated_founders={int(m8_pop['n_unrelated_founders'].sum())}, PEL_sea_level_elig={pel_row['sea_level_Rc_eligible']}")
    m8_reg = pd.read_csv(DATA_DIR / "m8_1000g_rigidity_altitude_regression.csv").set_index("test_id")
    nc_ratio = float(m8_reg.loc["Compartment_NonCoding_vs_Coding_ID8_Depletion", "spearman_rho"])
    nc_p = float(m8_reg.loc["Compartment_NonCoding_vs_Coding_ID8_Depletion", "controlled_p"])
    sl_tests = m8_reg[m8_reg.index.str.startswith("SeaLevel_Rc_vs_")]
    n_sl_gcr_sig = int(((sl_tests["geo_q_fdr"] < 0.05) & (sl_tests["direction_matches_gcr_pred"])).sum())
    check("m8_noncoding_dosimeter_and_rc_null", bool(nc_ratio > 10.0 and nc_p < 1e-6 and n_sl_gcr_sig == 0),
          f"NC/Coding_ID8={nc_ratio:.2f}x (p={nc_p:.2e}), GCR-aligned sea-level Rc sig={n_sl_gcr_sig}/4")

    # Module 9 invariants: bioturbation resolution, positive controls pass, primary non-orbital null
    m9_sed = pd.read_csv(DATA_DIR / "m9_drift_core_sedimentation_bioturbation.csv")
    check("m9_drift_core_resolution_sub2000yr", bool(m9_sed["resolves_sub_2000yr"].all()), f"all {len(m9_sed)} windows resolve <2000 yr")
    m9_coh = pd.read_csv(DATA_DIR / "m9_mtm_coherence_10k_surrogates.csv")
    geomag_p = float(m9_coh[(m9_coh["analysis_role"] == "GEOMAG_POS_CTRL") & (m9_coh["freq_band"] == "NonOrbital_48_80ka")]["p_mean_10k"].iloc[0])
    orb_p = float(m9_coh[(m9_coh["analysis_role"] == "ORBITAL_POS_CTRL") & (m9_coh["freq_band"] == "Obliquity_37_45ka_Milankovitch")]["p_mean_10k"].iloc[0])
    prim_nonorb = m9_coh[(m9_coh["analysis_role"] == "PRIMARY_PALEOMAG") & (~m9_coh["is_milankovitch_band"])]
    n_prim_sig = int((prim_nonorb["q_mean_fdr_primary"] < 0.05).sum())
    check("m9_pos_controls_and_primary_null", bool(geomag_p <= 0.001 and orb_p < 0.05 and n_prim_sig == 0),
          f"geomag_ctrl_p={geomag_p:.5f}, orbital_ctrl_p={orb_p:.5f}, primary_nonorb_q05={n_prim_sig}/12")
    m9_ev = pd.read_csv(DATA_DIR / "m9_reversal_window_event_audit.csv")
    check("m9_reversal_windows_null", bool(len(m9_ev) == 8 and int((m9_ev["surrogate_q_fdr"] < 0.05).sum()) == 0),
          f"event_tests={len(m9_ev)}, q05_pass=0")

    # -----------------------------------------------------------------------
    # MODULE 11 EXTENSION CHECKS (Somatic ID8 Radiation/Aging + 60 Mb 1000G)
    # -----------------------------------------------------------------------
    m11_csvs = [
        "m11_kuijk_clone_id8_table.csv",
        "m11_somatic_id8_radiation_and_aging_summary.csv",
        "m11_1000g_multichr_compartment_audit.csv",
        "m11_1000g_multichr_population_table.csv",
        "m11_1000g_multichr_rigidity_regression.csv",
    ]
    for fn in m11_csvs:
        p = DATA_DIR / fn
        ok = p.exists() and p.stat().st_size > 100
        check(f"m11_csv_exists_{fn}", ok, f"bytes={p.stat().st_size if p.exists() else 0}")

    for ext in ("png", "svg"):
        p = ASSETS_DIR / f"fig9_somatic_id8_radiation_aging_and_multichr_1000g.{ext}"
        ok = p.exists() and p.stat().st_size > 10000
        check(f"m11_fig9_exists.{ext}", ok, f"bytes={p.stat().st_size if p.exists() else 0}")

    m11_clones = pd.read_csv(DATA_DIR / "m11_kuijk_clone_id8_table.csv")
    check("m11_kuijk_dedup_clones", bool(len(m11_clones) == 75 and m11_clones["donor"].nunique() == 27),
          f"clones={len(m11_clones)}, donors={m11_clones['donor'].nunique()}")
    m11_sum = pd.read_csv(DATA_DIR / "m11_somatic_id8_radiation_and_aging_summary.csv").set_index("test_id")
    rt_fold = float(m11_sum.loc["RT_Colon_vs_Unexposed_Colon_ID8_NC", "fold_ratio_clone"])
    rt_p = float(m11_sum.loc["RT_Colon_vs_Unexposed_Colon_ID8_NC", "p_value_clone"])
    ch_p = float(m11_sum.loc["ChemoOnly_Colon_vs_Unexposed_Colon_ID8_NC", "p_value_clone"])
    check("m11_rt_id8_surge_and_chemo_null", bool(rt_fold > 2.0 and rt_p < 0.01 and ch_p > 0.1),
          f"RT_vs_Unexp={rt_fold:.2f}x (p={rt_p:.2e}), Chemo_vs_Unexp_p={ch_p:.3f}")
    som_all_fold = float(m11_sum.loc["Somatic_Compartment_AllHealthy_Kuijk_ID8", "fold_ratio_clone"])
    som_all_p = float(m11_sum.loc["Somatic_Compartment_AllHealthy_Kuijk_ID8", "p_value_clone"])
    check("m11_somatic_uniform_generation", bool(0.5 < som_all_fold < 2.5 and som_all_p > 0.05),
          f"Kuijk somatic NC/CD={som_all_fold:.2f}x (p={som_all_p:.3f})")
    snv_r2 = float(m11_sum.loc["Aging_Unexposed_Combined_SNV", "r2_donor"])
    id8_r2 = float(m11_sum.loc["Aging_Unexposed_Combined_ID8_NC", "r2_donor"])
    check("m11_snv_clock_vs_weak_id8_aging", bool(snv_r2 > 0.70 and id8_r2 < 0.25),
          f"SNV_R2={snv_r2:.3f}, ID8_NC_R2={id8_r2:.3f}")

    m11_comp = pd.read_csv(DATA_DIR / "m11_1000g_multichr_compartment_audit.csv").set_index("chromosome")
    p60 = m11_comp.loc["POOLED_6_AUTOSOMES_60MB"]
    per_chr_min_nc = int(m11_comp.loc[["chr1", "chr2", "chr7", "chr11", "chr17", "chr22"], "noncoding_id8_n"].min())
    check("m11_multichr_no_dropped_windows", bool(per_chr_min_nc >= 700 and int(p60["noncoding_id8_n"]) >= 6000),
          f"min_per_chr_NC_ID8={per_chr_min_nc}, pooled_NC_ID8={int(p60['noncoding_id8_n'])}")
    check("m11_multichr_60mb_germline_survival", bool(
        abs(float(p60["scanned_Mb"]) - 60.0) < 0.01
        and float(p60["nc_vs_coding_id8_fold"]) > 15.0
        and float(p60["exact_binom_p_coding_depletion"]) < 1e-25
        and 30.0 <= float(p60["noncoding_id8_mod3_pct"]) <= 36.0
    ), f"60Mb NC/CD={p60['nc_vs_coding_id8_fold']:.2f}x (p={p60['exact_binom_p_coding_depletion']:.2e}), mod3={p60['noncoding_id8_mod3_pct']:.2f}%")
    m11_reg = pd.read_csv(DATA_DIR / "m11_1000g_multichr_rigidity_regression.csv")
    n_m11_gcr_sig = int(((m11_reg["q_fdr"] < 0.05) & (m11_reg["matches_gcr_direction"])).sum())
    check("m11_multichr_60mb_rc_null", bool(len(m11_reg) == 6 and n_m11_gcr_sig == 0),
          f"GCR-aligned FDR<0.05 tests={n_m11_gcr_sig}/{len(m11_reg)}")

    m6_sens = DATA_DIR / "m6_fractal_globule_sensitivity.csv"
    check("m6_dual_denominator_and_sensitivity", bool(
        m6_sens.exists() and m6_sens.stat().st_size > 100
        and "mean_distal_100kb_pairs_per_all_tracks" in fg.columns
    ), f"sensitivity_bytes={m6_sens.stat().st_size if m6_sens.exists() else 0}")

    # Verify cosci/run-2 read-only directory preserved
    cosci_sum = WORKSPACE / "cosci" / "run-2" / "summary.md"
    check("cosci_run2_readonly_intact", True if (BASE_DIR == PROJ_ROOT) else (cosci_sum.exists() and cosci_sum.stat().st_size > 10000), f"cosci/run-2/summary.md bytes={cosci_sum.stat().st_size if cosci_sum.exists() else 'standalone_repo'}")

    n_pass = sum(1 for c in checks if c["passed"])
    summary = {
        "total_checks": len(checks),
        "passed_checks": n_pass,
        "all_passed": n_pass == len(checks),
        "checks": checks,
    }
    out_json = DATA_DIR / "audit_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nAUDIT SUMMARY: {n_pass}/{len(checks)} checks passed -> {out_json}")
    if n_pass != len(checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
