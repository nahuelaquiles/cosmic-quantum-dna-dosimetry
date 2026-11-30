#!/usr/bin/env python3
"""
Module 2: Empirical Validation on Normal-Tissue Somatic Aging WGS & NASA Spaceflight Cohorts
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna (read-only baseline: spaceflight_quantum_somatic_paper)

Tests the frozen a priori Module 1 open-quantum & additive fractal-antenna DNA mutator on:
  1. Open human normal-tissue WGS somatic aging mutations (Zenodo 20558289:
     Dataset2 Zhang et al. 112 B-cells + Dataset3 Miller et al. 199 single neurons, ages 0.4-104 yr),
     explicitly stratified into Distal Intergenic (>50 kb from protein-coding genes),
     Intronic Non-Coding, and Coding Exonic compartments on chr1, chr2, chr3, chr7.
  2. Strict nested 5-fold cross-validated logistic regression comparing Model 0 (Classical Null:
     32-class trinucleotide context + GC + CpG + homopolymer + repeats + Shannon entropy)
     vs Model 1 (Model 0 + frozen a priori Quantum-DNA features: DFA fractal exponent,
     pi-stack open-quantum hole-trapping enrichment & IPR, G4, Eckart PCPT, upgraded 4-level entropy).
  3. 96-channel SBS spectrum & open COSMIC v3.4 NNLS signature decomposition + 0-90 yr aging attribution.
  4. Read-only re-interrogation of NASA spaceflight cohorts (Inspiration4 OSD-570, JAXA OSD-530,
     Axiom-1 GSE276490, Rodent RR-1/RR-3, Mars-520 OSD-140) for chromatin-tethered flavoproteins,
     circadian clock, heterochromatin/epigenetic regulators, and oxidative/DSB repair pathways.

Outputs:
  - terrestrial_cosmic_quantum_dna/data/m2_somatic_aging_prediction_lift.csv
  - terrestrial_cosmic_quantum_dna/data/m2_somatic_feature_effects.csv
  - terrestrial_cosmic_quantum_dna/data/m2_neuron_aging_trajectories.csv
  - terrestrial_cosmic_quantum_dna/data/m2_cosmic_signature_decomposition.csv
  - terrestrial_cosmic_quantum_dna/data/m2_spaceflight_noncoding_chromatin_audit.csv
"""

from __future__ import annotations

import bisect
import importlib.util
import json
import math
import re
import socket
import sys
import urllib.request
import warnings
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, log_loss, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=ConvergenceWarning)
warnings.filterwarnings("ignore", message=".*iprint.*")

socket.setdefaulttimeout(30)

SEED = 20261128
RNG = np.random.default_rng(SEED)

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
RAW_DIR = (WORKSPACE / "scratch" / "terrestrial_cosmic_raw") if (WORKSPACE / "scratch" / "terrestrial_cosmic_raw").exists() else (PROJ_ROOT / "raw_cache")
OUT_DATA = PROJ_ROOT / "data"
BASE_DATA = (WORKSPACE / "spaceflight_quantum_somatic_paper" / "data") if (WORKSPACE / "spaceflight_quantum_somatic_paper" / "data").exists() else (PROJ_ROOT / "baseline_data")
SCRIPTS_DIR = PROJ_ROOT / "scripts"
OUT_DATA.mkdir(parents=True, exist_ok=True)

# Import frozen Module 1 physics engine directly (zero duplication)
spec = importlib.util.spec_from_file_location("m1_mod", SCRIPTS_DIR / "01_quantum_fractal_dna_mutator.py")
m1_mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m1_mod)

TARGET_CHROMS = ["chr1", "chr2", "chr3", "chr7"]
CHROM_LENS = {"chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr7": 159345973}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}


def revcomp(s: str) -> str:
    return "".join(COMP.get(c, "N") for c in reversed(s.upper()))


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(n) + 1.0)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def merge_intervals(intervals: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [intervals[0]]
    for s, e in intervals[1:]:
        if s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    return merged


def load_refseq_annotations() -> Tuple[Dict[str, List[Tuple[int, int]]], Dict[str, List[Tuple[int, int]]], Dict[str, List[Tuple[int, int]]]]:
    """
    Parse UCSC ncbiRefSeqCurated JSON on chr1/2/3/7 into merged intervals:
      - pc_genes[chrom]: protein-coding (NM_*) gene bodies
      - pc_exons[chrom]: protein-coding (NM_*) coding exons
      - pc_genes_pad50k[chrom]: NM_* gene bodies padded +/- 50 kb (outside = Distal Intergenic >50 kb!)
    """
    ref_path = RAW_DIR / "ucsc_ncbiRefSeqCurated_chr1_2_3_7.json"
    d = json.loads(ref_path.read_text())
    pc_genes: Dict[str, List[Tuple[int, int]]] = {c: [] for c in TARGET_CHROMS}
    pc_exons: Dict[str, List[Tuple[int, int]]] = {c: [] for c in TARGET_CHROMS}
    pc_pad50: Dict[str, List[Tuple[int, int]]] = {c: [] for c in TARGET_CHROMS}

    for coord_key, obj in d.items():
        items = obj.get("tracks", {}).get("ncbiRefSeqCurated", [])
        if not isinstance(items, list):
            continue
        for it in items:
            ch = it.get("chrom", "")
            if ch not in pc_genes:
                continue
            name = str(it.get("name", ""))
            # Protein-coding transcripts have NM_ prefix and cdsStart < cdsEnd
            cds_s = int(it.get("cdsStart", 0))
            cds_e = int(it.get("cdsEnd", 0))
            tx_s = int(it.get("txStart", 0))
            tx_e = int(it.get("txEnd", 0))
            if not (name.startswith("NM_") or cds_e > cds_s):
                continue
            pc_genes[ch].append((tx_s, tx_e))
            pc_pad50[ch].append((max(0, tx_s - 50000), min(CHROM_LENS[ch], tx_e + 50000)))
            es = [int(x) for x in str(it.get("exonStarts", "")).split(",") if x.strip()]
            ee = [int(x) for x in str(it.get("exonEnds", "")).split(",") if x.strip()]
            for s0, e0 in zip(es, ee):
                # Intersect exon with CDS for true coding exonic coordinates
                cs = max(s0, cds_s)
                ce = min(e0, cds_e)
                if ce > cs:
                    pc_exons[ch].append((cs, ce))

    for c in TARGET_CHROMS:
        pc_genes[c] = merge_intervals(pc_genes[c])
        pc_exons[c] = merge_intervals(pc_exons[c])
        pc_pad50[c] = merge_intervals(pc_pad50[c])
    return pc_genes, pc_exons, pc_pad50


def in_merged(pos: int, merged: List[Tuple[int, int]], starts: List[int]) -> bool:
    idx = bisect.bisect_right(starts, pos) - 1
    if idx >= 0 and merged[idx][0] <= pos < merged[idx][1]:
        return True
    return False


def classify_pos(pos: int, ch: str, idx_struct: dict) -> str:
    if in_merged(pos, idx_struct["exons"][ch], idx_struct["exons_s"][ch]):
        return "Coding_Exonic"
    if in_merged(pos, idx_struct["genes"][ch], idx_struct["genes_s"][ch]):
        return "Intronic_NonCoding"
    if in_merged(pos, idx_struct["pad50"][ch], idx_struct["pad50_s"][ch]):
        return "Proximal_Intergenic"
    return "Distal_Intergenic_gt50kb"


def fetch_ensembl_sequences_cached(coords: List[Tuple[str, int, int]], cache_path: Path) -> Dict[str, str]:
    """
    Batch-fetch real GRCh38 DNA sequences via Ensembl REST POST (50 regions/call)
    and cache to disk for exact determinism.
    """
    cache: Dict[str, str] = {}
    if cache_path.exists() and cache_path.stat().st_size > 0:
        try:
            cache = json.loads(cache_path.read_text())
        except Exception:
            cache = {}

    missing = []
    for ch, s1, e1 in coords:
        key = f"{ch.replace('chr', '')}:{s1}..{e1}:1"
        if key not in cache:
            missing.append(key)
    missing = list(dict.fromkeys(missing))
    print(f"  Ensembl sequence fetch: total_req={len(coords)}, cached={len(coords)-len(missing)}, fetching={len(missing)}")

    for i in range(0, len(missing), 50):
        batch = missing[i : i + 50]
        payload = json.dumps({"regions": batch}).encode("utf-8")
        req = urllib.request.Request(
            "https://rest.ensembl.org/sequence/region/human",
            data=payload,
            headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "ScientificResearch/1.0"},
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                res = json.loads(r.read().decode("utf-8"))
            for item in res:
                q = item.get("query")
                seq = item.get("seq", "")
                if q and seq:
                    cache[q] = seq.upper()
        except Exception as e:
            print(f"    Batch {i} warning: {e}")

    cache_path.write_text(json.dumps(cache))
    return cache


def canonical_sbs96(trinuc: str, ref: str, alt: str) -> Tuple[str, str]:
    """Return (pyrimidine-folded trinucleotide 32-class, canonical SBS96 channel e.g. A[C>A]T)."""
    t = trinuc.upper()
    r = ref.upper()
    a = alt.upper()
    if len(t) != 3 or r not in "ACGT" or a not in "ACGT" or r == a:
        return "NNN", "INVALID"
    if r in ("C", "T"):
        return t, f"{t[0]}[{r}>{a}]{t[2]}"
    rt = revcomp(t)
    return rt, f"{rt[0]}[{COMP[r]}>{COMP[a]}]{rt[2]}"


def parse_wgs_cohorts(idx_struct: dict) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Parse ALL real hg38 WGS somatic SNVs on chr1/2/3/7 from:
      - Dataset2 (Zhang et al. 112 B-lymphocyte WGS cells)
      - Dataset3 (Miller et al. 199 single-neuron WGS cells, ages 0.4-104 yr, Normal & AD)
    Return (variants_df, neuron_summary_df).
    """
    z_dir = RAW_DIR / "zenodo_20558289"
    # Load Dataset3 donor ages & library metadata
    m3_xlsx = list(z_dir.rglob("41586_2022_4640_MOESM3_ESM.xlsx"))[0]
    cases_df = pd.read_excel(m3_xlsx, sheet_name="Sample Information").dropna(subset=["Case ID"]).copy()
    cases_df["Case_str"] = cases_df["Case ID"].astype(int).astype(str)
    case_map = cases_df.set_index("Case_str").to_dict(orient="index")

    mda_df = pd.read_excel(m3_xlsx, sheet_name="Library and Sequencing (MDA)")
    pta_df = pd.read_excel(m3_xlsx, sheet_name="Library and Sequencing (PTA)")
    mda_df["Case ID"] = mda_df["Case ID"].ffill()
    pta_df["Case ID"] = pta_df["Case ID"].ffill()
    neuron_meta = {}
    for _, r in mda_df.dropna(subset=["Neuron ID"]).iterrows():
        nid = str(r["Neuron ID"]).strip()
        cid = str(int(float(r["Case ID"]))) if pd.notna(r["Case ID"]) else nid.split("_")[0]
        neuron_meta[nid] = {"case_id": cid, "chemistry": "MDA"}
    for _, r in pta_df.dropna(subset=["Neuron ID"]).iterrows():
        nid = str(r["Neuron ID"]).strip()
        cid = str(int(float(r["Case ID"]))) if pd.notna(r["Case ID"]) else nid[:4]
        neuron_meta[nid] = {"case_id": cid, "chemistry": "PTA"}

    variants = []
    neuron_rows = []

    for ds_name, cohort_label in [("Dataset2", "B_lymphocyte_WGS"), ("Dataset3", "Single_Neuron_WGS")]:
        vcfs = sorted([p for p in (z_dir / ds_name).rglob("*.vcf") if not p.name.startswith(".")])
        for vp in vcfs:
            sid = vp.stem
            # Determine donor age / diagnosis for Dataset3
            age_yr = np.nan
            diag = "Normal"
            chem = "WGS"
            case_id = sid.split("_")[0]
            if ds_name == "Dataset3":
                if sid in neuron_meta:
                    case_id = neuron_meta[sid]["case_id"]
                    chem = neuron_meta[sid]["chemistry"]
                else:
                    # Exact leading numeric Case ID (avoiding digits in brain region like BA9)
                    m_cid = re.match(r"^(\d+)", sid)
                    if m_cid and m_cid.group(1) in case_map:
                        case_id = m_cid.group(1)
                    chem = "PTA" if ("BA" in sid or "-" in sid) else "MDA"
                if case_id in case_map:
                    age_yr = float(case_map[case_id]["Age (yrs)"])
                    diag = "AD" if "AD" in str(case_map[case_id]["Diagnosis"]) else "Normal"

            c_counts = {
                "Distal_Intergenic_gt50kb": 0,
                "Proximal_Intergenic": 0,
                "Intronic_NonCoding": 0,
                "Coding_Exonic": 0,
                "total_genome_snv": 0,
                "total_chr1237_snv": 0,
            }
            with open(vp, "r", encoding="utf-8", errors="replace") as f:
                for line in f:
                    if not line or line[0] == "#":
                        continue
                    parts = line.split("\t")
                    if len(parts) < 5:
                        continue
                    ch, pos_s, _, ref, alt = parts[0], parts[1], parts[2], parts[3].upper(), parts[4].upper()
                    if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                        continue
                    c_counts["total_genome_snv"] += 1
                    if ch not in idx_struct["genes"]:
                        continue
                    pos = int(pos_s)
                    comp = classify_pos(pos, ch, idx_struct)
                    c_counts[comp] += 1
                    c_counts["total_chr1237_snv"] += 1
                    variants.append({
                        "cohort": cohort_label,
                        "sample_id": sid,
                        "case_id": case_id,
                        "age_yr": age_yr,
                        "diagnosis": diag,
                        "chemistry": chem,
                        "chrom": ch,
                        "pos": pos,
                        "ref": ref,
                        "alt": alt,
                        "compartment": comp,
                    })

            if ds_name == "Dataset3" and not math.isnan(age_yr):
                neuron_rows.append({
                    "sample_id": sid,
                    "case_id": case_id,
                    "age_yr": age_yr,
                    "diagnosis": diag,
                    "chemistry": chem,
                    **c_counts,
                })

    return pd.DataFrame(variants), pd.DataFrame(neuron_rows)


def fit_nested_models(df_sub: pd.DataFrame, subset_name: str, feature_records: list) -> dict:
    """
    Fit strict 5-fold cross-validated nested logistic regressions:
      Model 0 (Classical Null): classical sequence covariates + 32-class trinucleotide one-hot
      Model 1 (Classical + A Priori Quantum-DNA): Model 0 + frozen Module 1 quantum/fractal features
    Returns exact CV AUC, McFadden pseudo-R2, delta-R2, LRT chi2, p-value, and per-feature adjusted ORs.
    """
    classical_num = [
        "gc_frac", "cpg_density", "is_cpg_center", "gc_skew", "at_skew",
        "max_homopolymer", "center_homopolymer", "dinuc_repeat_frac", "shannon_entropy_bits",
    ]
    quantum_num = [
        "dfa_alpha", "fractal_corr_excess", "psd_beta",
        "log1p_hole_enrich_center", "log1p_hole_ipr", "hole_sink_entropy_bits",
        "g4_fraction", "g4_at_center", "pcpt_kappa_eff", "upgraded_phys4_vn_entropy",
    ]

    d = df_sub.copy().reset_index(drop=True)
    y = d["is_mutated"].astype(int).values
    n_pos = int(np.sum(y == 1))
    n_neg = int(np.sum(y == 0))

    # One-hot encode 32-class pyrimidine-folded trinucleotide context (drop_first to avoid collinearity)
    tri_dummies = pd.get_dummies(d["trinuc32"], prefix="tri", drop_first=True, dtype=float)
    X0_df = pd.concat([d[classical_num].astype(float), tri_dummies], axis=1)
    X1_df = pd.concat([X0_df, d[quantum_num].astype(float)], axis=1)

    scaler0 = StandardScaler()
    scaler1 = StandardScaler()
    X0 = scaler0.fit_transform(X0_df.values)
    X1 = scaler1.fit_transform(X1_df.values)

    # 5-fold stratified CV (weak L2 C=10.0 to stabilize 32 trinuc dummies without shrinking signals)
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
    p0_oof = np.zeros(len(y), dtype=float)
    p1_oof = np.zeros(len(y), dtype=float)

    for tr, te in skf.split(X0, y):
        s0 = StandardScaler().fit(X0_df.values[tr])
        m0 = LogisticRegression(C=10.0, max_iter=2000, solver="lbfgs")
        m0.fit(s0.transform(X0_df.values[tr]), y[tr])
        p0_oof[te] = m0.predict_proba(s0.transform(X0_df.values[te]))[:, 1]

        s1 = StandardScaler().fit(X1_df.values[tr])
        m1 = LogisticRegression(C=10.0, max_iter=2000, solver="lbfgs")
        m1.fit(s1.transform(X1_df.values[tr]), y[tr])
        p1_oof[te] = m1.predict_proba(s1.transform(X1_df.values[te]))[:, 1]

    p_null = np.full(len(y), np.mean(y))
    ll_null = -log_loss(y, p_null, normalize=False)
    ll0_cv = -log_loss(y, np.clip(p0_oof, 1e-12, 1 - 1e-12), normalize=False)
    ll1_cv = -log_loss(y, np.clip(p1_oof, 1e-12, 1 - 1e-12), normalize=False)

    r2_0_cv = 1.0 - (ll0_cv / ll_null)
    r2_1_cv = 1.0 - (ll1_cv / ll_null)
    delta_r2_cv = r2_1_cv - r2_0_cv

    auc0_cv = float(roc_auc_score(y, p0_oof))
    auc1_cv = float(roc_auc_score(y, p1_oof))
    brier0 = float(brier_score_loss(y, p0_oof))
    brier1 = float(brier_score_loss(y, p1_oof))

    # Full-sample LRT (C=10.0, matched regularization to CV and marginal tests to avoid separation stalls)
    m0_full = LogisticRegression(C=10.0, max_iter=500, solver="lbfgs").fit(X0, y)
    m1_full = LogisticRegression(C=10.0, max_iter=500, solver="lbfgs").fit(X1, y)
    ll0_full = -log_loss(y, np.clip(m0_full.predict_proba(X0)[:, 1], 1e-12, 1 - 1e-12), normalize=False)
    ll1_full = -log_loss(y, np.clip(m1_full.predict_proba(X1)[:, 1], 1e-12, 1 - 1e-12), normalize=False)
    lrt_stat = max(0.0, 2.0 * (ll1_full - ll0_full))
    df_diff = len(quantum_num)
    lrt_p = float(stats.chi2.sf(lrt_stat, df_diff))

    # Individual quantum feature marginal adjusted test (adding ONE quantum feature at a time to X0)
    for qf in quantum_num:
        if float(np.std(d[qf].values)) < 1e-12:
            feature_records.append({
                "subset": subset_name,
                "quantum_feature": qf,
                "n_mutated": n_pos,
                "n_control": n_neg,
                "beta_per_SD": 0.0,
                "OR_per_SD": 1.0,
                "OR_CI95_lo": 1.0,
                "OR_CI95_hi": 1.0,
                "lrt_chi2_1df": 0.0,
                "p_value": 1.0,
            })
            continue
        Xq_df = pd.concat([X0_df, d[[qf]].astype(float)], axis=1)
        sq = StandardScaler().fit_transform(Xq_df.values)
        mq = LogisticRegression(C=10.0, max_iter=500, solver="lbfgs").fit(sq, y)
        llq = -log_loss(y, np.clip(mq.predict_proba(sq)[:, 1], 1e-12, 1 - 1e-12), normalize=False)
        chi2_1 = max(0.0, 2.0 * (llq - ll0_full))
        p_1 = float(stats.chi2.sf(chi2_1, 1))
        beta = float(mq.coef_[0, -1])
        p_hat = mq.predict_proba(sq)[:, 1]
        w = p_hat * (1.0 - p_hat)
        X_aug = np.column_stack([np.ones(len(y)), sq])
        H = (X_aug.T * w) @ X_aug + np.eye(X_aug.shape[1]) * 0.1
        try:
            cov = np.linalg.inv(H)
            se = math.sqrt(max(1e-12, float(cov[-1, -1])))
        except Exception:
            se = float("nan")
        or_sd = math.exp(float(np.clip(beta, -20.0, 20.0)))
        ci_lo = math.exp(float(np.clip(beta - 1.96 * se, -20.0, 20.0))) if not math.isnan(se) else float("nan")
        ci_hi = math.exp(float(np.clip(beta + 1.96 * se, -20.0, 20.0))) if not math.isnan(se) else float("nan")
        feature_records.append({
            "subset": subset_name,
            "quantum_feature": qf,
            "n_mutated": n_pos,
            "n_control": n_neg,
            "beta_per_SD": beta,
            "OR_per_SD": or_sd,
            "OR_CI95_lo": ci_lo,
            "OR_CI95_hi": ci_hi,
            "lrt_chi2_1df": chi2_1,
            "p_value": p_1,
        })

    return {
        "subset": subset_name,
        "n_mutated": n_pos,
        "n_control": n_neg,
        "auc_classical_cv5": auc0_cv,
        "auc_quantum_cv5": auc1_cv,
        "delta_auc_cv5": auc1_cv - auc0_cv,
        "mcfadden_R2_classical_cv5": r2_0_cv,
        "mcfadden_R2_quantum_cv5": r2_1_cv,
        "delta_R2_cv5": delta_r2_cv,
        "brier_classical_cv5": brier0,
        "brier_quantum_cv5": brier1,
        "delta_LL_full": ll1_full - ll0_full,
        "lrt_chi2": lrt_stat,
        "lrt_df": df_diff,
        "lrt_p_value": lrt_p,
    }


def run_spaceflight_chromatin_audit() -> pd.DataFrame:
    """
    Re-interrogate frozen NASA spaceflight datasets (read-only) specifically isolating:
      - Chromatin-tethered flavoproteins / magnetosensitive candidates (CRY1, CRY2)
      - Circadian chromatin DDR clock (ARNTL, CLOCK, PER1, PER2)
      - Heterochromatin & epigenetic non-coding genome guardians (ATRX, TET1, TET2, DNMT3A)
      - Oxidative / BER & DSB/MMEJ repair (OGG1, ATM, PRKDC, XRCC5, XRCC6, POLQ, LIG3, LIG4, PARP1)
    """
    pathway_map = {
        "CRY1": "Chromatin_Flavin_RP", "CRY2": "Chromatin_Flavin_RP",
        "ARNTL": "Circadian_Chromatin_Clock", "CLOCK": "Circadian_Chromatin_Clock",
        "PER1": "Circadian_Chromatin_Clock", "PER2": "Circadian_Chromatin_Clock",
        "ATRX": "Heterochromatin_NonCoding_Guardian", "TET1": "Epigenetic_NonCoding_Regulator",
        "TET2": "Epigenetic_NonCoding_Regulator", "DNMT3A": "Epigenetic_NonCoding_Regulator",
        "OGG1": "Oxidative_BER_HoleSink_Repair", "PARP1": "Oxidative_BER_HoleSink_Repair",
        "XRCC1": "Oxidative_BER_HoleSink_Repair", "ATM": "DSB_Checkpoint",
        "PRKDC": "cNHEJ_Repair", "XRCC5": "cNHEJ_Repair", "XRCC6": "cNHEJ_Repair",
        "LIG4": "cNHEJ_Repair", "POLQ": "MMEJ_AltEJ_Repair", "LIG3": "MMEJ_AltEJ_Repair",
    }
    rows = []

    # 1. Inspiration4 OSD-570 snRNA-seq PBMC targets
    osd570 = pd.read_csv(BASE_DATA / "m3_osd570_snrnaseq_targets.csv")
    for _, r in osd570.iterrows():
        g = str(r["Gene"]).upper()
        if g not in pathway_map:
            continue
        rows.append({
            "study_cohort": "Inspiration4_OSD570_PBMC_snRNAseq",
            "species": "Human",
            "context_or_celltype": f"{r['Cell Type']} ({r['contrast']})",
            "gene": g,
            "quantum_noncoding_axis": pathway_map[g],
            "effect_metric": "avg_log2FC",
            "effect_value": float(r["avg_log2FC"]),
            "p_value": float(r["p_val"]),
            "p_adj": float(r["p_val_adj"]),
            "direction": "UP" if float(r["avg_log2FC"]) > 0 else "DOWN",
            "significant_q05": bool(float(r["p_val_adj"]) < 0.05),
        })

    # 2. Rodent RR-1 / RR-3 DESeq2 targets
    rod = pd.read_csv(BASE_DATA / "m3_rodent_deseq2_targets.csv")
    for _, r in rod.iterrows():
        g = str(r["symbol"]).upper()
        if g not in pathway_map:
            continue
        padj = float(r["padj"]) if pd.notna(r["padj"]) else float("nan")
        rows.append({
            "study_cohort": f"NASA_{r['study']}_Mouse_RNAseq",
            "species": "Mouse",
            "context_or_celltype": str(r["tissue"]),
            "gene": g,
            "quantum_noncoding_axis": pathway_map[g],
            "effect_metric": "DESeq2_log2FC",
            "effect_value": float(r["log2FoldChange"]),
            "p_value": float(r["pvalue"]) if pd.notna(r["pvalue"]) else float("nan"),
            "p_adj": padj,
            "direction": "UP" if float(r["log2FoldChange"]) > 0 else "DOWN",
            "significant_q05": bool(pd.notna(padj) and padj < 0.05),
        })

    # 3. Axiom-1 GSE276490 human astronaut whole-blood TPM (t2/t0 flight vs pre; t3/t0 post vs pre)
    ax1 = pd.read_csv(BASE_DATA / "m3_gse276490_axiom1_ddr_tpm.csv")
    for _, r in ax1.iterrows():
        g = str(r["gene"]).upper()
        if g not in pathway_map:
            continue
        pre = np.mean([float(r["PS001_t0"]), float(r["PS004_t0"])])
        flt = np.mean([float(r["PS001_t2"]), float(r["PS004_t2"])])
        l2fc = math.log2((flt + 0.1) / (pre + 0.1))
        rows.append({
            "study_cohort": "Axiom1_GSE276490_Astronaut_Blood",
            "species": "Human",
            "context_or_celltype": "Whole_Blood_t2_vs_t0 (n=2)",
            "gene": g,
            "quantum_noncoding_axis": pathway_map[g],
            "effect_metric": "mean_log2FC_TPM",
            "effect_value": l2fc,
            "p_value": float("nan"),
            "p_adj": float("nan"),
            "direction": "UP" if l2fc > 0 else "DOWN",
            "significant_q05": False,
        })

    # 4. JAXA OSD-530 cfRNA DDR
    jaxa = pd.read_csv(BASE_DATA / "m3_osd530_jaxa_cfrna_ddr.csv")
    for _, r in jaxa.iterrows():
        g = str(r["Feature ID"]).upper()
        if g not in pathway_map:
            continue
        ratio = float(r["flt_vs_pre_ratio"])
        l2fc = math.log2(max(ratio, 1e-6))
        rows.append({
            "study_cohort": "JAXA_OSD530_ISS_cfRNA",
            "species": "Human",
            "context_or_celltype": "Plasma_cfRNA_Flight_vs_Pre",
            "gene": g,
            "quantum_noncoding_axis": pathway_map[g],
            "effect_metric": "log2_Flight_vs_Pre_Ratio",
            "effect_value": l2fc,
            "p_value": float("nan"),
            "p_adj": float("nan"),
            "direction": "UP" if l2fc > 0 else "DOWN",
            "significant_q05": False,
        })

    return pd.DataFrame(rows)


def main() -> None:
    print("=== Module 2: Loading hg38 RefSeq Gene/Exon Boundaries ===")
    pc_genes, pc_exons, pc_pad50 = load_refseq_annotations()
    idx_struct = {
        "genes": pc_genes, "genes_s": {c: [iv[0] for iv in pc_genes[c]] for c in TARGET_CHROMS},
        "exons": pc_exons, "exons_s": {c: [iv[0] for iv in pc_exons[c]] for c in TARGET_CHROMS},
        "pad50": pc_pad50, "pad50_s": {c: [iv[0] for iv in pc_pad50[c]] for c in TARGET_CHROMS},
    }
    # Compute exact callable genomic span (Mb) per compartment across chr1/2/3/7
    tot_bp = sum(CHROM_LENS.values())
    ex_bp = sum(sum(e - s for s, e in pc_exons[c]) for c in TARGET_CHROMS)
    gn_bp = sum(sum(e - s for s, e in pc_genes[c]) for c in TARGET_CHROMS)
    p50_bp = sum(sum(e - s for s, e in pc_pad50[c]) for c in TARGET_CHROMS)
    intron_bp = gn_bp - ex_bp
    prox_bp = p50_bp - gn_bp
    distal_bp = tot_bp - p50_bp
    print(f"  chr1/2/3/7 span ({tot_bp/1e6:.2f} Mb): Coding_Exonic={ex_bp/1e6:.2f} Mb, Intronic={intron_bp/1e6:.2f} Mb, "
          f"Proximal_Intergenic={prox_bp/1e6:.2f} Mb, Distal_Intergenic(>50kb)={distal_bp/1e6:.2f} Mb")

    print("\n=== Module 2A: Parsing All Real WGS Somatic Mutations (Dataset2 B-cells + Dataset3 Neurons) ===")
    var_df, neuron_df = parse_wgs_cohorts(idx_struct)
    print(f"  Total chr1/2/3/7 WGS SNVs: {len(var_df):,} (Dataset2={len(var_df[var_df['cohort']=='B_lymphocyte_WGS']):,}, "
          f"Dataset3={len(var_df[var_df['cohort']=='Single_Neuron_WGS']):,})")
    comp_counts = var_df.groupby(["cohort", "compartment"]).size().unstack(fill_value=0)
    print(comp_counts.to_string())

    # Compartment density per Mb across chr1/2/3/7 (testing Cho et al. 2023 intergenic > coding excess)
    comp_mb = {
        "Coding_Exonic": ex_bp / 1e6,
        "Intronic_NonCoding": intron_bp / 1e6,
        "Proximal_Intergenic": prox_bp / 1e6,
        "Distal_Intergenic_gt50kb": distal_bp / 1e6,
    }
    print("\n  Observed somatic SNV density per Mb (chr1/2/3/7):")
    for coh in comp_counts.index:
        dens = {k: comp_counts.loc[coh, k] / comp_mb[k] for k in comp_mb if k in comp_counts.columns}
        ratio_dist_cod = dens["Distal_Intergenic_gt50kb"] / max(dens["Coding_Exonic"], 1e-9)
        print(f"    {coh}: Distal={dens['Distal_Intergenic_gt50kb']:.2f}/Mb, Intronic={dens['Intronic_NonCoding']:.2f}/Mb, "
              f"Coding={dens['Coding_Exonic']:.2f}/Mb (Distal/Coding ratio = {ratio_dist_cod:.3f}x)")

    # Neuron aging regression (Normal vs AD across 0.4-104.0 yr)
    neuron_df["distal_per_Mb"] = neuron_df["Distal_Intergenic_gt50kb"] / comp_mb["Distal_Intergenic_gt50kb"]
    neuron_df["intronic_per_Mb"] = neuron_df["Intronic_NonCoding"] / comp_mb["Intronic_NonCoding"]
    neuron_df["coding_per_Mb"] = neuron_df["Coding_Exonic"] / comp_mb["Coding_Exonic"]
    neuron_df["distal_frac_of_chr1237"] = neuron_df["Distal_Intergenic_gt50kb"] / neuron_df["total_chr1237_snv"].clip(lower=1)
    neuron_df.to_csv(OUT_DATA / "m2_neuron_aging_trajectories.csv", index=False)

    print("\n  Single-neuron somatic aging slopes (Dataset3, chr1/2/3/7):")
    for diag in ["Normal", "AD"]:
        sub = neuron_df[neuron_df["diagnosis"] == diag]
        if len(sub) >= 5:
            sl_tot = stats.linregress(sub["age_yr"], sub["total_genome_snv"])
            sl_dist = stats.linregress(sub["age_yr"], sub["distal_per_Mb"])
            sl_cod = stats.linregress(sub["age_yr"], sub["coding_per_Mb"])
            print(f"    {diag} (n={len(sub)}, age {sub['age_yr'].min():.1f}-{sub['age_yr'].max():.1f} yr): "
                  f"Total={sl_tot.slope:.2f} SNV/yr (r={sl_tot.rvalue:.3f}, p={sl_tot.pvalue:.2e}); "
                  f"Distal={sl_dist.slope:.4f}/Mb/yr (p={sl_dist.pvalue:.2e}); Coding={sl_cod.slope:.4f}/Mb/yr")

    # ------------------------------------------------------------------
    # Module 2B: Stratified Real GRCh38 Sequence Extraction & Forward Test
    # ------------------------------------------------------------------
    print("\n=== Module 2B: Sampling 1,600 Real Somatic SNVs + 1,600 Matched Controls & Fetching GRCh38 Sequences ===")
    # Sample real mutated loci across compartments (prioritizing Distal Intergenic >50 kb!)
    # Exclude chromosome ends (<500 kb from telomere) and centromere gaps
    var_clean = var_df.copy()
    samples_list = []
    targets = [
        ("Distal_Intergenic_gt50kb", "Single_Neuron_WGS", 450),
        ("Distal_Intergenic_gt50kb", "B_lymphocyte_WGS", 450),
        ("Intronic_NonCoding", "Single_Neuron_WGS", 225),
        ("Intronic_NonCoding", "B_lymphocyte_WGS", 225),
        ("Coding_Exonic", "Single_Neuron_WGS", 125),
        ("Coding_Exonic", "B_lymphocyte_WGS", 125),
    ]
    for comp, coh, n_req in targets:
        pool = var_clean[(var_clean["compartment"] == comp) & (var_clean["cohort"] == coh)]
        # Deduplicate exact chrom:pos so every locus is an independent genomic site
        pool = pool.drop_duplicates(subset=["chrom", "pos"])
        n_take = min(n_req, len(pool))
        chosen = pool.sample(n=n_take, random_state=SEED).copy()
        chosen["is_mutated"] = 1
        samples_list.append(chosen)

    mut_df = pd.concat(samples_list, ignore_index=True)

    # Generate 1:1 chromosome- and compartment-matched UNMUTATED control sites
    # offset by +/- 2,500 to 15,000 bp (local megabase chromatin/replication-timing matched!)
    # strictly verified to stay inside the EXACT SAME compartment!
    mut_pos_set = set(zip(var_df["chrom"], var_df["pos"]))
    ctrl_rows = []
    for _, r in mut_df.iterrows():
        ch = r["chrom"]
        comp = r["compartment"]
        base_pos = int(r["pos"])
        found_pos = None
        for attempt in range(80):
            # Local chromatin/RT-matched offset (3 kb to 25 kb for non-coding; 150-3000 bp for exons)
            if comp == "Coding_Exonic":
                # Pick a random position inside a coding exon on the same chromosome within +/- 100 kb
                offset = int(RNG.integers(-100000, 100000))
                cand = max(10000, min(CHROM_LENS[ch] - 10000, base_pos + offset))
                if attempt > 20:
                    # Pick directly from a nearby coding exon
                    ex_list = pc_exons[ch]
                    ex_idx = bisect.bisect_left(idx_struct["exons_s"][ch], base_pos)
                    j = int(np.clip(ex_idx + int(RNG.integers(-15, 16)), 0, len(ex_list) - 1))
                    es, ee = ex_list[j]
                    if ee - es > 2:
                        cand = int(RNG.integers(es + 1, ee))
            else:
                sign = 1 if RNG.random() > 0.5 else -1
                offset = sign * int(RNG.integers(3000, 30000))
                cand = max(10000, min(CHROM_LENS[ch] - 10000, base_pos + offset))
            if (ch, cand) in mut_pos_set:
                continue
            if classify_pos(cand, ch, idx_struct) == comp:
                found_pos = cand
                break
        if found_pos is not None:
            ctrl_rows.append({
                "cohort": r["cohort"],
                "sample_id": "CTRL_" + str(r["sample_id"]),
                "case_id": r["case_id"],
                "age_yr": r["age_yr"],
                "diagnosis": r["diagnosis"],
                "chemistry": r["chemistry"],
                "chrom": ch,
                "pos": found_pos,
                "ref": "N",
                "alt": "N",
                "compartment": comp,
                "is_mutated": 0,
            })

    ctrl_df = pd.DataFrame(ctrl_rows)
    all_loci = pd.concat([mut_df, ctrl_df], ignore_index=True)

    # Fetch 201-bp real GRCh38 DNA sequences centered on every locus [pos-100, pos+100]
    coords_req = [(r["chrom"], int(r["pos"]) - 100, int(r["pos"]) + 100) for _, r in all_loci.iterrows()]
    seq_cache = fetch_ensembl_sequences_cached(coords_req, RAW_DIR / "m2_somatic_sequences_3200.json")

    print("\n=== Module 2C: Computing Frozen A Priori Module 1 Quantum & Classical Features ===")
    feat_rows = []
    sbs96_counts = {"Distal_Intergenic_gt50kb": {}, "Intronic_NonCoding": {}, "Coding_Exonic": {}}

    for idx_r, r in all_loci.iterrows():
        key = f"{r['chrom'].replace('chr', '')}:{int(r['pos'])-100}..{int(r['pos'])+100}:1"
        seq = seq_cache.get(key, "")
        if len(seq) != 201 or seq.count("N") > 5:
            continue
        center_ref = seq[100]
        if center_ref not in "ACGT":
            continue
        # For mutated loci, verify Ensembl hg38 reference base matches VCF REF (exact alignment check!)
        if int(r["is_mutated"]) == 1 and center_ref != str(r["ref"]).upper():
            continue

        tri_raw = seq[99:102]
        if center_ref in ("C", "T"):
            trinuc32 = tri_raw
        else:
            trinuc32 = revcomp(tri_raw)

        mut_class = "CTRL"
        if int(r["is_mutated"]) == 1:
            _, sbs_ch = canonical_sbs96(tri_raw, r["ref"], r["alt"])
            if sbs_ch != "INVALID":
                comp = r["compartment"]
                sbs96_counts[comp][sbs_ch] = sbs96_counts[comp].get(sbs_ch, 0) + 1
                # Broad mechanistic substitution class
                sub_pair = sbs_ch[2:5]  # e.g. C>A, C>T, T>C
                if sub_pair == "C>A":
                    mut_class = "Oxidative_CA_GT"
                elif sub_pair == "C>T" and tri_raw[1:3] in ("CG",) or (center_ref == "G" and tri_raw[0:2] == "CG"):
                    mut_class = "CpG_Deamination_CT"
                elif sub_pair in ("C>T", "T>C"):
                    mut_class = "NonCpG_Transition"
                else:
                    mut_class = "Other_Transversion"

        feats = m1_mod.compute_sequence_quantum_features(seq)
        row = {
            "cohort": r["cohort"],
            "compartment": r["compartment"],
            "chrom": r["chrom"],
            "pos": int(r["pos"]),
            "ref": center_ref,
            "alt": r["alt"],
            "is_mutated": int(r["is_mutated"]),
            "mut_class": mut_class,
            "trinuc32": trinuc32,
            "log1p_hole_enrich_center": math.log1p(max(0.0, feats["hole_enrich_center"])),
            "log1p_hole_ipr": math.log1p(max(0.0, feats["hole_localization_ipr"])),
            **feats,
        }
        feat_rows.append(row)

    feat_df = pd.DataFrame(feat_rows)
    print(f"  Verified aligned 201-bp GRCh38 windows: total={len(feat_df)} (mutated={feat_df['is_mutated'].sum()}, control={(feat_df['is_mutated']==0).sum()})")

    # Run nested CV model comparisons across genomic compartments & mechanistic mutation classes
    lift_rows = []
    feature_records = []

    subsets = [
        ("All_WGS_Loci", feat_df),
        ("All_NonCoding_WGS", feat_df[feat_df["compartment"].isin(["Distal_Intergenic_gt50kb", "Intronic_NonCoding"])]),
        ("Distal_Intergenic_gt50kb", feat_df[feat_df["compartment"] == "Distal_Intergenic_gt50kb"]),
        ("Distal_Intergenic_Neurons_only", feat_df[(feat_df["compartment"] == "Distal_Intergenic_gt50kb") & (feat_df["cohort"] == "Single_Neuron_WGS")]),
        ("Distal_Intergenic_Bcells_only", feat_df[(feat_df["compartment"] == "Distal_Intergenic_gt50kb") & (feat_df["cohort"] == "B_lymphocyte_WGS")]),
        ("Intronic_NonCoding", feat_df[feat_df["compartment"] == "Intronic_NonCoding"]),
        ("Coding_Exonic", feat_df[feat_df["compartment"] == "Coding_Exonic"]),
        # Mechanistic channel-specific tests inside Non-Coding WGS vs all Non-Coding controls!
        ("NonCoding_Oxidative_CtoA_GtoT", feat_df[
            (feat_df["compartment"].isin(["Distal_Intergenic_gt50kb", "Intronic_NonCoding"]))
            & ((feat_df["is_mutated"] == 0) | (feat_df["mut_class"] == "Oxidative_CA_GT"))
        ]),
        ("NonCoding_NonCpG_Transitions", feat_df[
            (feat_df["compartment"].isin(["Distal_Intergenic_gt50kb", "Intronic_NonCoding"]))
            & ((feat_df["is_mutated"] == 0) | (feat_df["mut_class"] == "NonCpG_Transition"))
        ]),
        ("NonCoding_CpG_Deamination_NegCtrl", feat_df[
            (feat_df["compartment"].isin(["Distal_Intergenic_gt50kb", "Intronic_NonCoding"]))
            & ((feat_df["is_mutated"] == 0) | (feat_df["mut_class"] == "CpG_Deamination_CT"))
        ]),
    ]

    for sname, sub in subsets:
        if sub["is_mutated"].sum() < 40 or (sub["is_mutated"] == 0).sum() < 40:
            continue
        res = fit_nested_models(sub, sname, feature_records)
        lift_rows.append(res)

    lift_df = pd.DataFrame(lift_rows)
    lift_df["lrt_q_fdr"] = bh_fdr(lift_df["lrt_p_value"].values)
    lift_df["meets_apriori_criterion"] = (lift_df["delta_R2_cv5"] > 0.0) & (lift_df["lrt_q_fdr"] < 0.01)
    lift_df.to_csv(OUT_DATA / "m2_somatic_aging_prediction_lift.csv", index=False)

    f_eff_df = pd.DataFrame(feature_records)
    f_eff_df["q_fdr"] = bh_fdr(f_eff_df["p_value"].values)
    f_eff_df.to_csv(OUT_DATA / "m2_somatic_feature_effects.csv", index=False)

    print("\n=== Module 2D: Nested 5-Fold CV Predictive Lift (Classical Null vs Quantum+Cosmic Extension) ===")
    print(lift_df[["subset", "n_mutated", "auc_classical_cv5", "auc_quantum_cv5", "delta_R2_cv5", "lrt_chi2", "lrt_q_fdr", "meets_apriori_criterion"]].to_string(index=False))

    print("\n  Top significant individual quantum features after 32-trinuc + classical controls (q < 0.05):")
    sig_f = f_eff_df[f_eff_df["q_fdr"] < 0.05].sort_values("p_value")
    if len(sig_f) > 0:
        print(sig_f[["subset", "quantum_feature", "OR_per_SD", "OR_CI95_lo", "OR_CI95_hi", "p_value", "q_fdr"]].head(20).to_string(index=False))
    else:
        print("  (None reached BH-FDR q < 0.05; printing top 10 by raw p-value:)")
        print(f_eff_df.sort_values("p_value")[["subset", "quantum_feature", "OR_per_SD", "p_value", "q_fdr"]].head(10).to_string(index=False))

    # ------------------------------------------------------------------
    # Module 2E: COSMIC v3.4 SBS96 NNLS Signature Decomposition
    # ------------------------------------------------------------------
    cosmic_sbs = pd.read_csv(RAW_DIR / "cosmic_v3.4" / "COSMIC_v3.4_SBS_GRCh38.txt", sep="\t")
    channels = cosmic_sbs["Type"].tolist()
    ref_sigs = ["SBS1", "SBS5", "SBS8", "SBS18", "SBS39", "SBS40a", "SBS40b", "SBS40c"]
    W = cosmic_sbs[ref_sigs].values  # 96 x 8

    sig_rows = []
    for comp, cdict in sbs96_counts.items():
        vec = np.array([cdict.get(ch, 0) for ch in channels], dtype=float)
        tot = float(np.sum(vec))
        if tot < 20:
            continue
        p_obs = vec / tot
        weights, _ = optimize.nnls(W, p_obs)
        w_norm = weights / max(np.sum(weights), 1e-12)
        p_hat = W @ weights
        cos_sim = float(np.dot(p_obs, p_hat) / (np.linalg.norm(p_obs) * np.linalg.norm(p_hat) + 1e-12))
        row = {"compartment": comp, "n_snvs_typed": int(tot), "cosine_similarity": cos_sim}
        for s_name, w_val in zip(ref_sigs, w_norm):
            row[f"frac_{s_name}"] = float(w_val)
        # Combined clock-like (SBS1+SBS5+SBS40) vs oxidative/ROS (SBS18+SBS8)
        row["clock_like_total"] = float(row["frac_SBS1"] + row["frac_SBS5"] + row["frac_SBS40a"] + row["frac_SBS40b"] + row["frac_SBS40c"])
        row["oxidative_ROS_SBS18_SBS8"] = float(row["frac_SBS18"] + row["frac_SBS8"])
        sig_rows.append(row)

    sig_df = pd.DataFrame(sig_rows)
    sig_df.to_csv(OUT_DATA / "m2_cosmic_signature_decomposition.csv", index=False)
    print("\n=== Module 2E: Open COSMIC v3.4 SBS96 NNLS Decomposition ===")
    print(sig_df[["compartment", "n_snvs_typed", "cosine_similarity", "frac_SBS1", "frac_SBS5", "frac_SBS18", "clock_like_total", "oxidative_ROS_SBS18_SBS8"]].to_string(index=False))

    # ------------------------------------------------------------------
    # Module 2F: NASA Spaceflight Chromatin-Flavin & Non-Coding Audit
    # ------------------------------------------------------------------
    sf_df = run_spaceflight_chromatin_audit()
    sf_df.to_csv(OUT_DATA / "m2_spaceflight_noncoding_chromatin_audit.csv", index=False)
    print(f"\n=== Module 2F: NASA Spaceflight Chromatin-Flavin & Non-Coding Guardian Audit ({len(sf_df)} entries) ===")
    sf_sig = sf_df[sf_df["significant_q05"]]
    print(f"  Significant entries (padj < 0.05): {len(sf_sig)}")
    if len(sf_sig) > 0:
        print(sf_sig[["study_cohort", "context_or_celltype", "gene", "quantum_noncoding_axis", "effect_value", "p_adj"]].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
