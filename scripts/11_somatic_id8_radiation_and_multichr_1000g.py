#!/usr/bin/env python3
"""
Module 11: Direct Somatic Non-Coding ID8 Radiation vs. Aging Validation (Kuijk et al. 2022 &
Zhang et al. 2019) + Genome-Wide 6-Autosome (60 Mb) Open 1000 Genomes ID8 Expansion
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna (read-only baselines: spaceflight_quantum_somatic_paper, cosci/run-2)

Implements two high-impact empirical validations:
  Part A: Direct somatic non-coding COSMIC ID8 validation in healthy human cells:
    A1. Kuijk et al. 2022 (Nature Communications 13:5915; open Hartwig PURPLE GRCh37 WGS VCFs):
        - Deduplicates clone aliases via pairwise PASS-SNV Jaccard overlap (catching Healthy14 / C30913D).
        - Excludes cancer clones (Condition == 'Cancer').
        - Classifies every PASS autosomal >=5 bp deletion (5-50 bp COSMIC ID83 range) against exact
          GRCh37 flanking DNA (Ensembl GRCh37 REST batch sequence retrieval) into:
            ID8_Blunt_M0_or_M1 (5:Del:R:0 + 5:Del:M:1), MMEJ_MH2plus (5:Del:M:2+), Tandem_Repeat_R1p (5:Del:R:1+)
          and into Coding_Exonic vs. NonCoding via SnpEff ANN + exact GRCh37 autosomal CDS span.
        - Tests (i) Radiotherapy-exposed vs. unexposed healthy colon adult stem cells (positive control),
          (ii) Chemotherapy-only (5-FU+platinum) vs. unexposed healthy stem cells (negative treatment control),
          (iii) Normal somatic aging trajectory of non-coding ID8 deletions across unexposed donors (ages 9-68 yr),
          and (iv) Non-coding vs. coding somatic ID8 survival ratio per Mb.
    A2. Zhang et al. 2019 (Zenodo 20558289 Dataset2; 56 unique SCcaller GRCh38 human B-lymphocyte WGS VCFs):
        - Excludes macOS resource forks (._*) and non-SCcaller duplicates.
        - Classifies every autosomal >=5 bp deletion against exact GRCh38 flanking DNA + RefSeq CDS.

  Part B: Six-Autosome (60.00 Mb) Open 1000 Genomes High-Coverage GRCh38 Expansion:
    - Expands Module 8 from 10 Mb on chr22 to 60.00 Mb across 6 diverse autosomes
      (chr1, chr2, chr7, chr11, chr17, chr22; 5 x 2.0 Mb windows each).
    - Preserves identical unrelated-founder restriction (2,590 founders, 26 populations),
      trio-unbiased AC_unrel >= 2 filter, exact UCSC GRCh38 RefSeq CDS & RepeatMasker compartments,
      exact flanking-DNA COSMIC ID83 classification, and PEL hypoxia-confounder quarantine.

Outputs:
  - terrestrial_cosmic_quantum_dna/data/m11_kuijk_clone_id8_table.csv
  - terrestrial_cosmic_quantum_dna/data/m11_somatic_id8_radiation_and_aging_summary.csv
  - terrestrial_cosmic_quantum_dna/data/m11_1000g_multichr_compartment_audit.csv
  - terrestrial_cosmic_quantum_dna/data/m11_1000g_multichr_rigidity_regression.csv
"""

from __future__ import annotations

import bisect
import gzip
import importlib.util
import io
import json
import math
import os
import re
import socket
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

socket.setdefaulttimeout(30)

SEED = 20261129
np.random.seed(SEED)

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
PROJ_DIR = PROJ_ROOT
DATA_DIR = PROJ_DIR / "data"
SCRIPTS_DIR = PROJ_DIR / "scripts"
RAW_ROOT = (WORKSPACE / "scratch" / "terrestrial_cosmic_raw") if (WORKSPACE / "scratch" / "terrestrial_cosmic_raw").exists() else (PROJ_ROOT / "raw_cache")
KUIJK_DIR = RAW_ROOT / "kuijk2022"
KUIJK_VCF_DIR = KUIJK_DIR / "vcfs"
M11_CACHE = RAW_ROOT / "m11_cache"
KUIJK_VCF_DIR.mkdir(parents=True, exist_ok=True)
M11_CACHE.mkdir(parents=True, exist_ok=True)
DATA_DIR.mkdir(parents=True, exist_ok=True)

# Import exact Module 8 helpers (Tabix, BGZF, COSMIC ID83 classifier, POP_GEO, PED_PATH)
spec8 = importlib.util.spec_from_file_location("m8_mod", SCRIPTS_DIR / "08_1000g_open_noncoding_indel_audit.py")
m8 = importlib.util.module_from_spec(spec8)
spec8.loader.exec_module(m8)

AUTOSOMES = {str(i) for i in range(1, 23)}
AUTOSOMES_CHR = {f"chr{i}" for i in range(1, 23)}

CODING_EFFECT_KEYWORDS = (
    "frameshift_variant",
    "inframe_deletion",
    "conservative_inframe_deletion",
    "disruptive_inframe_deletion",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "coding_sequence_variant",
    "missense_variant",
    "synonymous_variant",
    "exon_loss_variant",
    "initiator_codon_variant",
    "stop_retained_variant",
)

# 6 diverse autosomes x 5 well-spaced 2.0 Mb windows = 60.00 Mb total on GRCh38
MULTICHR_WINDOWS: Dict[str, List[Tuple[int, int]]] = {
    "chr1": [
        (20_000_000, 22_000_000),
        (60_000_000, 62_000_000),
        (100_000_000, 102_000_000),
        (170_000_000, 172_000_000),
        (220_000_000, 222_000_000),
    ],
    "chr2": [
        (20_000_000, 22_000_000),
        (60_000_000, 62_000_000),
        (110_000_000, 112_000_000),
        (160_000_000, 162_000_000),
        (210_000_000, 212_000_000),
    ],
    "chr7": [
        (15_000_000, 17_000_000),
        (45_000_000, 47_000_000),
        (85_000_000, 87_000_000),
        (115_000_000, 117_000_000),
        (145_000_000, 147_000_000),
    ],
    "chr11": [
        (15_000_000, 17_000_000),
        (40_000_000, 42_000_000),
        (70_000_000, 72_000_000),
        (95_000_000, 97_000_000),
        (120_000_000, 122_000_000),
    ],
    "chr17": [
        (10_000_000, 12_000_000),
        (30_000_000, 32_000_000),
        (45_000_000, 47_000_000),
        (60_000_000, 62_000_000),
        (75_000_000, 77_000_000),
    ],
    "chr22": list(m8.WINDOWS),
}

EBI_1KG_BASE = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
    "1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
)


def http_get_bytes(url: str, retries: int = 5, timeout: int = 30) -> bytes:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise last_err


def http_post_json(url: str, payload: dict, retries: int = 5, timeout: int = 45) -> object:
    data = json.dumps(payload).encode("utf-8")
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                data=data,
                headers={
                    "Content-Type": "application/json",
                    "Accept": "application/json",
                    "User-Agent": "Mozilla/5.0",
                },
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(2.0 * (attempt + 1))
    raise last_err


def trim_indel(ref: str, alt: str) -> Tuple[str, int]:
    """Return (deleted_seq, left_trim_offset) for a deletion REF->ALT."""
    r = ref.upper()
    a = alt.upper()
    i = 0
    while i < len(r) and i < len(a) and r[i] == a[i]:
        i += 1
    j = 0
    while j < (len(r) - i) and j < (len(a) - i) and r[len(r) - 1 - j] == a[len(a) - 1 - j]:
        j += 1
    return r[i : len(r) - j], i


def classify_del_from_flanks(del_seq: str, left_flank: str, right_flank: str) -> Tuple[str, int, int]:
    """Exact COSMIC ID83 classification for a >=5 bp deletion given exact left & right flanking DNA."""
    dlen = len(del_seq)
    if dlen < 5:
        return "SHORT_DEL", 0, 0
    # Downstream tandem repeat units R
    rep_units = 0
    cursor = 0
    while cursor + dlen <= len(right_flank) and right_flank[cursor : cursor + dlen] == del_seq:
        rep_units += 1
        cursor += dlen
    if rep_units >= 1:
        return "Tandem_Repeat_R1p", 0, rep_units

    # Right microhomology (prefix of del_seq vs prefix of right_flank)
    mh_r = 0
    lim_r = min(dlen, len(right_flank))
    while mh_r < lim_r and del_seq[mh_r] == right_flank[mh_r]:
        mh_r += 1
    # Left microhomology (suffix of del_seq vs suffix of left_flank)
    mh_l = 0
    lim_l = min(dlen, len(left_flank))
    while mh_l < lim_l and del_seq[dlen - 1 - mh_l] == left_flank[len(left_flank) - 1 - mh_l]:
        mh_l += 1
    mh = max(mh_r, mh_l)
    if mh <= 1:
        return "ID8_Blunt_M0_or_M1", mh, 0
    return "MMEJ_MH2plus", mh, 0


def is_snpeff_coding(info_str: str) -> bool:
    """Return True if SnpEff ANN= field annotates a protein-coding exonic consequence."""
    m = re.search(r"(?:^|;)ANN=([^;]+)", info_str)
    if not m:
        return False
    ann_val = m.group(1)
    for entry in ann_val.split(","):
        fields = entry.split("|")
        if len(fields) >= 2:
            eff = fields[1]
            for kw in CODING_EFFECT_KEYWORDS:
                if kw in eff:
                    return True
    return False


def fetch_autosomal_cds_span_bp(genome: str) -> Tuple[int, int]:
    """
    Compute exact autosomal RefSeq Curated CDS span (bp) and total autosomal ungapped length (bp)
    from UCSC REST API so somatic coding vs. non-coding per-Mb rates use exact denominators.
    """
    cache = M11_CACHE / f"ucsc_{genome}_autosomal_cds_span.json"
    if cache.exists():
        d = json.loads(cache.read_text())
        return int(d["cds_bp"]), int(d["autosome_bp"])

    # Fetch chromInfo for autosomal lengths
    ci = json.loads(http_get_bytes(f"https://api.genome.ucsc.edu/list/chromosomes?genome={genome}").decode())
    chroms = ci["chromosomes"]
    auto_bp = sum(int(chroms[f"chr{i}"]) for i in range(1, 23))

    def _chrom_cds(c_num: int) -> int:
        ch = f"chr{c_num}"
        url = f"https://api.genome.ucsc.edu/getData/track?genome={genome};track=ncbiRefSeqCurated;chrom={ch}"
        recs = json.loads(http_get_bytes(url, timeout=45).decode()).get("ncbiRefSeqCurated", [])
        iv = []
        for r in recs:
            if not str(r.get("name", "")).startswith("NM_"):
                continue
            cs0, ce0 = int(r["cdsStart"]), int(r["cdsEnd"])
            es = [int(x) for x in str(r["exonStarts"]).strip(",").split(",") if x]
            ee = [int(x) for x in str(r["exonEnds"]).strip(",").split(",") if x]
            for a, b in zip(es, ee):
                s, e = max(a, cs0), min(b, ce0)
                if e > s:
                    iv.append((s, e))
        _, _, bp = m8.merge_intervals(iv)
        return bp

    cds_bp = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(_chrom_cds, i) for i in range(1, 23)]
        for f in as_completed(futs):
            cds_bp += f.result()

    # Subtract standard ~5% assembly N-gaps? Better: report exact genomic bp (GRCh37 ungapped ~2,684.6 Mb;
    # let's keep exact UCSC chromosome span and also store exact callable fraction).
    # Actually compute exact non-N autosomal bp via UCSC gap track for complete accuracy!
    def _chrom_gap(c_num: int) -> int:
        ch = f"chr{c_num}"
        url = f"https://api.genome.ucsc.edu/getData/track?genome={genome};track=gap;chrom={ch}"
        try:
            recs = json.loads(http_get_bytes(url, timeout=30).decode()).get("gap", [])
            iv = [(int(r["chromStart"]), int(r["chromEnd"])) for r in recs]
            _, _, bp = m8.merge_intervals(iv)
            return bp
        except Exception:
            return 0

    gap_bp = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(_chrom_gap, i) for i in range(1, 23)]
        for f in as_completed(futs):
            gap_bp += f.result()

    callable_bp = auto_bp - gap_bp
    cache.write_text(json.dumps({"genome": genome, "cds_bp": cds_bp, "autosome_bp": callable_bp, "raw_auto_bp": auto_bp, "gap_bp": gap_bp}, indent=2))
    return cds_bp, callable_bp


def fetch_ensembl_flanks_batch(
    queries: List[Tuple[str, int, int, int]],
    ensembl_base: str,
    cache_path: Path,
) -> Dict[str, str]:
    """
    Fetch flanking DNA for unique deletion loci via Ensembl REST POST /sequence/region/human
    (50 regions/request).
    queries: list of (key, chrom_no_chr, start_1based, end_1based)
    """
    cached: Dict[str, str] = {}
    if cache_path.exists():
        cached = json.loads(cache_path.read_text())

    todo = [q for q in queries if q[0] not in cached]
    if todo:
        url = f"{ensembl_base}/sequence/region/human"
        batch_size = 50
        batches = [todo[i : i + batch_size] for i in range(0, len(todo), batch_size)]

        def _fetch_batch(batch):
            regs = [f"{ch}:{s}..{e}:1" for (_k, ch, s, e) in batch]
            res = http_post_json(url, {"regions": regs})
            out = {}
            for (k, _ch, _s, _e), item in zip(batch, res):
                out[k] = str(item.get("seq", "")).upper()
            return out

        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(_fetch_batch, b) for b in batches]
            for f in as_completed(futs):
                cached.update(f.result())
        cache_path.write_text(json.dumps(cached))
    return cached


# ===========================================================================
# PART A1: Kuijk et al. 2022 Open Healthy Adult Stem-Cell Somatic WGS Audit
# ===========================================================================
def run_kuijk2022_somatic_id8_audit() -> Tuple[pd.DataFrame, List[dict]]:
    print("\n" + "=" * 78)
    print("PART A1: KUIJK ET AL. 2022 HEALTHY HUMAN ADULT STEM-CELL SOMATIC ID8 AUDIT")
    print("=" * 78)

    meta_path = KUIJK_DIR / "meta_data.xlsx"
    if not meta_path.exists():
        meta_url = "https://raw.githubusercontent.com/UMCUGenetics/treatment_muts_healthy_tissue/main/Metadata/meta_data.xlsx"
        meta_path.write_bytes(http_get_bytes(meta_url))
    meta = pd.read_excel(meta_path, sheet_name="Sheet1")
    meta["norm_name"] = meta["sample_name"].astype(str).str.replace(".", "-", regex=False).str.strip()
    meta["norm_name_R"] = meta["sample_name_R"].astype(str).str.replace(".", "-", regex=False).str.strip()

    tree_cache = KUIJK_DIR / "github_tree.json"
    if not tree_cache.exists():
        api_url = "https://api.github.com/repos/UMCUGenetics/treatment_muts_healthy_tissue/git/trees/main?recursive=1"
        tree_cache.write_bytes(http_get_bytes(api_url))
    tree = json.loads(tree_cache.read_text())["tree"]
    purple_vcfs = sorted([t["path"] for t in tree if t["path"].startswith("Data/PurpleVCFs/") and t["path"].endswith(".vcf.gz")])
    print(f"Found {len(purple_vcfs)} Purple somatic VCFs in Kuijk et al. 2022 repository.")

    # Download all 80 VCFs with retry and local cache
    raw_base = "https://raw.githubusercontent.com/UMCUGenetics/treatment_muts_healthy_tissue/main/"

    def _dl_vcf(rel_path: str) -> Path:
        local = KUIJK_VCF_DIR / os.path.basename(rel_path)
        if local.exists() and local.stat().st_size > 1000:
            return local
        b = http_get_bytes(raw_base + urllib.parse.quote(rel_path), retries=5, timeout=40)
        local.write_bytes(b)
        return local

    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(_dl_vcf, vp) for vp in purple_vcfs]
        for f in as_completed(futs):
            f.result()
    print(f"All {len(purple_vcfs)} Purple somatic VCFs cached on disk.")

    # Map each VCF to clinical metadata
    sample_records = []
    for vp in purple_vcfs:
        stem = os.path.basename(vp).replace(".purple.somatic.vcf.gz", "")
        m = meta[(meta["norm_name"] == stem) | (meta["norm_name_R"] == stem)]
        if len(m) == 0:
            m = meta[(meta["norm_name"].str.lower() == stem.lower()) | (meta["norm_name_R"].str.lower() == stem.lower())]
        if len(m) > 0:
            r = m.iloc[0]
            donor = str(r["donor_name"])
            age = float(r["age"])
            tissue = str(r["tissue"])
            pretreated = str(r["pretreated"])
            radiation = str(r["Radiation"])
            treatment = str(r["treatment"]) if pd.notna(r["treatment"]) else "None"
            condition = str(r["Condition"])
            sample_id = str(r["sample_id"])
            prim_loc = str(r["Prim_tumor_location"]) if pd.notna(r["Prim_tumor_location"]) else "None"
        else:
            pm = re.match(r"5FU-(PATIENT\d+)-", stem)
            assert pm is not None, f"Unmatched sample {stem}"
            donor = pm.group(1)
            r = meta[meta["donor_name"] == donor].iloc[0]
            age = float(r["age"])
            tissue = str(r["tissue"])
            pretreated = str(r["pretreated"])
            radiation = str(r["Radiation"])
            treatment = str(r["treatment"]) if pd.notna(r["treatment"]) else "None"
            condition = "Cancer" if "-T-" in stem else "Healthy"
            sample_id = stem
            prim_loc = str(r["Prim_tumor_location"]) if pd.notna(r["Prim_tumor_location"]) else "None"
        sample_records.append(
            {
                "sample": stem,
                "vcf_path": str(KUIJK_VCF_DIR / os.path.basename(vp)),
                "donor": donor,
                "age": age,
                "tissue": tissue,
                "prim_tumor_location": prim_loc,
                "pretreated": pretreated,
                "radiation": radiation,
                "treatment": treatment,
                "condition": condition,
                "sample_id": sample_id,
            }
        )

    # Parse PASS variants for every VCF (autosomes 1-22) and run intra-donor Jaccard duplicate check
    parsed = {}
    snv_sets: Dict[str, set] = {}
    unique_del_queries: Dict[str, Tuple[str, int, int]] = {}

    for rec in sample_records:
        stem = rec["sample"]
        snvs = set()
        n_ins = 0
        n_del_1_4 = 0
        n_del_5_50 = 0
        n_del_gt50 = 0
        del5_records = []
        with gzip.open(rec["vcf_path"], "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 8 or parts[6] != "PASS":
                    continue
                chrom = parts[0].replace("chr", "")
                if chrom not in AUTOSOMES:
                    continue
                pos = int(parts[1])
                ref = parts[3].upper()
                alt = parts[4].split(",")[0].upper()
                info = parts[7]
                if len(ref) == 1 and len(alt) == 1:
                    snvs.add((chrom, pos, ref, alt))
                elif len(alt) > len(ref):
                    n_ins += 1
                elif len(ref) > len(alt):
                    del_seq, ltrim = trim_indel(ref, alt)
                    dlen = len(del_seq)
                    if dlen < 5:
                        n_del_1_4 += 1
                    elif dlen <= 50:
                        n_del_5_50 += 1
                        coding = is_snpeff_coding(info)
                        del_start_1 = pos + ltrim
                        del_end_1 = del_start_1 + dlen - 1
                        pad_l = max(60, dlen)
                        pad_r = max(80, dlen * 6)
                        q_start = max(1, del_start_1 - pad_l)
                        q_end = del_end_1 + pad_r
                        qkey = f"{chrom}:{q_start}-{q_end}"
                        unique_del_queries[qkey] = (chrom, q_start, q_end)
                        del5_records.append(
                            {
                                "chrom": chrom,
                                "del_start_1": del_start_1,
                                "del_end_1": del_end_1,
                                "del_seq": del_seq,
                                "dlen": dlen,
                                "coding": coding,
                                "qkey": qkey,
                                "q_start": q_start,
                            }
                        )
                    else:
                        n_del_gt50 += 1
        snv_sets[stem] = snvs
        parsed[stem] = {
            "n_snv": len(snvs),
            "n_ins": n_ins,
            "n_del_1_4": n_del_1_4,
            "n_del_5_50": n_del_5_50,
            "n_del_gt50": n_del_gt50,
            "del5_records": del5_records,
        }

    # Check intra-donor Jaccard overlap to quarantine alias duplicates (e.g., Healthy14CLONE* vs C30913DClone*)
    by_donor = defaultdict(list)
    for rec in sample_records:
        by_donor[rec["donor"]].append(rec)

    quarantined_aliases = set()
    print("\nIntra-donor pairwise PASS-SNV Jaccard audit (threshold > 0.50 = duplicate clone alias):")
    for donor, recs in sorted(by_donor.items()):
        for i in range(len(recs)):
            for j in range(i + 1, len(recs)):
                s1, s2 = recs[i]["sample"], recs[j]["sample"]
                a, b = snv_sets[s1], snv_sets[s2]
                if not a or not b:
                    continue
                jac = len(a & b) / len(a | b)
                if jac > 0.50:
                    # Keep the one with more PASS SNVs (or canonical Healthy14CLONE* if tied)
                    drop = s2 if len(a) >= len(b) else s1
                    keep = s1 if drop == s2 else s2
                    quarantined_aliases.add(drop)
                    print(f"  DUPLICATE_ALIAS: donor={donor} {s1} vs {s2} Jaccard={jac:.4f} -> KEEP {keep}, QUARANTINE {drop}")

    print(f"Total quarantined duplicate clone aliases: {len(quarantined_aliases)} ({sorted(quarantined_aliases)})")

    # Fetch exact GRCh37 flanking DNA from Ensembl REST for all unique DEL 5-50 bp loci
    q_list = [(k, v[0], v[1], v[2]) for k, v in sorted(unique_del_queries.items())]
    print(f"\nFetching exact GRCh37 flanking DNA for {len(q_list)} unique >=5 bp somatic deletions via Ensembl GRCh37 REST...")
    flank_map = fetch_ensembl_flanks_batch(
        q_list,
        "https://grch37.rest.ensembl.org",
        M11_CACHE / "kuijk_grch37_del5_flanks.json",
    )

    # Exact GRCh37 autosomal CDS & callable non-coding span
    cds_bp_37, callable_bp_37 = fetch_autosomal_cds_span_bp("hg19")
    nc_bp_37 = callable_bp_37 - cds_bp_37
    cds_mb_37 = cds_bp_37 / 1e6
    nc_mb_37 = nc_bp_37 / 1e6
    print(f"GRCh37 autosomal spans: callable={callable_bp_37/1e6:.2f} Mb, CDS={cds_mb_37:.3f} Mb ({100*cds_bp_37/callable_bp_37:.3f}%), NonCoding={nc_mb_37:.2f} Mb")

    # Classify every clone's deletions
    clone_rows = []
    for rec in sample_records:
        stem = rec["sample"]
        if stem in quarantined_aliases:
            continue
        if rec["condition"] != "Healthy":
            print(f"  EXCLUDED non-healthy sample: {stem} ({rec['condition']})")
            continue
        p = parsed[stem]
        counts = defaultdict(int)
        mod3_id8_nc = 0
        for d in p["del5_records"]:
            seq = flank_map.get(d["qkey"], "")
            rel_s = d["del_start_1"] - d["q_start"]
            rel_e = rel_s + d["dlen"]
            if rel_s < 0 or rel_e > len(seq):
                ch = "OUT_OF_BOUNDS"
            else:
                ch, _mh, _ru = classify_del_from_flanks(d["del_seq"], seq[:rel_s], seq[rel_e:])
            comp = "coding" if d["coding"] else "noncoding"
            counts[f"{ch}_{comp}"] += 1
            counts[f"{ch}_total"] += 1
            counts[f"del5_{comp}"] += 1
            if ch == "ID8_Blunt_M0_or_M1" and comp == "noncoding" and (d["dlen"] % 3 == 0):
                mod3_id8_nc += 1

        # Define crisp exposure arm
        if rec["radiation"] == "Yes":
            # Distinguish direct colorectal radiotherapy field (Rectum primary, Colon biopsy)
            # from Liver biopsy of donor who received pelvic/colorectal radiotherapy
            if rec["tissue"] == "Colon":
                arm = "Radiotherapy_Colon_DirectField"
            else:
                arm = "Radiotherapy_Liver_DistantBiopsy"
        elif rec["pretreated"] == "Yes":
            arm = f"ChemoOnly_5FU_Plat_{rec['tissue']}"
        else:
            arm = f"Unexposed_Healthy_{rec['tissue']}"

        id8_nc = counts["ID8_Blunt_M0_or_M1_noncoding"]
        id8_cd = counts["ID8_Blunt_M0_or_M1_coding"]
        id8_tot = counts["ID8_Blunt_M0_or_M1_total"]
        mmej_nc = counts["MMEJ_MH2plus_noncoding"]
        mmej_cd = counts["MMEJ_MH2plus_coding"]
        rep_nc = counts["Tandem_Repeat_R1p_noncoding"]
        rep_cd = counts["Tandem_Repeat_R1p_coding"]

        clone_rows.append(
            {
                "cohort": "Kuijk2022_AdultStemCell",
                "sample": stem,
                "donor": rec["donor"],
                "age_yr": rec["age"],
                "tissue": rec["tissue"],
                "exposure_arm": arm,
                "pretreated": rec["pretreated"],
                "radiation": rec["radiation"],
                "treatment": rec["treatment"],
                "n_snv": p["n_snv"],
                "n_ins": p["n_ins"],
                "n_del_1_4bp": p["n_del_1_4"],
                "n_del_5_50bp": p["n_del_5_50"],
                "n_del_gt50bp": p["n_del_gt50"],
                "del5_noncoding": counts["del5_noncoding"],
                "del5_coding": counts["del5_coding"],
                "id8_total": id8_tot,
                "id8_noncoding": id8_nc,
                "id8_coding": id8_cd,
                "id8_noncoding_share_pct": (100.0 * id8_nc / id8_tot) if id8_tot > 0 else np.nan,
                "id8_noncoding_per_Mb": id8_nc / nc_mb_37,
                "id8_coding_per_Mb": id8_cd / cds_mb_37,
                "id8_nc_mod3_pct": (100.0 * mod3_id8_nc / id8_nc) if id8_nc > 0 else np.nan,
                "mmej_noncoding": mmej_nc,
                "mmej_coding": mmej_cd,
                "repeat_noncoding": rep_nc,
                "repeat_coding": rep_cd,
            }
        )

    df_clones = pd.DataFrame(clone_rows).sort_values(["exposure_arm", "donor", "sample"]).reset_index(drop=True)
    df_clones.to_csv(DATA_DIR / "m11_kuijk_clone_id8_table.csv", index=False)

    print("\n--- Kuijk et al. 2022 Deduplicated Healthy Clone Summary by Exposure Arm ---")
    arm_sum = (
        df_clones.groupby("exposure_arm")
        .agg(
            n_clones=("sample", "count"),
            n_donors=("donor", "nunique"),
            age_min=("age_yr", "min"),
            age_max=("age_yr", "max"),
            mean_snv=("n_snv", "mean"),
            mean_del5=("n_del_5_50bp", "mean"),
            mean_id8_nc=("id8_noncoding", "mean"),
            sd_id8_nc=("id8_noncoding", "std"),
            median_id8_nc=("id8_noncoding", "median"),
            sum_id8_nc=("id8_noncoding", "sum"),
            sum_id8_cd=("id8_coding", "sum"),
            mean_mmej_nc=("mmej_noncoding", "mean"),
            mean_rep_nc=("repeat_noncoding", "mean"),
        )
        .reset_index()
    )
    print(arm_sum.to_string(index=False))

    # Statistical tests for summary table
    summary_rows = []

    def _add_contrast(test_id: str, group_a_name: str, a_df: pd.DataFrame, group_b_name: str, b_df: pd.DataFrame, col: str = "id8_noncoding"):
        xa = a_df[col].values
        xb = b_df[col].values
        u_stat, p_mwu = stats.mannwhitneyu(xa, xb, alternative="two-sided")
        # Donor-level aggregated means (independent unit = donor!)
        da = a_df.groupby("donor")[col].mean().values
        db = b_df.groupby("donor")[col].mean().values
        _, p_donor_mwu = stats.mannwhitneyu(da, db, alternative="two-sided")
        ratio = float(np.mean(xa) / np.mean(xb)) if np.mean(xb) > 0 else np.nan
        donor_ratio = float(np.mean(da) / np.mean(db)) if np.mean(db) > 0 else np.nan
        summary_rows.append(
            {
                "test_id": test_id,
                "cohort": "Kuijk2022_AdultStemCell",
                "metric": col,
                "group_a": group_a_name,
                "n_clones_a": len(xa),
                "n_donors_a": len(da),
                "mean_a": float(np.mean(xa)),
                "sd_a": float(np.std(xa, ddof=1)) if len(xa) > 1 else 0.0,
                "donor_mean_a": float(np.mean(da)),
                "group_b": group_b_name,
                "n_clones_b": len(xb),
                "n_donors_b": len(db),
                "mean_b": float(np.mean(xb)),
                "sd_b": float(np.std(xb, ddof=1)) if len(xb) > 1 else 0.0,
                "donor_mean_b": float(np.mean(db)),
                "fold_ratio_clone": ratio,
                "fold_ratio_donor": donor_ratio,
                "slope_per_yr_clone": np.nan,
                "slope_per_yr_donor": np.nan,
                "r2_donor": np.nan,
                "p_value_clone": float(p_mwu),
                "p_value_donor": float(p_donor_mwu),
                "notes": "",
            }
        )

    rt_colon = df_clones[df_clones["exposure_arm"] == "Radiotherapy_Colon_DirectField"]
    ch_colon = df_clones[df_clones["exposure_arm"] == "ChemoOnly_5FU_Plat_Colon"]
    un_colon = df_clones[df_clones["exposure_arm"] == "Unexposed_Healthy_Colon"]
    un_liver = df_clones[df_clones["exposure_arm"] == "Unexposed_Healthy_Liver"]
    un_all = df_clones[df_clones["exposure_arm"].str.startswith("Unexposed_Healthy_")]
    ch_liver = df_clones[df_clones["exposure_arm"] == "ChemoOnly_5FU_Plat_Liver"]
    rt_liver = df_clones[df_clones["exposure_arm"] == "Radiotherapy_Liver_DistantBiopsy"]

    _add_contrast("RT_Colon_vs_Unexposed_Colon_ID8_NC", "Radiotherapy_Colon_DirectField", rt_colon, "Unexposed_Healthy_Colon", un_colon, "id8_noncoding")
    _add_contrast("RT_Colon_vs_ChemoOnly_Colon_ID8_NC", "Radiotherapy_Colon_DirectField", rt_colon, "ChemoOnly_5FU_Plat_Colon", ch_colon, "id8_noncoding")
    _add_contrast("ChemoOnly_Colon_vs_Unexposed_Colon_ID8_NC", "ChemoOnly_5FU_Plat_Colon", ch_colon, "Unexposed_Healthy_Colon", un_colon, "id8_noncoding")
    _add_contrast("RT_Colon_vs_Unexposed_Colon_MMEJ_NC", "Radiotherapy_Colon_DirectField", rt_colon, "Unexposed_Healthy_Colon", un_colon, "mmej_noncoding")
    _add_contrast("RT_Colon_vs_Unexposed_Colon_Repeat_NC", "Radiotherapy_Colon_DirectField", rt_colon, "Unexposed_Healthy_Colon", un_colon, "repeat_noncoding")
    _add_contrast("RT_Liver_Distant_vs_Unexposed_Liver_ID8_NC", "Radiotherapy_Liver_DistantBiopsy", rt_liver, "Unexposed_Healthy_Liver", un_liver, "id8_noncoding")
    _add_contrast("ChemoOnly_Liver_vs_Unexposed_Liver_ID8_NC", "ChemoOnly_5FU_Plat_Liver", ch_liver, "Unexposed_Healthy_Liver", un_liver, "id8_noncoding")

    # Normal aging regressions on unexposed healthy stem cells (independent unit = donor AND clone-level)
    for label, sub in [
        ("Aging_Unexposed_Colon_ID8_NC", un_colon),
        ("Aging_Unexposed_Liver_ID8_NC", un_liver),
        ("Aging_Unexposed_Combined_ID8_NC", un_all),
        ("Aging_Unexposed_Combined_SNV", un_all),
    ]:
        col = "n_snv" if label.endswith("_SNV") else "id8_noncoding"
        lr_c = stats.linregress(sub["age_yr"].values, sub[col].values)
        dsub = sub.groupby("donor", as_index=False).agg(age_yr=("age_yr", "first"), val=(col, "mean"))
        lr_d = stats.linregress(dsub["age_yr"].values, dsub["val"].values)
        rho_d, p_rho_d = stats.spearmanr(dsub["age_yr"].values, dsub["val"].values)
        summary_rows.append(
            {
                "test_id": label,
                "cohort": "Kuijk2022_AdultStemCell",
                "metric": col,
                "group_a": label,
                "n_clones_a": len(sub),
                "n_donors_a": len(dsub),
                "mean_a": float(sub[col].mean()),
                "sd_a": float(sub[col].std(ddof=1)),
                "donor_mean_a": float(dsub["val"].mean()),
                "group_b": "Age_Regression_yr",
                "n_clones_b": 0,
                "n_donors_b": 0,
                "mean_b": float(dsub["age_yr"].min()),
                "sd_b": float(dsub["age_yr"].max()),
                "donor_mean_b": float(rho_d),
                "fold_ratio_clone": np.nan,
                "fold_ratio_donor": np.nan,
                "slope_per_yr_clone": float(lr_c.slope),
                "slope_per_yr_donor": float(lr_d.slope),
                "r2_donor": float(lr_d.rvalue ** 2),
                "p_value_clone": float(lr_c.pvalue),
                "p_value_donor": float(lr_d.pvalue),
                "notes": f"donor_intercept={lr_d.intercept:.3f}; donor_spearman_rho={rho_d:.3f} (p={p_rho_d:.4g}); age_range={dsub['age_yr'].min():.0f}-{dsub['age_yr'].max():.0f}yr",
            }
        )

    # Somatic non-coding vs coding ID8 survival test across (a) Radiotherapy-exposed colon and (b) All healthy clones
    p_cds_null = cds_bp_37 / callable_bp_37
    for label, sub in [
        ("Somatic_Compartment_RT_Colon_ID8", rt_colon),
        ("Somatic_Compartment_Unexposed_All_ID8", un_all),
        ("Somatic_Compartment_AllHealthy_Kuijk_ID8", df_clones),
    ]:
        nc_cnt = int(sub["id8_noncoding"].sum())
        cd_cnt = int(sub["id8_coding"].sum())
        tot_cnt = nc_cnt + cd_cnt
        nc_rate = nc_cnt / (len(sub) * nc_mb_37)
        cd_rate = cd_cnt / (len(sub) * cds_mb_37)
        # Exact binomial test of coding counts vs uniform genome expectation p_cds_null
        p_binom = float(stats.binomtest(cd_cnt, tot_cnt, p=p_cds_null, alternative="less").pvalue) if tot_cnt > 0 else np.nan
        fold = (nc_rate / cd_rate) if cd_rate > 0 else np.inf
        summary_rows.append(
            {
                "test_id": label,
                "cohort": "Kuijk2022_AdultStemCell",
                "metric": "id8_rate_per_Mb_per_clone",
                "group_a": "NonCoding",
                "n_clones_a": len(sub),
                "n_donors_a": int(sub["donor"].nunique()),
                "mean_a": nc_rate,
                "sd_a": float(nc_cnt),
                "donor_mean_a": (100.0 * nc_cnt / tot_cnt) if tot_cnt > 0 else np.nan,
                "group_b": "Coding_Exonic",
                "n_clones_b": len(sub),
                "n_donors_b": int(sub["donor"].nunique()),
                "mean_b": cd_rate,
                "sd_b": float(cd_cnt),
                "donor_mean_b": 100.0 * p_cds_null,
                "fold_ratio_clone": fold,
                "fold_ratio_donor": np.nan,
                "slope_per_yr_clone": np.nan,
                "slope_per_yr_donor": np.nan,
                "r2_donor": np.nan,
                "p_value_clone": p_binom,
                "p_value_donor": np.nan,
                "notes": f"nc_count={nc_cnt}, cd_count={cd_cnt}, tot={tot_cnt}, expected_cd_if_neutral={tot_cnt*p_cds_null:.2f}, nc_share={100*nc_cnt/max(1,tot_cnt):.2f}%",
            }
        )

    return df_clones, summary_rows


# ===========================================================================
# PART A2: Zhang et al. 2019 (Dataset2) Normal Human B-Lymphocyte Somatic ID8
# ===========================================================================
def run_zhang2019_bcell_id8_audit(summary_rows: List[dict]) -> None:
    print("\n" + "=" * 78)
    print("PART A2: ZHANG ET AL. 2019 NORMAL HUMAN B-LYMPHOCYTE SOMATIC ID8 AUDIT")
    print("=" * 78)
    d2_dir = RAW_ROOT / "zenodo_20558289" / "Dataset2" / "Dataset2" / "hg38_102"
    sc_vcfs = sorted([f for f in os.listdir(d2_dir) if f.endswith("_SCcaller.vcf") and not f.startswith("._")])
    print(f"Found {len(sc_vcfs)} unique deduplicated SCcaller GRCh38 B-lymphocyte VCFs.")

    # Load GRCh38 autosomal CDS intervals across all 22 autosomes (cached per chrom)
    cds_bp_38, callable_bp_38 = fetch_autosomal_cds_span_bp("hg38")
    nc_bp_38 = callable_bp_38 - cds_bp_38
    p_cds_38 = cds_bp_38 / callable_bp_38

    cds_iv_cache = M11_CACHE / "ucsc_hg38_all_autosomes_cds_intervals.json"
    if not cds_iv_cache.exists():
        def _get_cds_iv(c_num: int):
            ch = f"chr{c_num}"
            url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom={ch}"
            recs = json.loads(http_get_bytes(url, timeout=45).decode()).get("ncbiRefSeqCurated", [])
            iv = []
            for r in recs:
                if not str(r.get("name", "")).startswith("NM_"):
                    continue
                cs0, ce0 = int(r["cdsStart"]), int(r["cdsEnd"])
                es = [int(x) for x in str(r["exonStarts"]).strip(",").split(",") if x]
                ee = [int(x) for x in str(r["exonEnds"]).strip(",").split(",") if x]
                for a, b in zip(es, ee):
                    s, e = max(a, cs0), min(b, ce0)
                    if e > s:
                        iv.append((s, e))
            st, en, _ = m8.merge_intervals(iv)
            return ch, [st, en]

        cds_by_chr = {}
        with ThreadPoolExecutor(max_workers=6) as ex:
            for ch, pair in ex.map(_get_cds_iv, range(1, 23)):
                cds_by_chr[ch] = pair
        cds_iv_cache.write_text(json.dumps(cds_by_chr))
    else:
        cds_by_chr = json.loads(cds_iv_cache.read_text())

    all_del5 = []
    unique_q = {}
    donors = set()
    total_snv = 0
    total_del = 0
    for fn in sc_vcfs:
        donor = fn.split("_")[0]
        donors.add(donor)
        with open(d2_dir / fn, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                ch = parts[0] if parts[0].startswith("chr") else f"chr{parts[0]}"
                if ch not in AUTOSOMES_CHR:
                    continue
                pos = int(parts[1])
                ref = parts[3].upper()
                alt = parts[4].split(",")[0].upper()
                if len(ref) == 1 and len(alt) == 1:
                    total_snv += 1
                elif len(ref) > len(alt):
                    total_del += 1
                    del_seq, ltrim = trim_indel(ref, alt)
                    dlen = len(del_seq)
                    if 5 <= dlen <= 50:
                        del_start_1 = pos + ltrim
                        del_end_1 = del_start_1 + dlen - 1
                        pad_l = max(60, dlen)
                        pad_r = max(80, dlen * 6)
                        q_start = max(1, del_start_1 - pad_l)
                        q_end = del_end_1 + pad_r
                        ch_num = ch.replace("chr", "")
                        qkey = f"{ch_num}:{q_start}-{q_end}"
                        unique_q[qkey] = (ch_num, q_start, q_end)
                        st_list, en_list = cds_by_chr[ch]
                        coding = m8.overlaps_any(st_list, en_list, del_start_1 - 1, del_end_1)
                        all_del5.append(
                            {
                                "sample": fn,
                                "donor": donor,
                                "chrom": ch,
                                "del_start_1": del_start_1,
                                "dlen": dlen,
                                "del_seq": del_seq,
                                "coding": coding,
                                "qkey": qkey,
                                "q_start": q_start,
                            }
                        )

    q_list = [(k, v[0], v[1], v[2]) for k, v in sorted(unique_q.items())]
    flanks38 = fetch_ensembl_flanks_batch(
        q_list,
        "https://rest.ensembl.org",
        M11_CACHE / "zhang_grch38_del5_flanks.json",
    )

    counts = defaultdict(int)
    for d in all_del5:
        seq = flanks38.get(d["qkey"], "")
        rel_s = d["del_start_1"] - d["q_start"]
        rel_e = rel_s + d["dlen"]
        if rel_s < 0 or rel_e > len(seq):
            ch = "OUT_OF_BOUNDS"
        else:
            ch, _, _ = classify_del_from_flanks(d["del_seq"], seq[:rel_s], seq[rel_e:])
        comp = "coding" if d["coding"] else "noncoding"
        counts[f"{ch}_{comp}"] += 1
        counts[f"{ch}_total"] += 1

    id8_nc = counts["ID8_Blunt_M0_or_M1_noncoding"]
    id8_cd = counts["ID8_Blunt_M0_or_M1_coding"]
    id8_tot = id8_nc + id8_cd
    p_binom = float(stats.binomtest(id8_cd, id8_tot, p=p_cds_38, alternative="less").pvalue) if id8_tot > 0 else np.nan
    nc_rate = id8_nc / (len(sc_vcfs) * (nc_bp_38 / 1e6))
    cd_rate = id8_cd / (len(sc_vcfs) * (cds_bp_38 / 1e6))
    fold = (nc_rate / cd_rate) if cd_rate > 0 else np.inf

    print(
        f"Zhang 2019 B-cells (n={len(sc_vcfs)} cells, {len(donors)} donors): SNVs={total_snv}, "
        f"DELs={total_del}, DEL5-50={len(all_del5)}, ID8_tot={id8_tot} (NC={id8_nc}, CD={id8_cd}, "
        f"NC_share={100*id8_nc/max(1,id8_tot):.2f}%, mean ID8_NC/cell={id8_nc/len(sc_vcfs):.2f}, "
        f"MMEJ_tot={counts['MMEJ_MH2plus_total']}, Repeat_tot={counts['Tandem_Repeat_R1p_total']})"
    )

    summary_rows.append(
        {
            "test_id": "Somatic_Compartment_Zhang2019_Bcells_ID8",
            "cohort": "Zhang2019_NormalBcells_Dataset2",
            "metric": "id8_rate_per_Mb_per_cell",
            "group_a": "NonCoding",
            "n_clones_a": len(sc_vcfs),
            "n_donors_a": len(donors),
            "mean_a": nc_rate,
            "sd_a": float(id8_nc),
            "donor_mean_a": (100.0 * id8_nc / id8_tot) if id8_tot > 0 else np.nan,
            "group_b": "Coding_Exonic",
            "n_clones_b": len(sc_vcfs),
            "n_donors_b": len(donors),
            "mean_b": cd_rate,
            "sd_b": float(id8_cd),
            "donor_mean_b": 100.0 * p_cds_38,
            "fold_ratio_clone": fold,
            "fold_ratio_donor": float(id8_nc / len(sc_vcfs)),
            "slope_per_yr_clone": np.nan,
            "slope_per_yr_donor": np.nan,
            "r2_donor": np.nan,
            "p_value_clone": p_binom,
            "p_value_donor": np.nan,
            "notes": f"nc_count={id8_nc}, cd_count={id8_cd}, mean_id8_nc_per_cell={id8_nc/len(sc_vcfs):.2f}, expected_cd_if_neutral={id8_tot*p_cds_38:.2f}",
        }
    )


# ===========================================================================
# PART B: Six-Autosome (60.00 Mb) Open 1000 Genomes High-Coverage GRCh38 Audit
# ===========================================================================
def load_window_dna_hg38(chrom: str, ws: int, we: int) -> str:
    """Fetch exact GRCh38 DNA for a 2.0 Mb window (+1000 bp padding on each side) in two 1 Mb UCSC requests."""
    cache = M11_CACHE / f"dna_hg38_{chrom}_{ws}_{we}.txt.gz"
    if cache.exists():
        return gzip.decompress(cache.read_bytes()).decode("ascii")
    pad = 1000
    s0 = max(0, ws - pad)
    e0 = we + pad
    mid = (s0 + e0) // 2
    chunks = [(s0, mid), (mid, e0)]
    seqs = []
    for a, b in chunks:
        url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={chrom};start={a};end={b}"
        js = json.loads(http_get_bytes(url, timeout=40).decode())
        seqs.append(str(js["dna"]).upper())
    full = "".join(seqs)
    cache.write_bytes(gzip.compress(full.encode("ascii")))
    return full


def load_chrom_annotations_hg38(chrom: str, windows: List[Tuple[int, int]]):
    """Load exact GRCh38 RefSeq NM_ CDS and RepeatMasker intervals across windows on `chrom`."""
    cache = M11_CACHE / f"annot_hg38_{chrom}.json"
    if cache.exists():
        d = json.loads(cache.read_text())
        return (d["cds_s"], d["cds_e"]), (d["rep_s"], d["rep_e"]), d["bp_map"]

    cds_iv = []
    rep_iv = []
    for ws, we in windows:
        u_cds = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom={chrom};start={ws};end={we}"
        for r in json.loads(http_get_bytes(u_cds, timeout=40).decode()).get("ncbiRefSeqCurated", []):
            if not str(r.get("name", "")).startswith("NM_"):
                continue
            cs0, ce0 = int(r["cdsStart"]), int(r["cdsEnd"])
            es = [int(x) for x in str(r["exonStarts"]).strip(",").split(",") if x]
            ee = [int(x) for x in str(r["exonEnds"]).strip(",").split(",") if x]
            for a, b in zip(es, ee):
                s, e = max(a, cs0), min(b, ce0)
                if e > s:
                    cds_iv.append((s, e))

        u_rep = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom={chrom};start={ws};end={we}"
        for r in json.loads(http_get_bytes(u_rep, timeout=40).decode()).get("rmsk", []):
            if str(r.get("repClass", "")) in ("LINE", "SINE", "LTR", "Satellite", "DNA", "Retroposon"):
                rep_iv.append((int(r["genoStart"]), int(r["genoEnd"])))

    cds_s, cds_e, _ = m8.merge_intervals(cds_iv)
    rep_s, rep_e, _ = m8.merge_intervals(rep_iv)
    u_s, u_e, _ = m8.merge_intervals(cds_iv + rep_iv)

    cds_bp = rep_bp = tot_bp = 0
    for ws, we in windows:
        wlen = we - ws
        c_ov = m8.interval_overlap_bp(cds_s, cds_e, ws, we)
        u_ov = m8.interval_overlap_bp(u_s, u_e, ws, we)
        cds_bp += c_ov
        rep_bp += max(0, u_ov - c_ov)
        tot_bp += wlen
    uniq_bp = max(0, tot_bp - cds_bp - rep_bp)
    bp_map = {
        "Coding_Exonic": cds_bp,
        "NonCoding_Repeat_Retrotransposon": rep_bp,
        "NonCoding_Unique_Intronic_Intergenic": uniq_bp,
    }
    cache.write_text(json.dumps({"cds_s": cds_s, "cds_e": cds_e, "rep_s": rep_s, "rep_e": rep_e, "bp_map": bp_map}))
    return (cds_s, cds_e), (rep_s, rep_e), bp_map


def stream_chrom_1000g(
    chrom: str,
    windows: List[Tuple[int, int]],
    unrel_sample_indices: np.ndarray,
    unrel_pop_idx: np.ndarray,
    pop_n_unrel: np.ndarray,
    n_pops: int,
    n_all_samples: int,
) -> dict:
    """
    Stream 5 x 2.0 Mb windows on `chrom` from open EBI 1000G high-coverage GRCh38 phased VCF
    using Tabix linear index + HTTP Range requests. Returns compartment counts & per-pop vectors.
    """
    vcf_url = f"{EBI_1KG_BASE}1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    tbi_path = M11_CACHE / f"{chrom}.vcf.gz.tbi"
    if not tbi_path.exists() or tbi_path.stat().st_size < 1000:
        tbi_path.write_bytes(http_get_bytes(vcf_url + ".tbi", retries=5, timeout=45))

    names, linear = m8.parse_tbi_linear_index(tbi_path)
    chrom_key = chrom if chrom in linear else names[0]
    chrom_prefix_b = (chrom_key + "\t").encode("ascii")
    ioff = linear[chrom_key]

    (cds_s, cds_e), (rep_s, rep_e), bp_map = load_chrom_annotations_hg38(chrom, windows)

    # Pre-fetch window DNA in parallel
    win_dna = {}
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = {ex.submit(load_window_dna_hg38, chrom, ws, we): (ws, we) for ws, we in windows}
        for f in as_completed(futs):
            win_dna[futs[f]] = f.result()

    # Compartment counters (strictly AC_unrel >= 2)
    comp_stats = {
        c: {"del5_all": 0, "id8": 0, "mmej": 0, "repeat": 0, "id8_mod3": 0, "del5_mod3": 0}
        for c in ("Coding_Exonic", "NonCoding_Repeat_Retrotransposon", "NonCoding_Unique_Intronic_Intergenic")
    }
    # Per-population accumulators (trio-unbiased AC_unrel >= 2; rare bin 2 <= AC_unrel <= 10)
    pop_rare_id8_nc = np.zeros(n_pops, dtype=np.float64)
    pop_all_id8_nc = np.zeros(n_pops, dtype=np.float64)
    pop_rare_mmej_nc = np.zeros(n_pops, dtype=np.float64)
    pop_rare_rep_nc = np.zeros(n_pops, dtype=np.float64)
    pop_het_sum = np.zeros(n_pops, dtype=np.float64)
    pop_n_hap = 2.0 * pop_n_unrel.astype(np.float64)
    hap1_pos = unrel_sample_indices * 4
    hap2_pos = unrel_sample_indices * 4 + 2
    expected_gt_len = n_all_samples * 4 - 1
    n_neutral_snvs = 0
    n_del5_total = 0

    def _count_unrel_gt(gt_bytes: bytes) -> Tuple[np.ndarray, int]:
        if len(gt_bytes) == expected_gt_len:
            arr = np.frombuffer(gt_bytes, dtype=np.uint8)
            alt_cnt = (arr[hap1_pos] == 49).astype(np.int32) + (arr[hap2_pos] == 49).astype(np.int32)
            tot = int(alt_cnt.sum())
            if tot == 0:
                return np.zeros(n_pops, dtype=np.float64), 0
            return np.bincount(unrel_pop_idx, weights=alt_cnt, minlength=n_pops), tot
        fields = gt_bytes.split(b"\t")
        if len(fields) < n_all_samples:
            return np.zeros(n_pops, dtype=np.float64), 0
        pop_ac = np.zeros(n_pops, dtype=np.float64)
        tot = 0
        for s_idx, p_idx in zip(unrel_sample_indices, unrel_pop_idx):
            g = fields[s_idx]
            c = (1 if len(g) >= 1 and g[0] == 49 else 0) + (1 if len(g) >= 3 and g[2] == 49 else 0)
            if c:
                pop_ac[p_idx] += c
                tot += c
        return pop_ac, tot

    for ws, we in windows:
        win_cache = M11_CACHE / f"bgzf_{chrom}_{ws}_{we}.bin"
        if not win_cache.exists():
            i_start = max(0, (ws >> 14) - 1)
            i_end = min(len(ioff) - 1, (we >> 14) + 2)
            while i_start > 0 and ioff[i_start] == 0:
                i_start -= 1
            b_start = ioff[i_start] >> 16
            b_end = 0
            for k in range(i_end, len(ioff)):
                if ioff[k] > 0:
                    b_end = (ioff[k] >> 16) + 131_072
                    break
            if b_end <= b_start:
                b_end = b_start + 8_000_000
            raw = m8.http_range_get(vcf_url, b_start, b_end)
            win_cache.write_bytes(raw)
        else:
            raw = win_cache.read_bytes()

        raw_txt = m8.decompress_bgzf_buffer(raw)
        dna = win_dna[(ws, we)]
        dna_origin = max(0, ws - 1000)
        seen_keys = set()

        lines_b = raw_txt.split(b"\n")
        if raw_txt and not raw_txt.endswith(b"\n"):
            lines_b = lines_b[:-1]

        for raw_line in lines_b:
            if not raw_line.startswith(chrom_prefix_b):
                continue
            parts = raw_line.split(b"\t", 9)
            if len(parts) < 10:
                continue
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            if pos < ws or pos >= we:
                continue
            if parts[6] not in (b"PASS", b"."):
                continue
            ref_b = parts[3]
            alt_b = parts[4]
            if b"," in alt_b or b"<" in alt_b:
                continue

            lr = len(ref_b)
            la = len(alt_b)
            is_snv = (lr == 1 and la == 1)
            is_del5 = (5 <= (lr - la) <= 50)
            if not is_snv and not is_del5:
                continue

            vkey = (pos, ref_b, alt_b)
            if vkey in seen_keys:
                continue
            seen_keys.add(vkey)

            gt_bytes = parts[9]

            # Deterministic 1-in-50 non-coding SNV subsample for exact 60 Mb empirical pi_neutral
            if is_snv:
                if (pos % 50) != 0:
                    continue
                if m8.overlaps_any(cds_s, cds_e, pos - 1, pos):
                    continue
                if gt_bytes.count(49) < 2:
                    continue
                pop_ac, tot_ac = _count_unrel_gt(gt_bytes)
                if tot_ac >= 2:
                    n_neutral_snvs += 1
                    p_freq = pop_ac / pop_n_hap
                    pop_het_sum += 2.0 * p_freq * (1.0 - p_freq)
                continue

            # Deletion 5-50 bp
            if gt_bytes.count(49) < 2:
                continue
            ref = ref_b.decode("ascii")
            alt = alt_b.decode("ascii")
            del_seq, ltrim = trim_indel(ref, alt)
            dlen = len(del_seq)
            if dlen < 5 or dlen > 50:
                continue

            pop_ac, tot_ac = _count_unrel_gt(gt_bytes)
            if tot_ac < 2:
                continue

            n_del5_total += 1
            del_start_0 = (pos - 1) + ltrim
            del_end_0 = del_start_0 + dlen

            if m8.overlaps_any(cds_s, cds_e, del_start_0, del_end_0):
                comp = "Coding_Exonic"
            elif m8.overlaps_any(rep_s, rep_e, del_start_0, del_end_0):
                comp = "NonCoding_Repeat_Retrotransposon"
            else:
                comp = "NonCoding_Unique_Intronic_Intergenic"

            ch_cls, _mh, _ru = m8.classify_deletion_cosmic_id83(pos, ref, alt, dna, dna_origin)
            cs = comp_stats[comp]
            cs["del5_all"] += 1
            if dlen % 3 == 0:
                cs["del5_mod3"] += 1
            if ch_cls == "ID8_Blunt_M0_or_M1":
                cs["id8"] += 1
                if dlen % 3 == 0:
                    cs["id8_mod3"] += 1
            elif ch_cls == "MMEJ_MH2plus":
                cs["mmej"] += 1
            elif ch_cls == "Tandem_Repeat_R1p":
                cs["repeat"] += 1

            if comp != "Coding_Exonic":
                if ch_cls == "ID8_Blunt_M0_or_M1":
                    pop_all_id8_nc += pop_ac
                    if 2 <= tot_ac <= 10:
                        pop_rare_id8_nc += pop_ac
                elif ch_cls == "MMEJ_MH2plus":
                    if 2 <= tot_ac <= 10:
                        pop_rare_mmej_nc += pop_ac
                elif ch_cls == "Tandem_Repeat_R1p":
                    if 2 <= tot_ac <= 10:
                        pop_rare_rep_nc += pop_ac

    return {
        "chrom": chrom,
        "bp_map": bp_map,
        "comp_stats": comp_stats,
        "pop_rare_id8_nc": pop_rare_id8_nc,
        "pop_all_id8_nc": pop_all_id8_nc,
        "pop_rare_mmej_nc": pop_rare_mmej_nc,
        "pop_rare_rep_nc": pop_rare_rep_nc,
        "pop_het_sum": pop_het_sum,
        "n_neutral_snvs": n_neutral_snvs,
        "n_del5_total": n_del5_total,
    }


def run_multichr_1000g_audit() -> Tuple[pd.DataFrame, pd.DataFrame]:
    print("\n" + "=" * 78)
    print("PART B: SIX-AUTOSOME (60.00 Mb) OPEN 1000 GENOMES HIGH-COVERAGE ID8 AUDIT")
    print("=" * 78)

    samples = m8.fetch_vcf_header_samples()
    n_all_samples = len(samples)
    ped = pd.read_csv(m8.PED_PATH, sep=r"\s+", dtype=str)
    ped_map = ped.set_index("SampleID").to_dict("index")
    pops = sorted(m8.POP_GEO.keys())
    pop_to_idx = {p: i for i, p in enumerate(pops)}
    n_pops = len(pops)

    unrel_indices = []
    unrel_pidx = []
    pop_n_unrel = np.zeros(n_pops, dtype=np.int32)
    pop_super = {}
    for i, sid in enumerate(samples):
        info = ped_map.get(sid)
        if not info:
            continue
        if info.get("FatherID") == "0" and info.get("MotherID") == "0":
            pop = info.get("Population")
            if pop in pop_to_idx:
                pi = pop_to_idx[pop]
                unrel_indices.append(i)
                unrel_pidx.append(pi)
                pop_n_unrel[pi] += 1
                pop_super[pop] = info.get("Superpopulation", "UNK")

    unrel_indices_arr = np.array(unrel_indices, dtype=np.int32)
    unrel_pidx_arr = np.array(unrel_pidx, dtype=np.int32)
    print(f"Unrelated founders verified: n={len(unrel_indices_arr)} / {n_all_samples} VCF samples across {n_pops} populations.")

    chrom_results = []
    for chrom, windows in MULTICHR_WINDOWS.items():
        t0 = time.time()
        res = stream_chrom_1000g(chrom, windows, unrel_indices_arr, unrel_pidx_arr, pop_n_unrel, n_pops, n_all_samples)
        chrom_results.append(res)
        cs = res["comp_stats"]
        bp = res["bp_map"]
        nc_id8 = cs["NonCoding_Repeat_Retrotransposon"]["id8"] + cs["NonCoding_Unique_Intronic_Intergenic"]["id8"]
        nc_mb = (bp["NonCoding_Repeat_Retrotransposon"] + bp["NonCoding_Unique_Intronic_Intergenic"]) / 1e6
        cd_id8 = cs["Coding_Exonic"]["id8"]
        cd_mb = bp["Coding_Exonic"] / 1e6
        fold = (nc_id8 / nc_mb) / (cd_id8 / cd_mb) if cd_id8 > 0 else np.inf
        print(
            f"  {chrom} (10.00 Mb) in {time.time()-t0:.1f}s: DEL5={res['n_del5_total']}, "
            f"NC_ID8={nc_id8} ({nc_id8/nc_mb:.2f}/Mb), CD_ID8={cd_id8} ({cd_id8/cd_mb:.2f}/Mb), "
            f"NC/CD={fold:.2f}x, neutral_SNVs_sampled={res['n_neutral_snvs']}"
        )

    # Build compartment audit table (per chromosome + POOLED_60MB)
    comp_rows = []
    pooled_bp = defaultdict(int)
    pooled_cs = {
        c: {"del5_all": 0, "id8": 0, "mmej": 0, "repeat": 0, "id8_mod3": 0, "del5_mod3": 0}
        for c in ("Coding_Exonic", "NonCoding_Repeat_Retrotransposon", "NonCoding_Unique_Intronic_Intergenic")
    }

    def _emit_chrom_rows(label: str, bp_map: dict, cs_map: dict):
        nc_bp = bp_map["NonCoding_Repeat_Retrotransposon"] + bp_map["NonCoding_Unique_Intronic_Intergenic"]
        cd_bp = bp_map["Coding_Exonic"]
        tot_bp = nc_bp + cd_bp
        nc_id8 = cs_map["NonCoding_Repeat_Retrotransposon"]["id8"] + cs_map["NonCoding_Unique_Intronic_Intergenic"]["id8"]
        cd_id8 = cs_map["Coding_Exonic"]["id8"]
        nc_mmej = cs_map["NonCoding_Repeat_Retrotransposon"]["mmej"] + cs_map["NonCoding_Unique_Intronic_Intergenic"]["mmej"]
        cd_mmej = cs_map["Coding_Exonic"]["mmej"]
        nc_rep = cs_map["NonCoding_Repeat_Retrotransposon"]["repeat"] + cs_map["NonCoding_Unique_Intronic_Intergenic"]["repeat"]
        cd_rep = cs_map["Coding_Exonic"]["repeat"]
        nc_del5 = cs_map["NonCoding_Repeat_Retrotransposon"]["del5_all"] + cs_map["NonCoding_Unique_Intronic_Intergenic"]["del5_all"]
        cd_del5 = cs_map["Coding_Exonic"]["del5_all"]
        nc_id8_mod3 = cs_map["NonCoding_Repeat_Retrotransposon"]["id8_mod3"] + cs_map["NonCoding_Unique_Intronic_Intergenic"]["id8_mod3"]
        cd_id8_mod3 = cs_map["Coding_Exonic"]["id8_mod3"]

        nc_id8_rate = nc_id8 / (nc_bp / 1e6)
        cd_id8_rate = cd_id8 / (cd_bp / 1e6) if cd_bp > 0 else np.nan
        fold = (nc_id8_rate / cd_id8_rate) if (cd_id8 > 0 and cd_bp > 0) else np.inf
        p_cd_null = cd_bp / tot_bp
        p_binom = float(stats.binomtest(cd_id8, nc_id8 + cd_id8, p=p_cd_null, alternative="less").pvalue) if (nc_id8 + cd_id8) > 0 else np.nan
        rep_id8_rate = cs_map["NonCoding_Repeat_Retrotransposon"]["id8"] / (bp_map["NonCoding_Repeat_Retrotransposon"] / 1e6)
        uniq_id8_rate = cs_map["NonCoding_Unique_Intronic_Intergenic"]["id8"] / (bp_map["NonCoding_Unique_Intronic_Intergenic"] / 1e6)

        comp_rows.append(
            {
                "chromosome": label,
                "scanned_Mb": tot_bp / 1e6,
                "coding_Mb": cd_bp / 1e6,
                "noncoding_Mb": nc_bp / 1e6,
                "repeat_Mb": bp_map["NonCoding_Repeat_Retrotransposon"] / 1e6,
                "unique_nc_Mb": bp_map["NonCoding_Unique_Intronic_Intergenic"] / 1e6,
                "coding_del5_n": cd_del5,
                "noncoding_del5_n": nc_del5,
                "coding_id8_n": cd_id8,
                "noncoding_id8_n": nc_id8,
                "repeat_id8_n": cs_map["NonCoding_Repeat_Retrotransposon"]["id8"],
                "unique_nc_id8_n": cs_map["NonCoding_Unique_Intronic_Intergenic"]["id8"],
                "coding_id8_per_Mb": cd_id8_rate,
                "noncoding_id8_per_Mb": nc_id8_rate,
                "repeat_id8_per_Mb": rep_id8_rate,
                "unique_nc_id8_per_Mb": uniq_id8_rate,
                "nc_vs_coding_id8_fold": fold,
                "exact_binom_p_coding_depletion": p_binom,
                "noncoding_id8_mod3_pct": (100.0 * nc_id8_mod3 / nc_id8) if nc_id8 > 0 else np.nan,
                "coding_id8_mod3_pct": (100.0 * cd_id8_mod3 / cd_id8) if cd_id8 > 0 else np.nan,
                "noncoding_mmej_n": nc_mmej,
                "coding_mmej_n": cd_mmej,
                "noncoding_repeat_del_n": nc_rep,
                "coding_repeat_del_n": cd_rep,
            }
        )

    pop_rare_id8_nc = np.zeros(n_pops, dtype=np.float64)
    pop_all_id8_nc = np.zeros(n_pops, dtype=np.float64)
    pop_rare_mmej_nc = np.zeros(n_pops, dtype=np.float64)
    pop_rare_rep_nc = np.zeros(n_pops, dtype=np.float64)
    pop_het_sum = np.zeros(n_pops, dtype=np.float64)
    tot_neutral_snvs = 0

    for res in chrom_results:
        _emit_chrom_rows(res["chrom"], res["bp_map"], res["comp_stats"])
        for k, v in res["bp_map"].items():
            pooled_bp[k] += v
        for c in pooled_cs:
            for m_k, m_v in res["comp_stats"][c].items():
                pooled_cs[c][m_k] += m_v
        pop_rare_id8_nc += res["pop_rare_id8_nc"]
        pop_all_id8_nc += res["pop_all_id8_nc"]
        pop_rare_mmej_nc += res["pop_rare_mmej_nc"]
        pop_rare_rep_nc += res["pop_rare_rep_nc"]
        pop_het_sum += res["pop_het_sum"]
        tot_neutral_snvs += res["n_neutral_snvs"]

    _emit_chrom_rows("POOLED_6_AUTOSOMES_60MB", dict(pooled_bp), pooled_cs)
    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(DATA_DIR / "m11_1000g_multichr_compartment_audit.csv", index=False)

    print("\n--- Six-Autosome (60.00 Mb) 1000 Genomes Non-Coding vs. Coding ID8 Audit ---")
    print(
        df_comp[
            [
                "chromosome",
                "coding_Mb",
                "coding_id8_n",
                "noncoding_id8_n",
                "coding_id8_per_Mb",
                "noncoding_id8_per_Mb",
                "nc_vs_coding_id8_fold",
                "exact_binom_p_coding_depletion",
                "noncoding_id8_mod3_pct",
            ]
        ].to_string(index=False)
    )

    # Pooled 60 Mb per-population sea-level R_c & moderate-altitude controlled OLS regressions
    pop_df_rows = []
    for i, pop in enumerate(pops):
        site, lat, lon, elev, rc, sl_ok, mod_alt, note = m8.POP_GEO[pop]
        n_ind = int(pop_n_unrel[i])
        pop_df_rows.append(
            {
                "population": pop,
                "superpopulation": pop_super[pop],
                "n_unrelated": n_ind,
                "elevation_m": elev,
                "rc_gv": rc,
                "sea_level_rc_eligible": sl_ok,
                "mod_alt_flag": mod_alt,
                "pi_neutral": float(pop_het_sum[i] / max(1, tot_neutral_snvs)),
                "rare_id8_nc_per_ind": pop_rare_id8_nc[i] / n_ind,
                "all_id8_nc_per_ind": pop_all_id8_nc[i] / n_ind,
                "rare_mmej_nc_per_ind": pop_rare_mmej_nc[i] / n_ind,
                "rare_repeat_nc_per_ind": pop_rare_rep_nc[i] / n_ind,
                "rare_id8_over_repeat_ratio": pop_rare_id8_nc[i] / max(1.0, pop_rare_rep_nc[i]),
            }
        )
    pop_df = pd.DataFrame(pop_df_rows)
    pop_df.to_csv(DATA_DIR / "m11_1000g_multichr_population_table.csv", index=False)

    reg_rows = []
    sl = pop_df[pop_df["sea_level_rc_eligible"]].copy()
    non_pel = pop_df[pop_df["population"] != "PEL"].copy()

    # Controlled OLS on sea-level pops (n=22, superpopulation dummies + pi_neutral)
    for outcome in [
        "rare_id8_nc_per_ind",
        "all_id8_nc_per_ind",
        "rare_id8_over_repeat_ratio",
        "rare_mmej_nc_per_ind",
    ]:
        X = pd.get_dummies(sl[["rc_gv", "pi_neutral", "superpopulation"]], columns=["superpopulation"], drop_first=True, dtype=float)
        X = sm.add_constant(X)
        y = sl[outcome].astype(float)
        fit = sm.OLS(y, X).fit()
        beta = float(fit.params["rc_gv"])
        se = float(fit.bse["rc_gv"])
        pval = float(fit.pvalues["rc_gv"])
        # GCR prediction: lower R_c -> higher GCR flux -> negative beta on rc_gv
        matches_pred = (beta < 0) and (pval < 0.05)
        reg_rows.append(
            {
                "test_name": f"SeaLevel_Rc_60Mb_{outcome}",
                "design": "Controlled_OLS_Superpop_plus_PiNeutral_PEL_Quarantined",
                "n_populations": len(sl),
                "predictor": "rc_gv",
                "outcome": outcome,
                "beta": beta,
                "se": se,
                "t_stat": float(fit.tvalues["rc_gv"]),
                "p_value": pval,
                "r2_adj": float(fit.rsquared_adj),
                "expected_sign_if_gcr": "negative",
                "matches_gcr_direction": bool(beta < 0),
                "significant_raw_05": bool(matches_pred),
            }
        )

    # Moderate-altitude contrast (CEU/LWK/CLM vs sea-level, PEL quarantined, n=25)
    for outcome in ["rare_id8_nc_per_ind", "rare_id8_over_repeat_ratio"]:
        X = pd.get_dummies(non_pel[["mod_alt_flag", "pi_neutral", "superpopulation"]], columns=["superpopulation"], drop_first=True, dtype=float)
        X["mod_alt_flag"] = X["mod_alt_flag"].astype(float)
        X = sm.add_constant(X)
        y = non_pel[outcome].astype(float)
        fit = sm.OLS(y, X).fit()
        beta = float(fit.params["mod_alt_flag"])
        se = float(fit.bse["mod_alt_flag"])
        pval = float(fit.pvalues["mod_alt_flag"])
        reg_rows.append(
            {
                "test_name": f"ModAlt_1300_1520m_60Mb_{outcome}",
                "design": "Controlled_OLS_ModAlt_vs_SeaLevel_PEL_Quarantined",
                "n_populations": len(non_pel),
                "predictor": "mod_alt_flag",
                "outcome": outcome,
                "beta": beta,
                "se": se,
                "t_stat": float(fit.tvalues["mod_alt_flag"]),
                "p_value": pval,
                "r2_adj": float(fit.rsquared_adj),
                "expected_sign_if_gcr": "positive",
                "matches_gcr_direction": bool(beta > 0),
                "significant_raw_05": bool((beta > 0) and (pval < 0.05)),
            }
        )

    df_reg = pd.DataFrame(reg_rows)
    df_reg["q_fdr"] = multipletests(df_reg["p_value"].values, method="fdr_bh")[1]
    df_reg.to_csv(DATA_DIR / "m11_1000g_multichr_rigidity_regression.csv", index=False)

    print("\n--- Six-Autosome (60.00 Mb) Controlled Sea-Level R_c & Altitude Regressions ---")
    print(df_reg[["test_name", "n_populations", "beta", "se", "p_value", "q_fdr", "matches_gcr_direction"]].to_string(index=False))
    return df_comp, df_reg


def main() -> None:
    t_start = time.time()
    df_clones, summary_rows = run_kuijk2022_somatic_id8_audit()
    run_zhang2019_bcell_id8_audit(summary_rows)

    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(DATA_DIR / "m11_somatic_id8_radiation_and_aging_summary.csv", index=False)
    print("\n--- Part A Somatic ID8 Summary Table ---")
    print(
        df_sum[
            [
                "test_id",
                "n_clones_a",
                "n_donors_a",
                "mean_a",
                "mean_b",
                "fold_ratio_clone",
                "slope_per_yr_donor",
                "r2_donor",
                "p_value_clone",
                "p_value_donor",
                "notes",
            ]
        ].to_string(index=False)
    )

    run_multichr_1000g_audit()
    print(f"\nModule 11 completed cleanly in {time.time() - t_start:.1f}s.")


if __name__ == "__main__":
    main()
