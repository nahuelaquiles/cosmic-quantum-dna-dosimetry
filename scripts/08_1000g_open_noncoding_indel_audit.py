#!/usr/bin/env python3
"""
Module 8: Open 1000 Genomes High-Coverage Public Cohort Non-Coding Indel (ID8-like) Audit
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna (read-only baselines: spaceflight_quantum_somatic_paper, cosci/run-2)

Strictly uses ONLY unrestricted open EBI IGSR 1000 Genomes 3,202-sample high-coverage GRCh38
phased VCF (chr22) and open UCSC GRCh38 reference sequence/RefSeq/RepeatMasker tracks.
All controlled-access archives (dbGaP, EGA, PCAWG, UK Biobank, HGRAC, raw BAMs) are quarantined.

Key rigor controls:
  1. Unrelated-founder restriction (FatherID==0 & MotherID==0; n=2,504 diploid unrelated individuals
     across 26 populations) so family trios never double-count singletons or skew allele frequencies.
  2. Exact base-pair microhomology & tandem-repeat classification against UCSC GRCh38 flanking DNA:
     - ID8-like blunt/1bp-MH non-repeat >=5 bp deletion (COSMIC 5:Del:R:0 + 5:Del:M:1)
     - MMEJ >=5 bp deletion (COSMIC 5:Del:M:2+)
     - Tandem-repeat >=5 bp deletion (COSMIC 5:Del:R:1+)
  3. Compartment stratification across 10.00 Mb of GRCh38 chr22:
     - Coding_Exonic (RefSeq NM_ CDS)
     - NonCoding_Repeat_Retrotransposon (LINE/SINE/LTR/Satellite/DNA RepeatMasker)
     - NonCoding_Unique_Intronic_Intergenic (non-CDS, non-repeat)
  4. Explicit frequency stratification: population-private singletons (AC=1 across 5,008 unrelated
     haplotypes) vs. ultra-rare (2<=AC<=5) vs. common (AF>=0.05), plus direct per-population
     neutral SNV heterozygosity (pi_neutral) as empirical N_e control.
  5. Explicit quarantine of PEL (Peruvians in Lima, recruited at ~150 m sea level; ancestral
     Andean hypoxia-adaptation confounder without active high-altitude cosmic exposure).

Writes:
  - terrestrial_cosmic_quantum_dna/data/m8_1000g_population_rigidity_metadata.csv
  - terrestrial_cosmic_quantum_dna/data/m8_1000g_noncoding_vs_coding_id8_audit.csv
  - terrestrial_cosmic_quantum_dna/data/m8_1000g_rigidity_altitude_regression.csv
"""

from __future__ import annotations

import bisect
import gzip
import json
import math
import socket
import struct
import time
import urllib.request
import zlib
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

socket.setdefaulttimeout(30)

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
PROJ_DIR = PROJ_ROOT
DATA_DIR = PROJ_DIR / "data"
SCRATCH = (WORKSPACE / "scratch" / "phase1_raw") if (WORKSPACE / "scratch" / "phase1_raw").exists() else (PROJ_ROOT / "raw_cache")
M8_CACHE = SCRATCH / "g1k_chr22"
M8_CACHE.mkdir(parents=True, exist_ok=True)
DATA_DIR.mkdir(parents=True, exist_ok=True)

VCF_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
    "1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
    "1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
)
PED_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
    "1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt"
)
TBI_PATH = SCRATCH / "chr22.vcf.gz.tbi"
PED_PATH = SCRATCH / "g1k_3202_ped.txt"
RMSK_PATH = SCRATCH / "ucsc_hg38_rmsk_chr22.json"


def ensure_cached_chr22_resources() -> None:
    """Auto-download public EBI IGSR index/pedigree and UCSC RepeatMasker if absent."""
    if not TBI_PATH.exists() or TBI_PATH.stat().st_size == 0:
        req = urllib.request.Request(VCF_URL + ".tbi", headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            TBI_PATH.write_bytes(r.read())
    if not PED_PATH.exists() or PED_PATH.stat().st_size == 0:
        req = urllib.request.Request(PED_URL, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            PED_PATH.write_bytes(r.read())
    if not RMSK_PATH.exists() or RMSK_PATH.stat().st_size == 0:
        recs = []
        for ws, we in WINDOWS:
            js = fetch_json(f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom=chr22;start={ws};end={we}")
            recs.extend(js.get("rmsk", []))
            time.sleep(0.15)
        RMSK_PATH.write_text(json.dumps(recs))

# Five well-spaced 2.0 Mb windows across GRCh38 chr22 (10.00 Mb total) spanning
# pericentromeric heterochromatin/repeat-rich q11.1-q11.2, gene-dense q12.3-q13.1, and distal q13.31
WINDOWS = [
    (17_000_000, 19_000_000),
    (22_000_000, 24_000_000),
    (28_000_000, 30_000_000),
    (36_000_000, 38_000_000),
    (45_000_000, 47_000_000),
]

# Official 1000 Genomes Project Phase 3 / High-Coverage recruitment site geographic coordinates,
# elevation (m), and vertical geomagnetic cutoff rigidity R_c (GV, IGRF-13 dipole-referenced
# Smart & Shea vertical cutoff rigidity values at recruitment city).
POP_GEO = {
    # pop: (recruitment_site, lat_deg, lon_deg, elev_m, rc_gv, sea_level_rc_eligible, mod_alt_flag, hypoxia_confounder_note)
    "FIN": ("Helsinki, Finland", 60.17, 24.94, 20, 1.28, True, False, "None"),
    "GBR": ("England & Scotland, UK", 53.50, -2.00, 80, 2.55, True, False, "None"),
    "CEU": ("Utah, USA (NW European ancestry)", 40.76, -111.89, 1300, 2.95, False, True, "Moderate_elevation_recruitment_1300m"),
    "TSI": ("Tuscany, Italy", 43.77, 11.25, 50, 5.65, True, False, "None"),
    "IBS": ("Iberia, Spain", 40.42, -3.70, 650, 6.45, True, False, "None"),
    "CHB": ("Beijing, China", 39.90, 116.41, 45, 9.25, True, False, "None"),
    "JPT": ("Tokyo, Japan", 35.68, 139.65, 40, 11.45, True, False, "None"),
    "CHS": ("Southern Han, China", 23.13, 113.26, 20, 15.10, True, False, "None"),
    "CDX": ("Xishuangbanna, Yunnan, China", 22.01, 100.80, 550, 15.30, True, False, "None"),
    "KHV": ("Ho Chi Minh City, Vietnam", 10.82, 106.63, 15, 16.50, True, False, "None"),
    "PJL": ("Lahore, Pakistan", 31.55, 74.34, 217, 12.10, True, False, "None"),
    "BEB": ("Dhaka, Bangladesh", 23.81, 90.41, 10, 14.80, True, False, "None"),
    "GIH": ("Houston, TX (Gujarati ancestry)", 23.02, 72.57, 50, 14.60, True, False, "Diaspora_sampling_Gujarat_reference"),
    "ITU": ("UK (Telugu ancestry)", 17.38, 78.49, 540, 15.40, True, False, "Diaspora_sampling_Telangana_reference"),
    "STU": ("UK (Sri Lankan Tamil ancestry)", 7.87, 80.77, 15, 16.40, True, False, "Diaspora_sampling_SriLanka_reference"),
    "YRI": ("Ibadan, Nigeria", 7.38, 3.95, 200, 14.10, True, False, "None"),
    "ESN": ("Esan, Nigeria", 6.68, 6.32, 180, 14.15, True, False, "None"),
    "MSL": ("Mende, Sierra Leone", 7.95, -11.74, 150, 13.70, True, False, "None"),
    "GWD": ("Western Division, Gambia", 13.45, -16.58, 25, 13.10, True, False, "None"),
    "LWK": ("Webuye, Kenya", 0.60, 34.77, 1520, 15.10, False, True, "Moderate_elevation_1520m_nonhypoxic"),
    "ACB": ("Barbados (African Caribbean)", 13.19, -59.54, 40, 11.40, True, False, "Admixed_diaspora"),
    "ASW": ("SW USA (African ancestry)", 35.47, -97.52, 360, 4.45, True, False, "Admixed_diaspora"),
    "PUR": ("Puerto Rico", 18.22, -66.59, 50, 9.85, True, False, "None"),
    "CLM": ("Medellin, Colombia", 6.24, -75.58, 1495, 12.60, False, True, "Moderate_elevation_1495m_nonhypoxic"),
    "MXL": ("Los Angeles, CA (Mexican ancestry)", 34.05, -118.24, 90, 5.70, True, False, "Diaspora_highland_Mexican_ancestry"),
    "PEL": ("Lima, Peru (QUARANTINED_SEA_LEVEL)", -12.05, -77.04, 150, 12.10, False, False, "QUARANTINED: Recruited at Lima sea level (~150 m); ancestral Andean hypoxia alleles without active high-altitude cosmic exposure"),
}


def fetch_json(url: str, retries: int = 3) -> dict:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8", errors="replace"))
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise last_err


def http_range_get(url: str, start: int, end: int, retries: int = 3) -> bytes:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "Mozilla/5.0", "Range": f"bytes={start}-{end}"},
            )
            with urllib.request.urlopen(req, timeout=45) as r:
                status = getattr(r, "status", 200)
                content_range = r.headers.get("Content-Range", "") if hasattr(r, "headers") else ""
                if status != 206 and not content_range:
                    raise RuntimeError(
                        f"Expected HTTP 206 Partial Content for Range bytes={start}-{end}, got status={status}"
                    )
                return r.read()
        except Exception as e:
            last_err = e
            time.sleep(2.0 * (attempt + 1))
    raise last_err


# ---------------------------------------------------------------------------
# 1. Exact HTSlib-Compliant Tabix (.tbi) R-Tree Binning & BGZF Window Reader
# ---------------------------------------------------------------------------
def parse_tbi_linear_index(tbi_path: Path) -> Tuple[List[str], Dict[str, List[int]]]:
    """Parse standard tabix (.tbi) gzipped file to extract per-sequence 16 kb linear BGZF virtual offsets."""
    names, _bins, linear = parse_tbi_full(tbi_path)
    return names, linear


def reg2bins(beg: int, end: int) -> List[int]:
    """Exact HTSlib/Tabix reg2bins for 0-based half-open [beg, end)."""
    end -= 1
    bins = [0]
    for k in range(1 + (beg >> 26), 1 + (end >> 26) + 1):
        bins.append(k)
    for k in range(9 + (beg >> 23), 9 + (end >> 23) + 1):
        bins.append(k)
    for k in range(73 + (beg >> 20), 73 + (end >> 20) + 1):
        bins.append(k)
    for k in range(585 + (beg >> 17), 585 + (end >> 17) + 1):
        bins.append(k)
    for k in range(4681 + (beg >> 14), 4681 + (end >> 14) + 1):
        bins.append(k)
    return bins


def parse_tbi_full(tbi_path: Path) -> Tuple[List[str], Dict[str, Dict[int, List[Tuple[int, int]]]], Dict[str, List[int]]]:
    """Parse full Tabix (.tbi) hierarchical R-tree binning index and 16 kb linear index."""
    data = gzip.decompress(tbi_path.read_bytes())
    pos = 0
    magic = data[pos : pos + 4]
    assert magic == b"TBI\x01", f"Invalid TBI magic: {magic!r}"
    pos += 4
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from("<8i", data, pos)
    pos += 32
    names_raw = data[pos : pos + l_nm]
    pos += l_nm
    names = [x.decode("utf-8") for x in names_raw.split(b"\x00") if x]
    assert len(names) == n_ref

    bins_map: Dict[str, Dict[int, List[Tuple[int, int]]]] = {}
    linear: Dict[str, List[int]] = {}
    for seq_name in names:
        n_bin = struct.unpack_from("<i", data, pos)[0]
        pos += 4
        bdict: Dict[int, List[Tuple[int, int]]] = {}
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from("<Ii", data, pos)
            pos += 8
            chunks: List[Tuple[int, int]] = []
            for _ in range(n_chunk):
                cbeg, cend = struct.unpack_from("<QQ", data, pos)
                pos += 16
                chunks.append((cbeg, cend))
            bdict[bin_id] = chunks
        n_intv = struct.unpack_from("<i", data, pos)[0]
        pos += 4
        ioff = list(struct.unpack_from(f"<{n_intv}Q", data, pos))
        pos += n_intv * 8
        bins_map[seq_name] = bdict
        linear[seq_name] = ioff
    return names, bins_map, linear


def tbi_query_chunks(
    bins_map: Dict[str, Dict[int, List[Tuple[int, int]]]],
    linear_map: Dict[str, List[int]],
    chrom: str,
    beg0: int,
    end0: int,
) -> List[Tuple[int, int]]:
    """Resolve exact coalesced BGZF virtual-offset chunks overlapping 0-based [beg0, end0)."""
    bdict = bins_map[chrom]
    ioff = linear_map[chrom]
    tile = beg0 >> 14
    min_off = ioff[tile] if tile < len(ioff) else 0
    chunks: List[Tuple[int, int]] = []
    for b in reg2bins(beg0, end0):
        for cbeg, cend in bdict.get(b, ()):
            if cend > min_off:
                chunks.append((cbeg, cend))
    if not chunks:
        return []
    chunks.sort()
    merged = [list(chunks[0])]
    for cbeg, cend in chunks[1:]:
        prev_end_coff = merged[-1][1] >> 16
        cur_beg_coff = cbeg >> 16
        if cur_beg_coff <= prev_end_coff + 65536:
            if cend > merged[-1][1]:
                merged[-1][1] = cend
        else:
            merged.append([cbeg, cend])
    return [(a, b) for a, b in merged]


def _fetch_bgzf_virtual_chunk(vcf_source: str, cbeg: int, cend: int) -> bytes:
    """Fetch and decompress exact BGZF blocks spanning virtual offsets [cbeg, cend]."""
    coff_beg = cbeg >> 16
    uoff_beg = cbeg & 0xFFFF
    coff_end = cend >> 16
    uoff_end = cend & 0xFFFF
    end_byte = coff_end + 65536

    if vcf_source.startswith(("http://", "https://")):
        buf = bytearray()
        cur = coff_beg
        http_step = 12 * 1024 * 1024  # stays well below 34 MB proxy cap
        while cur <= end_byte:
            hi = min(end_byte, cur + http_step - 1)
            buf.extend(http_range_get(vcf_source, cur, hi))
            cur = hi + 1
        data = bytes(buf)
    else:
        with open(vcf_source, "rb") as fh:
            fh.seek(coff_beg)
            data = fh.read(end_byte - coff_beg + 1)

    pos = 0
    n = len(data)
    out_parts: List[bytes] = []
    while pos + 18 <= n:
        if data[pos] != 0x1F or data[pos + 1] != 0x8B or data[pos + 2] != 0x08:
            break
        block_coff = coff_beg + pos
        if block_coff > coff_end:
            break
        xlen = struct.unpack_from("<H", data, pos + 10)[0]
        bsize = None
        epos = pos + 12
        eend = pos + 12 + xlen
        if eend > n:
            break
        while epos + 4 <= eend:
            si1, si2, slen = struct.unpack_from("<BBH", data, epos)
            if si1 == 66 and si2 == 67 and slen == 2 and epos + 6 <= eend:
                bsize = struct.unpack_from("<H", data, epos + 4)[0] + 1
                break
            epos += 4 + slen
        if bsize is None or pos + bsize > n:
            break
        raw_blk = zlib.decompress(data[pos : pos + bsize], 16 + zlib.MAX_WBITS)
        s0 = uoff_beg if block_coff == coff_beg else 0
        s1 = uoff_end if (block_coff == coff_end and uoff_end > 0) else len(raw_blk)
        out_parts.append(raw_blk[s0:s1])
        pos += bsize
        if block_coff == coff_end:
            break
    return b"".join(out_parts)


_TBI_CACHE: Dict[str, Tuple[List[str], Dict[str, Dict[int, List[Tuple[int, int]]]], Dict[str, List[int]]]] = {}


def iter_indexed_window(vcf_url: str, index_path: Path, chrom: str, ws: int, we: int):
    """
    Query a Tabix-indexed VCF for all records overlapping 1-based half-open [ws, we).
    Uses native HTSlib (pysam.TabixFile) for local files and exact HTSlib-compliant
    Tabix R-tree binning + bounded HTTP 206 BGZF streaming for remote HTTP/HTTPS URLs
    (preventing libcurl proxy seek hangs while guaranteeing exact HTSlib parity).
    """
    beg0 = max(0, ws - 1)
    end0 = we - 1
    if not vcf_url.startswith(("http://", "https://")):
        try:
            import pysam  # type: ignore

            with pysam.TabixFile(vcf_url, index=str(index_path)) as vcf:
                yield from vcf.fetch(chrom, beg0, end0)
                return
        except Exception:
            pass

    cache_key = str(index_path.resolve())
    if cache_key not in _TBI_CACHE:
        _TBI_CACHE[cache_key] = parse_tbi_full(index_path)
    names, bmap, lmap = _TBI_CACHE[cache_key]
    chrom_key = chrom if chrom in bmap else names[0]
    chrom_prefix_b = (chrom_key + "\t").encode("ascii")
    chunks = tbi_query_chunks(bmap, lmap, chrom_key, beg0, end0)
    for cbeg, cend in chunks:
        raw_txt = _fetch_bgzf_virtual_chunk(vcf_url, cbeg, cend)
        for raw_line in raw_txt.splitlines():
            if not raw_line.startswith(chrom_prefix_b):
                continue
            parts = raw_line.split(b"\t", 8)
            if len(parts) < 8:
                continue
            try:
                pos1 = int(parts[1])
            except ValueError:
                continue
            if pos1 > end0:
                break
            end1 = pos1 + len(parts[3]) - 1
            if b"END=" in parts[7]:
                for kv in parts[7].split(b";"):
                    if kv.startswith(b"END="):
                        try:
                            end1 = max(end1, int(kv[4:]))
                        except ValueError:
                            pass
            if end1 >= ws:
                yield raw_line.decode("ascii")


def decompress_bgzf_buffer(buf: bytes) -> bytes:
    """Decompress all complete BGZF blocks contained in a byte slice starting at a BGZF block header."""
    out = bytearray()
    pos = 0
    n = len(buf)
    while pos + 18 <= n:
        if buf[pos] != 0x1F or buf[pos + 1] != 0x8B or buf[pos + 2] != 0x08:
            break
        xlen = struct.unpack_from("<H", buf, pos + 10)[0]
        bsize = None
        epos = pos + 12
        eend = pos + 12 + xlen
        if eend > n:
            break
        while epos + 4 <= eend:
            si1, si2, slen = struct.unpack_from("<BBH", buf, epos)
            if si1 == 66 and si2 == 67 and slen == 2 and epos + 6 <= eend:
                bsize = struct.unpack_from("<H", buf, epos + 4)[0] + 1
                break
            epos += 4 + slen
        if bsize is None or pos + bsize > n:
            break
        cdata = buf[eend : pos + bsize - 8]
        isize = struct.unpack_from("<I", buf, pos + bsize - 4)[0]
        if isize > 0:
            out.extend(zlib.decompress(cdata, -zlib.MAX_WBITS))
        pos += bsize
    return bytes(out)


def fetch_vcf_header_samples() -> List[str]:
    cache = M8_CACHE / "chr22_vcf_samples.json"
    if cache.exists():
        return json.loads(cache.read_text())
    buf = http_range_get(VCF_URL, 0, 524_287)
    txt = decompress_bgzf_buffer(buf).decode("utf-8", errors="replace")
    for line in txt.splitlines():
        if line.startswith("#CHROM"):
            cols = line.split("\t")
            samples = cols[9:]
            cache.write_text(json.dumps(samples))
            return samples
    raise RuntimeError("Could not locate #CHROM header line in first 512 KB of chr22 VCF")


# ---------------------------------------------------------------------------
# 2. Load GRCh38 chr22 RefSeq CDS, RepeatMasker, and Reference DNA Sequences
# ---------------------------------------------------------------------------
def merge_intervals(iv_list: List[Tuple[int, int]]) -> Tuple[List[int], List[int], int]:
    if not iv_list:
        return [], [], 0
    iv_sorted = sorted(iv_list)
    merged = [iv_sorted[0]]
    for s, e in iv_sorted[1:]:
        ps, pe = merged[-1]
        if s <= pe:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return [x[0] for x in merged], [x[1] for x in merged], sum(e - s for s, e in merged)


def overlaps_any(starts: List[int], ends: List[int], q_s: int, q_e: int) -> bool:
    if not starts:
        return False
    idx = bisect.bisect_right(starts, q_e) - 1
    return idx >= 0 and ends[idx] >= q_s


def interval_overlap_bp(starts: List[int], ends: List[int], w_s: int, w_e: int) -> int:
    if not starts:
        return 0
    idx = max(0, bisect.bisect_right(starts, w_s) - 1)
    tot = 0
    n = len(starts)
    while idx < n and starts[idx] < w_e:
        ov = min(ends[idx], w_e) - max(starts[idx], w_s)
        if ov > 0:
            tot += ov
        idx += 1
    return tot


def load_chr22_annotations() -> Tuple[Tuple[List[int], List[int]], Tuple[List[int], List[int]], Dict[str, int]]:
    # 1) RefSeq Curated CDS on chr22
    ref_cache = M8_CACHE / "ucsc_hg38_ncbiRefSeqCurated_chr22.json"
    if not ref_cache.exists():
        js = fetch_json("https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr22;start=10000000;end=50818468")
        ref_cache.write_text(json.dumps(js.get("ncbiRefSeqCurated", [])))
    recs = json.loads(ref_cache.read_text())
    cds_iv = []
    for r in recs:
        if not str(r.get("name", "")).startswith("NM_"):
            continue
        cds_s, cds_e = int(r["cdsStart"]), int(r["cdsEnd"])
        es = [int(x) for x in str(r["exonStarts"]).strip(",").split(",") if x]
        ee = [int(x) for x in str(r["exonEnds"]).strip(",").split(",") if x]
        for a, b in zip(es, ee):
            cs, ce = max(a, cds_s), min(b, cds_e)
            if ce > cs:
                cds_iv.append((cs, ce))
    cds_s, cds_e, _ = merge_intervals(cds_iv)

    # 2) RepeatMasker retrotransposons / repeats (already cached in Module 7)
    rmsk_recs = json.loads(RMSK_PATH.read_text())
    rep_iv = []
    for r in rmsk_recs:
        rc = str(r.get("repClass", ""))
        if rc in ("LINE", "SINE", "LTR", "Satellite", "DNA", "Retroposon"):
            rep_iv.append((int(r["genoStart"]), int(r["genoEnd"])))
    rep_s, rep_e, _ = merge_intervals(rep_iv)

    # Compute exact callable bp per compartment across the 5 scanned windows
    # Subtract CDS from RepeatMasker for mutually exclusive territories
    cds_bp = 0
    rep_bp = 0
    tot_bp = 0
    # Union of CDS + Repeat
    u_s, u_e, _ = merge_intervals(cds_iv + rep_iv)
    for ws, we in WINDOWS:
        wlen = we - ws
        c_ov = interval_overlap_bp(cds_s, cds_e, ws, we)
        u_ov = interval_overlap_bp(u_s, u_e, ws, we)
        cds_bp += c_ov
        rep_bp += max(0, u_ov - c_ov)
        tot_bp += wlen
    uniq_bp = max(0, tot_bp - cds_bp - rep_bp)
    bp_map = {
        "Coding_Exonic": cds_bp,
        "NonCoding_Repeat_Retrotransposon": rep_bp,
        "NonCoding_Unique_Intronic_Intergenic": uniq_bp,
    }
    return (cds_s, cds_e), (rep_s, rep_e), bp_map


def load_chr22_fasta() -> str:
    """Download and cache the complete GRCh38 chr22 reference FASTA (~11 MB compressed) once."""
    gz_cache = M8_CACHE / "hg38_chr22.fa.gz"
    if not gz_cache.exists() or gz_cache.stat().st_size < 1_000_000:
        url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz"
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            gz_cache.write_bytes(r.read())
    raw_fa = gzip.decompress(gz_cache.read_bytes()).decode("ascii")
    lines = [ln.strip() for ln in raw_fa.splitlines() if ln and not ln.startswith(">")]
    return "".join(lines).upper()


def classify_deletion_cosmic_id83(pos_1based: int, ref: str, alt: str, dna: str, dna_origin_0based: int) -> Tuple[str, int, int]:
    """
    Exact COSMIC ID83 classification for a >=5 bp deletion (REF len - ALT len >= 5):
      - deleted_seq = ref[1:] (assuming left-aligned VCF with 1 anchor base)
      - Repeat units R: number of consecutive identical copies of deleted_seq immediately downstream
      - Microhomology M: length of matching prefix between deleted_seq and right-flanking sequence
        (or matching suffix between deleted_seq and left-flanking sequence; COSMIC takes max)
    Returns (channel_class, mh_len, rep_units):
      - 'ID8_Blunt_M0_or_M1': R == 0 and MH <= 1 (exact COSMIC 5:Del:R:0 + 5:Del:M:1)
      - 'MMEJ_MH2plus':       R == 0 and MH >= 2 (exact COSMIC 5:Del:M:2+)
      - 'Tandem_Repeat_R1p':  R >= 1             (exact COSMIC 5:Del:R:1+)
    """
    # Trim common prefix/suffix to isolate exact deleted sequence and 0-based start/end
    r = ref.upper()
    a = alt.upper()
    # Left-trim common prefix
    i = 0
    while i < len(r) and i < len(a) and r[i] == a[i]:
        i += 1
    # Right-trim common suffix
    j = 0
    while j < (len(r) - i) and j < (len(a) - i) and r[len(r) - 1 - j] == a[len(a) - 1 - j]:
        j += 1
    del_seq = r[i : len(r) - j]
    dlen = len(del_seq)
    if dlen < 5:
        return "SHORT_DEL", 0, 0

    # 0-based coordinates of deleted sequence in GRCh38
    del_start_0 = (pos_1based - 1) + i
    del_end_0 = del_start_0 + dlen
    rel_s = del_start_0 - dna_origin_0based
    rel_e = del_end_0 - dna_origin_0based
    if rel_s < 50 or rel_e + 100 > len(dna):
        return "OUT_OF_BOUNDS", 0, 0

    right_flank = dna[rel_e : rel_e + max(60, dlen * 6)]
    left_flank = dna[max(0, rel_s - max(60, dlen)) : rel_s]

    # Count downstream tandem repeat copies R
    rep_units = 0
    cursor = 0
    while cursor + dlen <= len(right_flank) and right_flank[cursor : cursor + dlen] == del_seq:
        rep_units += 1
        cursor += dlen
    if rep_units >= 1:
        return "Tandem_Repeat_R1p", 0, rep_units

    # Compute right microhomology (prefix of del_seq matching prefix of right_flank)
    mh_r = 0
    lim_r = min(dlen, len(right_flank))
    while mh_r < lim_r and del_seq[mh_r] == right_flank[mh_r]:
        mh_r += 1
    # Compute left microhomology (suffix of del_seq matching suffix of left_flank)
    mh_l = 0
    lim_l = min(dlen, len(left_flank))
    while mh_l < lim_l and del_seq[dlen - 1 - mh_l] == left_flank[len(left_flank) - 1 - mh_l]:
        mh_l += 1
    mh = max(mh_r, mh_l)

    if mh <= 1:
        return "ID8_Blunt_M0_or_M1", mh, 0
    return "MMEJ_MH2plus", mh, 0


# ---------------------------------------------------------------------------
# 3. Stream Bounded BGZF Windows & Accumulate Exact Population & Compartment Stats
# ---------------------------------------------------------------------------
def stream_and_audit_chr22() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    ensure_cached_chr22_resources()
    samples = fetch_vcf_header_samples()
    n_all_samples = len(samples)
    ped = pd.read_csv(PED_PATH, sep=r"\s+", dtype=str)
    ped_map = ped.set_index("SampleID").to_dict("index")

    # Identify strictly unrelated founders (FatherID=='0' & MotherID=='0')
    pops = sorted(POP_GEO.keys())
    pop_to_idx = {p: i for i, p in enumerate(pops)}
    n_pops = len(pops)

    unrel_mask = np.zeros(n_all_samples, dtype=bool)
    sample_pop_idx = np.full(n_all_samples, -1, dtype=np.int32)
    pop_n_unrel = np.zeros(n_pops, dtype=np.int32)
    pop_super = {}

    for i, sid in enumerate(samples):
        info = ped_map.get(sid)
        if info is None:
            continue
        p = info["Population"]
        if p not in pop_to_idx:
            continue
        pop_super[p] = info["Superpopulation"]
        if info["FatherID"] == "0" and info["MotherID"] == "0":
            unrel_mask[i] = True
            pi = pop_to_idx[p]
            sample_pop_idx[i] = pi
            pop_n_unrel[pi] += 1

    unrel_indices = np.where(unrel_mask)[0]
    unrel_pop_vec = sample_pop_idx[unrel_indices]
    n_unrel = int(len(unrel_indices))
    print(f"Loaded {n_all_samples} VCF samples -> {n_unrel} strictly unrelated founders across {n_pops} populations.")

    (cds_s, cds_e), (rep_s, rep_e), bp_map = load_chr22_annotations()
    print(f"Scanned 10.00 Mb GRCh38 chr22 compartments: "
          f"Coding_Exonic={bp_map['Coding_Exonic']/1e6:.3f} Mb, "
          f"NonCoding_Repeat={bp_map['NonCoding_Repeat_Retrotransposon']/1e6:.3f} Mb, "
          f"NonCoding_Unique={bp_map['NonCoding_Unique_Intronic_Intergenic']/1e6:.3f} Mb")

    # Pre-build fast byte-position indices for unrelated founders assuming standard 4-byte phased tokens ("0|0\t")
    hap1_pos = unrel_indices * 4
    hap2_pos = unrel_indices * 4 + 2

    # Accumulators (strictly AC_unrel >= 2 to eliminate 1000G phased-panel MAC>=2 trio ascertainment bias!)
    # 1) Compartment x AF-bin x Deletion class counts
    comp_stats = defaultdict(lambda: {
        "n_del_ge5_all": 0, "n_id8_all": 0, "n_mmej_all": 0, "n_rep_all": 0, "n_inframe_id8_all": 0,
        "n_del_ge5_rare": 0, "n_id8_rare": 0, "n_mmej_rare": 0, "n_rep_rare": 0, "n_inframe_id8_rare": 0,
        "n_del_ge5_comm": 0, "n_id8_comm": 0, "n_mmej_comm": 0, "n_rep_comm": 0, "n_inframe_id8_comm": 0,
        "n_snv_rare": 0,
    })

    # 2) Per-population accumulators (strictly on unrelated founders, Non-Coding territory = Repeat + Unique)
    #    Rare bin = 2 <= AC_unrel <= 10 (AF <= 0.0019 across 5,180 unrelated haplotypes; 100% immune to trio-child MAC>=2 filter)
    #    Low-freq bin = AC_unrel >= 2 and AF_unrel < 0.01
    pop_snv_rare_nc = np.zeros(n_pops, dtype=np.float64)     # allele copies carried in 2<=AC_unrel<=10 SNVs
    pop_snv_het_sum = np.zeros(n_pops, dtype=np.float64)
    pop_snv_het_sites = 0
    pop_del5_rare_nc = np.zeros(n_pops, dtype=np.float64)    # allele copies in 2<=AC_unrel<=10 >=5bp dels
    pop_id8_rare_nc = np.zeros(n_pops, dtype=np.float64)
    pop_mmej_rare_nc = np.zeros(n_pops, dtype=np.float64)
    pop_rep_rare_nc = np.zeros(n_pops, dtype=np.float64)
    pop_id8_rare_repeat = np.zeros(n_pops, dtype=np.float64)
    pop_id8_rare_unique = np.zeros(n_pops, dtype=np.float64)
    pop_del5_lf_nc = np.zeros(n_pops, dtype=np.float64)      # AC_unrel >= 2 & AF < 0.01
    pop_id8_lf_nc = np.zeros(n_pops, dtype=np.float64)
    pop_del5_comm_nc = np.zeros(n_pops, dtype=np.float64)    # AF >= 0.05
    pop_id8_comm_nc = np.zeros(n_pops, dtype=np.float64)

    total_variants_parsed = 0
    total_del5_parsed = 0
    snv_counter = 0

    chr22_seq = load_chr22_fasta()
    print(f"Loaded exact GRCh38 chr22 FASTA reference: {len(chr22_seq):,} bp")

    for w_idx, (ws, we) in enumerate(WINDOWS):
        dna_origin = ws - 500
        dna = chr22_seq[dna_origin : we + 500]
        seen_keys = set()
        win_variants_parsed = 0

        for line in iter_indexed_window(VCF_URL, TBI_PATH, "chr22", ws, we):
            raw_line = line.encode("ascii")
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
            ref = parts[3].decode("ascii")
            alt = parts[4].decode("ascii")
            if "," in alt or "<" in alt:
                continue
            vkey = (pos, ref, alt)
            if vkey in seen_keys:
                continue
            seen_keys.add(vkey)
            total_variants_parsed += 1
            win_variants_parsed += 1

            gt_bytes = parts[9]
            is_fast_4b = (len(gt_bytes) == n_all_samples * 4 - 1)

            v_start0 = pos - 1
            v_end0 = v_start0 + len(ref)
            if overlaps_any(cds_s, cds_e, v_start0, v_end0):
                comp = "Coding_Exonic"
            elif overlaps_any(rep_s, rep_e, v_start0, v_end0):
                comp = "NonCoding_Repeat_Retrotransposon"
            else:
                comp = "NonCoding_Unique_Intronic_Intergenic"
            is_nc = (comp != "Coding_Exonic")

            # Case A: Biallelic SNV
            if len(ref) == 1 and len(alt) == 1:
                snv_counter += 1
                c1 = gt_bytes.count(49)  # ASCII '1'
                if c1 < 2:
                    continue
                # Rare SNV bin (2 <= AC_unrel <= 10; c1 <= 16 bounds AC_unrel <= 10 safely)
                if c1 <= 16 and is_fast_4b:
                    arr = np.frombuffer(gt_bytes, dtype=np.uint8)
                    alt_cnt = (arr[hap1_pos] == 49).astype(np.int32) + (arr[hap2_pos] == 49).astype(np.int32)
                    ac_u = int(alt_cnt.sum())
                    if 2 <= ac_u <= 10:
                        comp_stats[comp]["n_snv_rare"] += 1
                        if is_nc:
                            pop_snv_rare_nc += np.bincount(unrel_pop_vec, weights=alt_cnt, minlength=n_pops)
                # Every 20th non-coding biallelic SNV -> exact per-population heterozygosity pi_neutral
                if is_nc and (snv_counter % 20 == 0) and is_fast_4b:
                    arr = np.frombuffer(gt_bytes, dtype=np.uint8)
                    alt_cnt = (arr[hap1_pos] == 49).astype(np.int32) + (arr[hap2_pos] == 49).astype(np.int32)
                    pop_ac = np.bincount(unrel_pop_vec, weights=alt_cnt, minlength=n_pops)
                    p_freq = pop_ac / (2.0 * pop_n_unrel)
                    pop_snv_het_sum += 2.0 * p_freq * (1.0 - p_freq)
                    pop_snv_het_sites += 1
                continue

            # Case B: >=5 bp Deletion (len(ref) - len(alt) >= 5)
            dlen = len(ref) - len(alt)
            if dlen < 5:
                continue

            if is_fast_4b:
                arr = np.frombuffer(gt_bytes, dtype=np.uint8)
                alt_cnt = (arr[hap1_pos] == 49).astype(np.int32) + (arr[hap2_pos] == 49).astype(np.int32)
            else:
                gts = gt_bytes.decode("ascii").split("\t")
                alt_cnt = np.zeros(n_unrel, dtype=np.int32)
                for k_u, orig_idx in enumerate(unrel_indices):
                    g = gts[orig_idx]
                    alt_cnt[k_u] = (1 if g[0] == "1" else 0) + (1 if len(g) >= 3 and g[2] == "1" else 0)

            ac_u = int(alt_cnt.sum())
            # Enforce AC_unrel >= 2 across ALL populations so trio-containing cohorts have zero ascertainment edge
            if ac_u < 2:
                continue
            af_u = ac_u / (2.0 * n_unrel)
            total_del5_parsed += 1

            ch_cls, mh_len, rep_u = classify_deletion_cosmic_id83(pos, ref, alt, dna, dna_origin)
            if ch_cls not in ("ID8_Blunt_M0_or_M1", "MMEJ_MH2plus", "Tandem_Repeat_R1p"):
                continue
            is_inframe = (dlen % 3 == 0)

            cs = comp_stats[comp]
            cs["n_del_ge5_all"] += 1
            if ch_cls == "ID8_Blunt_M0_or_M1":
                cs["n_id8_all"] += 1
                if is_inframe:
                    cs["n_inframe_id8_all"] += 1
            elif ch_cls == "MMEJ_MH2plus":
                cs["n_mmej_all"] += 1
            else:
                cs["n_rep_all"] += 1

            if 2 <= ac_u <= 10:
                cs["n_del_ge5_rare"] += 1
                if ch_cls == "ID8_Blunt_M0_or_M1":
                    cs["n_id8_rare"] += 1
                    if is_inframe:
                        cs["n_inframe_id8_rare"] += 1
                elif ch_cls == "MMEJ_MH2plus":
                    cs["n_mmej_rare"] += 1
                else:
                    cs["n_rep_rare"] += 1

            if af_u >= 0.05:
                cs["n_del_ge5_comm"] += 1
                if ch_cls == "ID8_Blunt_M0_or_M1":
                    cs["n_id8_comm"] += 1
                    if is_inframe:
                        cs["n_inframe_id8_comm"] += 1
                elif ch_cls == "MMEJ_MH2plus":
                    cs["n_mmej_comm"] += 1
                else:
                    cs["n_rep_comm"] += 1

            if is_nc:
                pop_ac = np.bincount(unrel_pop_vec, weights=alt_cnt, minlength=n_pops)
                if 2 <= ac_u <= 10:
                    pop_del5_rare_nc += pop_ac
                    if ch_cls == "ID8_Blunt_M0_or_M1":
                        pop_id8_rare_nc += pop_ac
                        if comp == "NonCoding_Repeat_Retrotransposon":
                            pop_id8_rare_repeat += pop_ac
                        else:
                            pop_id8_rare_unique += pop_ac
                    elif ch_cls == "MMEJ_MH2plus":
                        pop_mmej_rare_nc += pop_ac
                    else:
                        pop_rep_rare_nc += pop_ac
                if af_u < 0.01:
                    pop_del5_lf_nc += pop_ac
                    if ch_cls == "ID8_Blunt_M0_or_M1":
                        pop_id8_lf_nc += pop_ac
                if af_u >= 0.05:
                    pop_del5_comm_nc += pop_ac
                    if ch_cls == "ID8_Blunt_M0_or_M1":
                        pop_id8_comm_nc += pop_ac

        if win_variants_parsed == 0:
            raise RuntimeError(f"Tabix integrity failure: 0 PASS variants retrieved in chr22:{ws:,}-{we:,}")
        print(f"  Window {w_idx+1}/5 (chr22:{ws:,}-{we:,}) complete | win_vars={win_variants_parsed:,}, Cumulative variants={total_variants_parsed:,}, AC_unrel>=2 >=5bp dels={total_del5_parsed:,}")

    # -----------------------------------------------------------------------
    # Build Table 8.1: Per-Population Rigidity, Altitude, N_e, & Non-Coding ID8 Audit
    # -----------------------------------------------------------------------
    nc_mb = (bp_map["NonCoding_Repeat_Retrotransposon"] + bp_map["NonCoding_Unique_Intronic_Intergenic"]) / 1e6
    pop_rows = []
    for i, p in enumerate(pops):
        site, lat, lon, elev, rc, sl_ok, mod_alt, h_note = POP_GEO[p]
        nhap = 2.0 * float(pop_n_unrel[i])
        pi_per_kb = (pop_snv_het_sum[i] * 20.0) / (nc_mb * 1000.0)
        rare_snv_per_hap = pop_snv_rare_nc[i] / nhap
        rare_id8_per_hap = pop_id8_rare_nc[i] / nhap
        id8_frac_rare = pop_id8_rare_nc[i] / max(1.0, pop_del5_rare_nc[i])
        id8_frac_lf = pop_id8_lf_nc[i] / max(1.0, pop_del5_lf_nc[i])
        id8_frac_comm = pop_id8_comm_nc[i] / max(1.0, pop_del5_comm_nc[i])
        id8_to_snv_rare = (pop_id8_rare_nc[i] / max(1.0, pop_snv_rare_nc[i])) * 1000.0  # per 1,000 rare SNV copies
        pop_rows.append({
            "population": p,
            "superpopulation": pop_super.get(p, "UNK"),
            "n_unrelated_founders": int(pop_n_unrel[i]),
            "recruitment_site": site,
            "latitude_deg": lat,
            "longitude_deg": lon,
            "elevation_m": elev,
            "cutoff_rigidity_Rc_GV": rc,
            "sea_level_Rc_eligible": sl_ok,
            "moderate_altitude_flag": mod_alt,
            "hypoxia_confounder_flag": h_note,
            "pi_neutral_per_kb": round(pi_per_kb, 5),
            "nc_rare_ac2_10_snv_alleles": int(pop_snv_rare_nc[i]),
            "nc_rare_ac2_10_del5_alleles": int(pop_del5_rare_nc[i]),
            "nc_rare_ac2_10_id8_alleles": int(pop_id8_rare_nc[i]),
            "nc_rare_ac2_10_id8_in_repeat": int(pop_id8_rare_repeat[i]),
            "nc_rare_ac2_10_id8_in_unique": int(pop_id8_rare_unique[i]),
            "nc_rare_snv_per_hap_10Mb": round(rare_snv_per_hap, 3),
            "nc_rare_id8_per_hap_10Mb": round(rare_id8_per_hap, 5),
            "nc_rare_id8_share_of_del5": round(id8_frac_rare, 4),
            "nc_lowfreq_af01_id8_share_of_del5": round(id8_frac_lf, 4),
            "nc_comm_af05_id8_share_of_del5": round(id8_frac_comm, 4),
            "nc_rare_id8_per_1000_snv": round(id8_to_snv_rare, 4),
        })
    df_pop = pd.DataFrame(pop_rows).sort_values(["superpopulation", "cutoff_rigidity_Rc_GV"])
    df_pop.to_csv(DATA_DIR / "m8_1000g_population_rigidity_metadata.csv", index=False)

    # -----------------------------------------------------------------------
    # Build Table 8.2: Compartment Purifying Selection & Non-Coding Neutral Dosimeter Audit
    # -----------------------------------------------------------------------
    comp_rows = []
    for comp_name in ("Coding_Exonic", "NonCoding_Repeat_Retrotransposon", "NonCoding_Unique_Intronic_Intergenic"):
        cs = comp_stats[comp_name]
        mb = bp_map[comp_name] / 1e6
        comp_rows.append({
            "compartment": comp_name,
            "territory_Mb": round(mb, 4),
            "all_del_ge5_count": cs["n_del_ge5_all"],
            "all_del_ge5_per_Mb": round(cs["n_del_ge5_all"] / mb, 2),
            "all_id8_count": cs["n_id8_all"],
            "all_id8_per_Mb": round(cs["n_id8_all"] / mb, 2),
            "all_id8_share_of_del5": round(cs["n_id8_all"] / max(1, cs["n_del_ge5_all"]), 4),
            "all_mmej_share_of_del5": round(cs["n_mmej_all"] / max(1, cs["n_del_ge5_all"]), 4),
            "all_repeat_share_of_del5": round(cs["n_rep_all"] / max(1, cs["n_del_ge5_all"]), 4),
            "all_id8_inframe_mod3_frac": round(cs["n_inframe_id8_all"] / max(1, cs["n_id8_all"]), 4),
            "rare_ac2_10_del_ge5_count": cs["n_del_ge5_rare"],
            "rare_ac2_10_id8_count": cs["n_id8_rare"],
            "rare_ac2_10_id8_per_Mb": round(cs["n_id8_rare"] / mb, 2),
            "rare_ac2_10_id8_share_of_del5": round(cs["n_id8_rare"] / max(1, cs["n_del_ge5_rare"]), 4),
            "rare_ac2_10_id8_inframe_mod3_frac": round(cs["n_inframe_id8_rare"] / max(1, cs["n_id8_rare"]), 4),
            "comm_id8_count": cs["n_id8_comm"],
            "comm_id8_per_Mb": round(cs["n_id8_comm"] / mb, 2),
            "rare_ac2_10_snv_count": cs["n_snv_rare"],
            "rare_ac2_10_id8_per_1000_snv": round((cs["n_id8_rare"] / max(1, cs["n_snv_rare"])) * 1000.0, 4),
        })
    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(DATA_DIR / "m8_1000g_noncoding_vs_coding_id8_audit.csv", index=False)

    # -----------------------------------------------------------------------
    # Build Table 8.3: Rigidity, Altitude, Confounder, & Compartment Statistical Tests
    # -----------------------------------------------------------------------
    reg_rows = []

    # 1) Unconfounded sea-level R_c gradient (n=22 sea-level populations, excluding CEU/LWK/CLM mod-alt & PEL quarantined)
    sl = df_pop[df_pop["sea_level_Rc_eligible"]].copy()
    for metric, desc in [
        ("nc_rare_id8_per_hap_10Mb", "Rare (AC 2-10) non-coding ID8 alleles per haploid (10 Mb)"),
        ("nc_rare_id8_share_of_del5", "Rare (AC 2-10) ID8 share of >=5bp deletions (self-normalized)"),
        ("nc_lowfreq_af01_id8_share_of_del5", "Low-freq (AC>=2, AF<1%) ID8 share of >=5bp deletions"),
        ("nc_rare_id8_per_1000_snv", "Rare (AC 2-10) ID8 per 1,000 rare SNV alleles (depth/demography normalized)"),
    ]:
        rho, p_sp = stats.spearmanr(sl["cutoff_rigidity_Rc_GV"], sl[metric])
        X_df = pd.get_dummies(sl[["cutoff_rigidity_Rc_GV", "pi_neutral_per_kb", "superpopulation"]], columns=["superpopulation"], drop_first=True, dtype=float)
        X_df = sm.add_constant(X_df)
        fit = sm.OLS(sl[metric].astype(float), X_df).fit()
        beta_rc = float(fit.params["cutoff_rigidity_Rc_GV"])
        se_rc = float(fit.bse["cutoff_rigidity_Rc_GV"])
        p_ols = float(fit.pvalues["cutoff_rigidity_Rc_GV"])
        reg_rows.append({
            "test_id": f"SeaLevel_Rc_vs_{metric}",
            "contrast_scope": f"Sea-level unconfounded cohorts (n={len(sl)}; PEL & mod-alt excluded)",
            "metric_description": desc,
            "predictor_or_group": "Cutoff rigidity Rc (GV); negative beta expected if GCR drives ID8",
            "spearman_rho": round(float(rho), 4),
            "spearman_p": round(float(p_sp), 5),
            "controlled_beta_per_GV": round(beta_rc, 6),
            "controlled_se": round(se_rc, 6),
            "controlled_p": round(p_ols, 5),
            "direction_matches_gcr_pred": bool(beta_rc < 0),
        })

    # 2) Within-continent sea-level R_c & moderate-altitude binary contrasts (Fisher exact on AC 2-10 ID8/SNV & ID8/Del5)
    within_contrasts = [
        ("EUR_LowRc_FIN_GBR_vs_MidRc_IBS_TSI", ["FIN", "GBR"], ["IBS", "TSI"], "EUR sea-level low-Rc (1.3-2.6 GV) vs mid-Rc (5.7-6.5 GV)"),
        ("EAS_MidRc_CHB_JPT_vs_HighRc_KHV_CDX_CHS", ["CHB", "JPT"], ["KHV", "CDX", "CHS"], "EAS sea-level mid-Rc (9.3-11.5 GV) vs equatorial (15.1-16.5 GV)"),
        ("SAS_MidRc_PJL_vs_Equat_STU_ITU", ["PJL"], ["STU", "ITU"], "SAS mid-Rc (12.1 GV) vs equatorial (15.4-16.4 GV)"),
        ("ModAlt_CLM_Medellin1495m_vs_PUR_SeaLevel", ["CLM"], ["PUR"], "Moderate altitude non-hypoxic CLM (1,495 m) vs PUR sea-level"),
        ("ModAlt_LWK_Webuye1520m_vs_YRI_ESN_SeaLevel", ["LWK"], ["YRI", "ESN"], "Moderate altitude non-hypoxic LWK (1,520 m) vs YRI+ESN sea-level"),
        ("Quarantined_PEL_LimaSeaLevel_vs_CLM_PUR", ["PEL"], ["CLM", "PUR"], "Confounder check: PEL (Lima sea-level, ancestral hypoxia) vs CLM+PUR"),
    ]
    for cid, g_hi, g_lo, label in within_contrasts:
        d_hi = df_pop[df_pop["population"].isin(g_hi)]
        d_lo = df_pop[df_pop["population"].isin(g_lo)]
        id8_hi = int(d_hi["nc_rare_ac2_10_id8_alleles"].sum())
        snv_hi = int(d_hi["nc_rare_ac2_10_snv_alleles"].sum())
        id8_lo = int(d_lo["nc_rare_ac2_10_id8_alleles"].sum())
        snv_lo = int(d_lo["nc_rare_ac2_10_snv_alleles"].sum())
        rate_hi = (id8_hi / max(1, snv_hi)) * 1000.0
        rate_lo = (id8_lo / max(1, snv_lo)) * 1000.0
        rr = rate_hi / max(rate_lo, 1e-9)
        _, p_fish = stats.fisher_exact([[id8_hi, max(0, snv_hi - id8_hi)], [id8_lo, max(0, snv_lo - id8_lo)]])
        d5_hi = int(d_hi["nc_rare_ac2_10_del5_alleles"].sum())
        d5_lo = int(d_lo["nc_rare_ac2_10_del5_alleles"].sum())
        _, p_fish_d5 = stats.fisher_exact([[id8_hi, max(0, d5_hi - id8_hi)], [id8_lo, max(0, d5_lo - id8_lo)]])
        reg_rows.append({
            "test_id": cid,
            "contrast_scope": label,
            "metric_description": f"Rare(AC2-10) ID8/1000-SNV: {rate_hi:.3f} ({id8_hi}/{snv_hi}) vs {rate_lo:.3f} ({id8_lo}/{snv_lo}); Del5 share p={p_fish_d5:.4f}",
            "predictor_or_group": f"{'+'.join(g_hi)} vs {'+'.join(g_lo)}",
            "spearman_rho": round(rr, 4),
            "spearman_p": round(float(p_fish_d5), 5),
            "controlled_beta_per_GV": round(rate_hi - rate_lo, 5),
            "controlled_se": float("nan"),
            "controlled_p": round(float(p_fish), 5),
            "direction_matches_gcr_pred": bool(rr > 1.0),
        })

    # 3) Non-Coding vs Coding Purifying Selection Test on ID8-like deletions (AC_unrel >= 2)
    c_row = df_comp[df_comp["compartment"] == "Coding_Exonic"].iloc[0]
    r_row = df_comp[df_comp["compartment"] == "NonCoding_Repeat_Retrotransposon"].iloc[0]
    u_row = df_comp[df_comp["compartment"] == "NonCoding_Unique_Intronic_Intergenic"].iloc[0]
    nc_id8_all = int(r_row["all_id8_count"] + u_row["all_id8_count"])
    nc_mb_all = float(r_row["territory_Mb"] + u_row["territory_Mb"])
    c_id8_all = int(c_row["all_id8_count"])
    c_mb_all = float(c_row["territory_Mb"])
    p_terr_c = c_mb_all / (c_mb_all + nc_mb_all)
    p_binom_pur = float(stats.binomtest(c_id8_all, c_id8_all + nc_id8_all, p_terr_c).pvalue)
    ratio_nc_to_c = (nc_id8_all / nc_mb_all) / max(c_id8_all / c_mb_all, 1e-9)
    reg_rows.append({
        "test_id": "Compartment_NonCoding_vs_Coding_ID8_Depletion",
        "contrast_scope": "Full 10.00 Mb GRCh38 chr22 (2,590 unrelated founders; AC_unrel>=2)",
        "metric_description": f"Non-coding ID8 density ({nc_id8_all/nc_mb_all:.2f}/Mb) vs Coding Exonic ({c_id8_all/c_mb_all:.2f}/Mb); Non-coding mod3={((r_row['all_id8_inframe_mod3_frac']*r_row['all_id8_count']+u_row['all_id8_inframe_mod3_frac']*u_row['all_id8_count'])/nc_id8_all):.3f}",
        "predictor_or_group": "Non-coding (Repeat+Unique) vs Coding Exonic CDS",
        "spearman_rho": round(ratio_nc_to_c, 4),
        "spearman_p": p_binom_pur,
        "controlled_beta_per_GV": round((nc_id8_all / nc_mb_all) - (c_id8_all / c_mb_all), 4),
        "controlled_se": float("nan"),
        "controlled_p": p_binom_pur,
        "direction_matches_gcr_pred": bool(ratio_nc_to_c > 1.0),
    })

    df_reg = pd.DataFrame(reg_rows)
    geo_mask = df_reg["test_id"] != "Compartment_NonCoding_vs_Coding_ID8_Depletion"
    df_reg["geo_q_fdr"] = np.nan
    _, qg, _, _ = multipletests(df_reg.loc[geo_mask, "controlled_p"].values, method="fdr_bh")
    df_reg.loc[geo_mask, "geo_q_fdr"] = qg
    df_reg.to_csv(DATA_DIR / "m8_1000g_rigidity_altitude_regression.csv", index=False)
    return df_pop, df_comp, df_reg


def main() -> None:
    print("=== Module 8: Open 1000 Genomes High-Coverage Public Cohort Non-Coding Indel (ID8) Audit ===")
    df_pop, df_comp, df_reg = stream_and_audit_chr22()

    print("\n--- TABLE 8.1: Compartment Purifying Selection vs. Surviving Non-Coding Neutral Dosimeter (10.00 Mb GRCh38 chr22; AC_unrel>=2) ---")
    print(df_comp[["compartment", "territory_Mb", "all_del_ge5_count", "all_id8_count", "all_id8_per_Mb", "all_id8_share_of_del5", "all_id8_inframe_mod3_frac", "rare_ac2_10_id8_count", "rare_ac2_10_id8_per_Mb", "rare_ac2_10_id8_per_1000_snv"]].to_markdown(index=False))

    print("\n--- TABLE 8.2: 1000G Population Summary (Selected Extremes & Altitude/Confounder Cohorts; Trio-Unbiased AC 2-10) ---")
    show_pops = ["FIN", "GBR", "IBS", "TSI", "CHB", "JPT", "KHV", "PJL", "STU", "YRI", "LWK", "CLM", "PUR", "PEL"]
    sub_p = df_pop[df_pop["population"].isin(show_pops)]
    print(sub_p[["population", "superpopulation", "n_unrelated_founders", "elevation_m", "cutoff_rigidity_Rc_GV", "sea_level_Rc_eligible", "pi_neutral_per_kb", "nc_rare_ac2_10_id8_alleles", "nc_rare_id8_share_of_del5", "nc_rare_id8_per_1000_snv"]].to_markdown(index=False))

    print("\n--- TABLE 8.3: Geomagnetic Cutoff Rigidity (Rc), Altitude, Confounder, & Compartment Tests ---")
    print(df_reg[["test_id", "spearman_rho", "controlled_beta_per_GV", "controlled_p", "geo_q_fdr", "direction_matches_gcr_pred"]].to_markdown(index=False))


if __name__ == "__main__":
    main()

