#!/usr/bin/env python3
"""
Phase 0: Open Public Data Audit & Deterministic Retrieval
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna (read-only baseline: spaceflight_quantum_somatic_paper)

Downloads verified open-access datasets into scratch/terrestrial_cosmic_raw/
and emits terrestrial_cosmic_quantum_dna/data/public_dataset_audit.csv.
"""

import csv
import io
import json
import os
import re
import socket
import subprocess
import sys
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

socket.setdefaulttimeout(30)

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
RAW_DIR = (WORKSPACE / "scratch" / "terrestrial_cosmic_raw") if (WORKSPACE / "scratch" / "terrestrial_cosmic_raw").exists() else (PROJ_ROOT / "raw_cache")
OUT_DATA = PROJ_ROOT / "data"
BASELINE_DATA = (WORKSPACE / "spaceflight_quantum_somatic_paper" / "data") if (WORKSPACE / "spaceflight_quantum_somatic_paper" / "data").exists() else (PROJ_ROOT / "baseline_data")

RAW_DIR.mkdir(parents=True, exist_ok=True)
OUT_DATA.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (Scientific Research; Nahuel Aquiles Garcia)"}


def download_file(url: str, dest: Path, timeout: int = 30) -> tuple[bool, int, str]:
    """Download URL to dest if not already non-empty; return (ok, n_bytes, msg)."""
    if dest.exists() and dest.stat().st_size > 0:
        return True, dest.stat().st_size, "cached"
    dest.parent.mkdir(parents=True, exist_ok=True)
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = r.read()
        dest.write_bytes(data)
        return True, len(data), f"HTTP {r.status}"
    except Exception as e:
        return False, 0, f"ERROR: {e}"


def main() -> None:
    audit_rows = []

    # ------------------------------------------------------------------
    # 1. Zenodo 20558289: Open normal-tissue human WGS somatic aging mutations
    #    (Dataset1: Moore normal body map; Dataset2: Zhang B-cells lifespan;
    #     Dataset3: Miller aging/AD neurons)
    # ------------------------------------------------------------------
    z_dir = RAW_DIR / "zenodo_20558289"
    z_dir.mkdir(parents=True, exist_ok=True)
    z_files = [
        "README",
        "meta.txt",
        "meta.xlsx",
        "vcf_list_dataset1.txt",
        "vcf_list_dataset2.txt",
        "vcf_list_dataset3.txt",
        "Dataset1.zip",
        "Dataset2.zip",
        "Dataset3.zip",
        "estimateClustersize.Rmd",
    ]
    z_ok_all = True
    z_total_bytes = 0
    for fn in z_files:
        url = f"https://zenodo.org/api/records/20558289/files/{fn}/content"
        ok, nb, msg = download_file(url, z_dir / fn, timeout=60)
        z_total_bytes += nb
        if not ok:
            z_ok_all = False
        print(f"[Zenodo 20558289] {fn}: ok={ok} bytes={nb} ({msg})")
        if ok and fn.endswith(".zip"):
            ex_dir = z_dir / fn.replace(".zip", "")
            if not ex_dir.exists() or not any(ex_dir.iterdir()):
                ex_dir.mkdir(parents=True, exist_ok=True)
                with zipfile.ZipFile(z_dir / fn, "r") as zf:
                    zf.extractall(ex_dir)

    # Count extracted VCF/mutation files per dataset
    ds_counts = {}
    for ds in ["Dataset1", "Dataset2", "Dataset3"]:
        p = z_dir / ds
        files = [f for f in p.rglob("*") if f.is_file()] if p.exists() else []
        ds_counts[ds] = len(files)
        print(f"  {ds} extracted files: {len(files)}, sample: {[f.name for f in files[:3]]}")

    audit_rows.append({
        "dataset_id": "Zenodo_20558289_SomaticAging",
        "category": "Somatic_NonCoding_Aging_WGS",
        "access_status": "OPEN_VERIFIED" if z_ok_all else "PARTIAL",
        "source_url_or_doi": "https://zenodo.org/records/20558289",
        "records_or_files": f"Dataset1={ds_counts['Dataset1']}, Dataset2={ds_counts['Dataset2']}, Dataset3={ds_counts['Dataset3']}",
        "bytes": z_total_bytes,
        "notes": "Open human normal-tissue WGS somatic mutation cohorts (Moore body map, Zhang lifespan B-cells, Miller aging neurons) + meta.txt",
    })

    # ------------------------------------------------------------------
    # 2. PANGAEA 10.1594/PANGAEA.740067: 300-kyr authigenic 10Be/9Be + paleointensity
    # ------------------------------------------------------------------
    p_dir = RAW_DIR / "pangaea_740067"
    p_zip = p_dir / "PANGAEA_740067.zip"
    ok, nb, msg = download_file("https://doi.pangaea.de/10.1594/PANGAEA.740067?format=zip", p_zip, timeout=60)
    print(f"[PANGAEA 740067] zip ok={ok} bytes={nb} ({msg})")
    p_members = []
    if ok:
        with zipfile.ZipFile(p_zip, "r") as zf:
            zf.extractall(p_dir)
            p_members = zf.namelist()
        print(f"  PANGAEA extracted: {p_members}")
    audit_rows.append({
        "dataset_id": "PANGAEA_740067_Be10_Paleointensity",
        "category": "DeepTime_Paleomagnetic_Cosmogenic",
        "access_status": "OPEN_VERIFIED" if ok else "UNAVAILABLE",
        "source_url_or_doi": "https://doi.org/10.1594/PANGAEA.740067",
        "records_or_files": f"{len(p_members)} files ({', '.join(p_members)})",
        "bytes": nb,
        "notes": "Carcaillet et al. 300-kyr Portuguese-margin MD95-2040/MD95-2042 authigenic 10Be/9Be & relative paleointensity spanning 8 geomagnetic excursions",
    })

    # ------------------------------------------------------------------
    # 3. PBDB v1.2 Phanerozoic marine origination/extinction/diversity
    # ------------------------------------------------------------------
    pb_dir = RAW_DIR / "pbdb"
    pb_dir.mkdir(parents=True, exist_ok=True)
    pb_urls = {
        "intervals.json": "https://paleobiodb.org/data1.2/intervals/list.json?scale_id=1&vocab=pbdb",
        "animalia_stage_diversity.csv": "https://paleobiodb.org/data1.2/occs/diversity.csv?base_name=Animalia&reso=stage&count=genera&interval=Cambrian,Holocene",
        "animalia_quickdiv.csv": "https://paleobiodb.org/data1.2/occs/quickdiv.csv?base_name=Animalia&reso=stage&interval=Cambrian,Holocene",
    }
    pb_ok = True
    pb_bytes = 0
    pb_stages = 0
    for fn, url in pb_urls.items():
        ok, nb, msg = download_file(url, pb_dir / fn, timeout=60)
        pb_bytes += nb
        if not ok:
            pb_ok = False
        print(f"[PBDB] {fn}: ok={ok} bytes={nb} ({msg})")
    div_path = pb_dir / "animalia_stage_diversity.csv"
    if div_path.exists():
        lines = div_path.read_text(encoding="utf-8", errors="replace").splitlines()
        pb_stages = max(0, len(lines) - 1)
        print(f"  PBDB diversity header: {lines[0] if lines else 'EMPTY'} (rows={pb_stages})")
        if len(lines) > 1:
            print(f"  PBDB row 1: {lines[1]}")
    audit_rows.append({
        "dataset_id": "PBDB_v1.2_Phanerozoic_Animalia",
        "category": "DeepTime_Evolutionary_Origination_Extinction",
        "access_status": "OPEN_VERIFIED" if pb_ok else "PARTIAL",
        "source_url_or_doi": "https://paleobiodb.org/data1.2/occs/diversity.csv?base_name=Animalia&reso=stage&count=genera&interval=Cambrian,Holocene",
        "records_or_files": f"{pb_stages} geological stages",
        "bytes": pb_bytes,
        "notes": "Paleobiology Database stage-resolved Phanerozoic marine Animalia genus diversity, origination, and extinction counts",
    })

    # ------------------------------------------------------------------
    # 4. COSMIC v3.4 SBS96 (GRCh38) & ID83 Reference Mutational Signatures
    # ------------------------------------------------------------------
    c_dir = RAW_DIR / "cosmic_v3.4"
    c_dir.mkdir(parents=True, exist_ok=True)
    ok_sbs, nb_sbs, msg_sbs = download_file(
        "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.4_SBS_GRCh38.txt",
        c_dir / "COSMIC_v3.4_SBS_GRCh38.txt",
    )
    ok_id, nb_id, msg_id = download_file(
        "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.4_ID_GRCh37.txt",
        c_dir / "COSMIC_v3.4_ID_GRCh37.txt",
    )
    print(f"[COSMIC v3.4] SBS96 ok={ok_sbs} ({nb_sbs} B), ID83 ok={ok_id} ({nb_id} B)")
    audit_rows.append({
        "dataset_id": "COSMIC_v3.4_SBS96_ID83",
        "category": "Mutational_Signature_Reference",
        "access_status": "OPEN_VERIFIED" if (ok_sbs and ok_id) else "PARTIAL",
        "source_url_or_doi": "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.4_SBS_GRCh38.txt",
        "records_or_files": "96 SBS channels x 86 signatures; 83 ID channels x 23 signatures",
        "bytes": nb_sbs + nb_id,
        "notes": "Open Sanger COSMIC v3.4 reference SBS96 (GRCh38) and ID83 mutational signature matrices",
    })

    # ------------------------------------------------------------------
    # 5. Garcia (2026) PLOS ONE full XML (for exact parameter verification)
    # ------------------------------------------------------------------
    g_xml = RAW_DIR / "garcia_2026_plosone_0344520.xml"
    ok_g, nb_g, msg_g = download_file(
        "https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0344520&type=manuscript",
        g_xml,
        timeout=60,
    )
    print(f"[Garcia 2026 PLOS ONE XML] ok={ok_g} bytes={nb_g} ({msg_g})")
    if ok_g:
        txt = g_xml.read_text(encoding="utf-8", errors="replace")
        # Extract section titles and key fractal/equation mentions
        sec_titles = re.findall(r"<title>(.*?)</title>", txt)
        clean_titles = [re.sub(r"<[^>]+>", "", t).strip() for t in sec_titles if len(t) < 120]
        print(f"  Garcia 2026 sections ({len(clean_titles)}): {clean_titles[:15]}")
    audit_rows.append({
        "dataset_id": "Garcia_2026_PLOS_ONE_XML",
        "category": "Prior_Publication_Reference",
        "access_status": "OPEN_VERIFIED" if ok_g else "UNAVAILABLE",
        "source_url_or_doi": "https://doi.org/10.1371/journal.pone.0344520",
        "records_or_files": "1 full-text JATS XML",
        "bytes": nb_g,
        "notes": "Garcia NA (2026) DNA as a quantum system in evolution, PLOS ONE 21(3):e0344520 (PMID 41860830) — inspected to upgrade preliminary concepts",
    })

    # ------------------------------------------------------------------
    # 6. Oulu Cosmic Ray Station readme / public data probe
    # ------------------------------------------------------------------
    oulu_dir = RAW_DIR / "oulu_cr"
    ok_or, nb_or, msg_or = download_file("https://cosmicrays.oulu.fi/readme.html", oulu_dir / "readme.html")
    print(f"[Oulu readme] ok={ok_or} bytes={nb_or} ({msg_or})")
    oulu_data_ok = False
    oulu_data_bytes = 0
    oulu_data_url = "https://cosmicrays.oulu.fi/readme.html"
    if ok_or:
        rhtml = (oulu_dir / "readme.html").read_text(encoding="utf-8", errors="replace")
        # Look for text/data URLs in readme
        urls = re.findall(r"https?://[^\s\"'<>]+", rhtml)
        hrefs = re.findall(r'href=["\']([^"\']+)["\']', rhtml)
        print(f"  Oulu readme links: {hrefs[:10]} | urls: {urls[:5]}")
        # Try standard Oulu monthly cosmic ray text file if reachable
        for cand in [
            "https://cosmicrays.oulu.fi/webform/query.cgi?startday=01&startmonth=01&startyear=2021&starttime=00:00&endday=31&endmonth=12&endyear=2024&endtime=23:59&resolution=Automatic+choice&picture=off",
            "https://cosmicrays.oulu.fi/webform/monitor.cgi?station=OULU&start=2021-01-01&end=2024-12-31",
            "https://cosmicrays.oulu.fi/data/oulu_month.txt",
        ]:
            ok_c, nb_c, msg_c = download_file(cand, oulu_dir / "oulu_probe.txt")
            if ok_c and nb_c > 200:
                oulu_data_ok = True
                oulu_data_bytes = nb_c
                oulu_data_url = cand
                print(f"  Oulu data hit: {cand} ({nb_c} B)")
                break
            elif (oulu_dir / "oulu_probe.txt").exists():
                (oulu_dir / "oulu_probe.txt").unlink()
    audit_rows.append({
        "dataset_id": "Oulu_Neutron_Monitor",
        "category": "Cosmic_Ray_Ground_Flux",
        "access_status": "OPEN_VERIFIED" if oulu_data_ok else "UNAVAILABLE_FALLBACK_OMNI2",
        "source_url_or_doi": oulu_data_url,
        "records_or_files": f"{oulu_data_bytes} bytes" if oulu_data_ok else "0 (NASA OMNI2 baseline used)",
        "bytes": oulu_data_bytes,
        "notes": "Oulu NM direct query endpoint status; frozen NASA OMNI2 2021-2024 daily + Stormer Rc baseline verified in spaceflight_quantum_somatic_paper/data/",
    })

    # ------------------------------------------------------------------
    # 7. UCSC hg38 HARs (hars312, har2649), HAQERs (haqers), and
    #    phastConsElements100way conserved controls (wrapper or direct REST fallback)
    # ------------------------------------------------------------------
    def _fetch_ucsc_tracks_rest(coords: list[str], tracks: list[str], out_path: Path) -> None:
        import time
        payload = {}
        for c in coords:
            chrom, span = c.split(":")
            s_str, e_str = span.split("-")
            start0 = max(0, int(s_str) - 1)
            end0 = int(e_str)
            tr_map = {}
            for tr in tracks:
                url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track={tr};chrom={chrom};start={start0};end={end0}"
                req = urllib.request.Request(url, headers=HEADERS)
                with urllib.request.urlopen(req, timeout=60) as r:
                    obj = json.loads(r.read().decode("utf-8"))
                tr_map[tr] = obj.get(tr, [])
                time.sleep(0.2)
            payload[c] = {"tracks": tr_map}
        out_path.write_text(json.dumps(payload), encoding="utf-8")

    ucsc_script = os.environ.get("UCSC_TFBS_SCRIPT", "").strip()
    use_wrapper = bool(ucsc_script) and Path(ucsc_script).exists()
    ucsc_out_har = RAW_DIR / "ucsc_hars_haqers_chr1_2_3_7.json"
    if not ucsc_out_har.exists() or ucsc_out_har.stat().st_size == 0:
        har_coords = ["chr1:1-248956422", "chr2:1-242193529", "chr3:1-198295559", "chr7:1-159345973"]
        har_tracks = ["hars312", "har2649", "haqers"]
        if use_wrapper:
            cmd = ["uv", "run", ucsc_script, "--coordinates", *har_coords, "--tracks", *har_tracks, "--output", str(ucsc_out_har)]
            print("[UCSC] Fetching hars312, har2649, haqers via wrapper...")
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
            print(f"  UCSC HARs rc={res.returncode}")
        else:
            print("[UCSC] Fetching hars312, har2649, haqers directly from UCSC REST API...")
            _fetch_ucsc_tracks_rest(har_coords, har_tracks, ucsc_out_har)

    ucsc_out_ctrl = RAW_DIR / "ucsc_phastcons_ctrl_windows.json"
    if not ucsc_out_ctrl.exists() or ucsc_out_ctrl.stat().st_size == 0:
        ctrl_coords = ["chr1:50000000-52000000", "chr2:50000000-52000000", "chr3:50000000-52000000", "chr7:50000000-52000000"]
        ctrl_tracks = ["phastConsElements100way"]
        if use_wrapper:
            cmd2 = ["uv", "run", ucsc_script, "--coordinates", *ctrl_coords, "--tracks", *ctrl_tracks, "--output", str(ucsc_out_ctrl)]
            print("[UCSC] Fetching phastConsElements100way via wrapper...")
            res2 = subprocess.run(cmd2, capture_output=True, text=True, timeout=300)
            print(f"  UCSC phastCons rc={res2.returncode}")
        else:
            print("[UCSC] Fetching phastConsElements100way directly from UCSC REST API...")
            _fetch_ucsc_tracks_rest(ctrl_coords, ctrl_tracks, ucsc_out_ctrl)

    n_zoo, n_har2649, n_haqer, n_phast = 0, 0, 0, 0
    if ucsc_out_har.exists() and ucsc_out_har.stat().st_size > 0:
        hd = json.loads(ucsc_out_har.read_text())
        for coord, obj in hd.items():
            tr = obj.get("tracks", {})
            n_zoo += len(tr.get("hars312", [])) if isinstance(tr.get("hars312"), list) else 0
            n_har2649 += len(tr.get("har2649", [])) if isinstance(tr.get("har2649"), list) else 0
            n_haqer += len(tr.get("haqers", [])) if isinstance(tr.get("haqers"), list) else 0
    if ucsc_out_ctrl.exists() and ucsc_out_ctrl.stat().st_size > 0:
        cd = json.loads(ucsc_out_ctrl.read_text())
        for coord, obj in cd.items():
            tr = obj.get("tracks", {})
            n_phast += len(tr.get("phastConsElements100way", [])) if isinstance(tr.get("phastConsElements100way"), list) else 0
    print(f"[UCSC counts] hars312={n_zoo}, har2649={n_har2649}, haqers={n_haqer}, phastConsElements100way={n_phast}")

    audit_rows.append({
        "dataset_id": "UCSC_hg38_HARs_HAQERs_phastCons",
        "category": "Evolutionary_NonCoding_Acceleration",
        "access_status": "OPEN_VERIFIED" if (n_zoo > 0 and n_har2649 > 0 and n_phast > 0) else "PARTIAL",
        "source_url_or_doi": "https://api.genome.ucsc.edu/getData/track (hg38: hars312, har2649, haqers, phastConsElements100way)",
        "records_or_files": f"hars312={n_zoo}, har2649={n_har2649}, haqers={n_haqer}, phastConsElements100way={n_phast}",
        "bytes": (ucsc_out_har.stat().st_size if ucsc_out_har.exists() else 0) + (ucsc_out_ctrl.stat().st_size if ucsc_out_ctrl.exists() else 0),
        "notes": "Real hg38 coordinates across chr1, chr2, chr3, chr7 retrieved via polite UCSC wrapper",
    })

    # ------------------------------------------------------------------
    # 8. Read-only baseline spaceflight & cosmic-wind datasets
    # ------------------------------------------------------------------
    baseline_files = [
        "m2_omni2_daily_2021_2024.csv",
        "m2_omni2_bartels_spectrum.csv",
        "m2_stormer_rc_spectrum.csv",
        "m3_osd530_jaxa_cfrna_ddr.csv",
        "m3_osd570_snrnaseq_targets.csv",
        "m3_osd570_reversal_audit.csv",
        "m3_gse276490_axiom1_ddr_tpm.csv",
        "m3_rodent_deseq2_targets.csv",
        "m3_osd140_mars520_drift.csv",
        "m4_unified_phase_diagram.csv",
    ]
    present_base = [f for f in baseline_files if (BASELINE_DATA / f).exists()]
    base_bytes = sum((BASELINE_DATA / f).stat().st_size for f in present_base)
    audit_rows.append({
        "dataset_id": "Spaceflight_Baseline_ReadOnly",
        "category": "NASA_Spaceflight_And_OMNI2_Baseline",
        "access_status": "OPEN_VERIFIED_READONLY",
        "source_url_or_doi": "spaceflight_quantum_somatic_paper/data/ (commit 2fa335c246a7a6aad07ec4dbebd36a3f9726a4ae)",
        "records_or_files": f"{len(present_base)}/{len(baseline_files)} verified CSV tables",
        "bytes": base_bytes,
        "notes": "Frozen read-only baseline tables (OMNI2, JAXA OSD-530, Inspiration4 OSD-570, Axiom-1 GSE276490, Rodent RR-1/RR-3, Mars-520 OSD-140)",
    })

    # ------------------------------------------------------------------
    # 9. Explicitly quarantined controlled-access cohorts
    # ------------------------------------------------------------------
    for ega_id, desc in [
        ("EGAD00001004158", "Sanger normal human colon/crypt WGS somatic mutations (controlled-access EGA)"),
        ("EGAD00001004192", "Sanger normal human esophagus WGS somatic mutations (controlled-access EGA)"),
        ("EGAD00001004547", "Sanger normal human bronchial/lung WGS somatic mutations (controlled-access EGA)"),
        ("EGAD00001010123", "NanoSeq normal human tissue somatic mutation cohort (controlled-access EGA)"),
        ("EGAD00001016070", "NanoSeq 53 normal human cell types somatic atlas (controlled-access EGA)"),
    ]:
        audit_rows.append({
            "dataset_id": ega_id,
            "category": "Somatic_NonCoding_Aging_WGS",
            "access_status": "QUARANTINED_CONTROLLED_ACCESS",
            "source_url_or_doi": f"https://ega-archive.org/datasets/{ega_id}",
            "records_or_files": "0 (quarantined)",
            "bytes": 0,
            "notes": f"{desc}; excluded per open-data rule; open Zenodo 20558289 used instead",
        })

    out_csv = OUT_DATA / "public_dataset_audit.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "dataset_id",
                "category",
                "access_status",
                "source_url_or_doi",
                "records_or_files",
                "bytes",
                "notes",
            ],
        )
        writer.writeheader()
        writer.writerows(audit_rows)

    print(f"\nSaved audit table: {out_csv} ({len(audit_rows)} rows)")


if __name__ == "__main__":
    main()
