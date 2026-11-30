# How Cosmic Rays and Earth's Magnetic Field Couple to Human DNA: 3D Chromatin Clustering, Non-Coding Deletions, and Thresholds

**Author:** Nahuel Aquiles Garcia (`gecorpinfo@gmail.com`)  
**Format:** PNAS Research Report (`pnas_manuscript.tex`, 15 pp.) + PNAS Supporting Information Appendix (`pnas_si_appendix.tex`, 11 pp.)  
**Audit Status:** 81/81 automated deterministic checks PASS (`data/audit_summary.json`), verified bit-for-bit invariant across independent `PYTHONHASHSEED` values.

---

## Plain-Language Summary

Do cosmic rays and Earth's magnetic field actually interact with human DNA on Earth—and when do they leave measurable biological or evolutionary marks? This reproducible open-data study answers that question with a quantitative **yes**, mapping **two physically viable doorways** and the internal radioactivity floor that separates hidden sea-level background hits from measurable genomic and evolutionary effects:

1. **Ionizing Cosmic-Ray Tracks & 3D Fractal-Globule Chromatin Clustering:** Ionizing particles reaching Earth's surface deliver $3{,}741.6\,k_B T$ per track spur, easily bypassing body-temperature thermal noise ($310\,\mathrm{K}$, $k_B T = 26.73\,\mathrm{meV}$). Inside human nuclei, 3D Hi-C fractal-globule folding ($D_f = 3.054 \pm 0.006$, $R_g = 1.519\,\mu\mathrm{m}$) concentrates hits into clustered multi-break events rather than inflating total traversals: conditional per hitting track, fractal globules amplify multi-locus hits $2.30\times$ ($13.22$ vs. $5.74$) and distal ($\ge 100\,\mathrm{kb}$) co-damaged pairs $2.66\times$ ($16.29$ vs. $6.13$, $p = 1.83 \times 10^{-4}$) over open random walks while cutting inter-domain tangling to $0.27\times$ below equilibrium globules; unconditionally across all incident tracks (accounting for compact cross-section: $16.95\%$ vs. $40.85\%$ hit fraction), per-track averages remain $0.97\times$ loci ($p = 0.273$) and $1.13\times$ distal pairs ($p = 0.162$).
2. **A Tightly Bounded Geomagnetic Spin Window Next to DNA:** Direct Sgr A* radio ($14.14\,\mathrm{dex}$), CMB ($5.97\,\mathrm{dex}$), solar X-flare ($6.31\,\mathrm{dex}$), and gravitational ($37.18\,\mathrm{dex}$) DNA antenna claims fail thermally. On bare DNA ($3.94\,\text{\AA}$), electron--electron dipolar splitting exceeds Earth's $50\,\mu\mathrm{T}$ Zeeman frequency by $1{,}214.4\times$. Uncompensated dipole-below-Zeeman spin coupling ($|2D| \le \nu_Z$) with $\ge 1\%$ $\cdot\mathrm{OH}$ survival occurs only at $4.20$--$4.39\,\mathrm{nm}$, while a broader $1.0$--$4.39\,\mathrm{nm}$ chromatin-tethered flavoprotein window (*CRY1*/*CRY2*, *LSD1*/*KDM1A*) remains viable only when dipolar locking is compensated by exchange cancellation, three-radical scavenging, or quantum Zeno dynamics.
3. **Human Non-Coding DNA Preserves a $17.51\times$ Neutral Archive of ID8-Associated Deletions:** In healthy human colon stem cells (Kuijk et al., *Nat. Commun.* 2022; $n = 75$ clones, 27 donors, ages 9--77 yr), direct-field pelvic radiotherapy enriches non-coding ID8-associated deletions $2.71\times$ at the donor level (exact two-sided Mann--Whitney $p = 0.143$, $n = 3$ vs. $5$ donors with $2/3$ RT donors elevated; $3.90\times$ vs. 5-FU/platinum chemotherapy, donor $p = 0.114$) and $2.64\times$--$4.00\times$ at the clone level ($p = 2.55 \times 10^{-3}$ and $2.55 \times 10^{-4}$; $2.52\times$ and $3.99\times$ excluding complex `delins`), whereas unexposed chronological aging is weak and statistically unconstrained ($+0.230\,\mathrm{yr}^{-1}$, $95\%$ CI $[-0.127, +0.587]$, $R^2 = 0.155$, $p = 0.183$ vs. $+36.53\,\mathrm{SNVs\,yr}^{-1}$, $R^2 = 0.793$, $p = 4.5 \times 10^{-5}$). Somatic generation is uniform across compartments ($1.12\times$--$1.37\times$), but across $60.00\,\mathrm{Mb}$ of high-coverage 1000 Genomes variation ($2{,}590$ unrelated founders; verified with exact HTSlib-compliant Tabix R-tree indexing), purifying selection preserves a **$17.51\times$ non-coding survival archive** ($6{,}060$ non-coding at $102.46/\mathrm{Mb}$ vs. $5$ coding at $5.85/\mathrm{Mb}$, $p = 7.70 \times 10^{-31}$; $25.89\times$ on chr22; neutral mod-3 $= 32.92\%$; $26.70\times$ unrestricted chr22 audit).
4. **Why Sea-Level Audits Yield Clean Nulls—and Where Thresholds Are Crossed:** Under model track-structure microdosimetry, internal cellular $^{40}\mathrm{K}$ beta decay ($0.18\,\mathrm{mGy/yr}$, $1.44 \times 10^{-3}$ clustered DSBs $\mathrm{cell}^{-1}\,\mathrm{yr}^{-1}$) exceeds sea-level cosmic muons ($0.0156\times$) and fast neutrons ($0.0430\times$), matching four clean terrestrial nulls: somatic non-coding SNV aging lift ($0/10$ subsets), $60.00\,\mathrm{Mb}$ sea-level geomagnetic rigidity regressions ($0/6$ GCR-aligned; HC3-verified), sequence-proxy gBGC-controlled HAR/HAQER contrasts ($0/5$), and 1.5-Myr North Atlantic pelagic drift cores across Laschamp and Brunhes--Matuyama ($0/12$ non-orbital MTM bands; $0/8$ excursion windows). Crossing the floor—at high altitude ($4{,}500\,\mathrm{m}$, $0.645\times$ $^{40}\mathrm{K}$), in orbital multi-omics ($>340\times$ $^{40}\mathrm{K}$, documenting spaceflight-associated non-coding/repeat chromatin opening and cross-species *CRY1*/*Cry1* + c-NHEJ remodeling while acknowledging co-varying microgravity and circadian confounders), and across multi-million-year Galactic cycles (Archean $3.8\,\mathrm{Ga}$, $32\,\mathrm{Myr}$ Galactic-plane crossings, $145\,\mathrm{Myr}$ spiral-arm transits)—clears physical or population-genetic thresholds.

---

## Repository Structure

| Path | Description |
|---|---|
| `pnas_manuscript.tex` | Main PNAS-formatted Research Report LaTeX source (compiles to 15 pages, 6 figures, 3 full-width `tabularx` tables, 46 verified references, 0 overfull hboxes $>5\,\mathrm{pt}$) |
| `pnas_si_appendix.tex` | Supporting Information Appendix LaTeX source (compiles to 11 pages: SI Texts S1--S2, SI Tables S1--S7, SI Figures S1--S3, 0 overfull hboxes $>5\,\mathrm{pt}$) |
| `references.bib` | Complete BibTeX bibliography (46 verified published journal, dataset, and PANGAEA entries—zero preprint DOIs) |
| `scripts/00`--`12` | Full deterministic Python 3.12 analysis, figure-generation, and 81-check automated audit pipeline |
| `data/` | All 32 audited CSV/JSON output tables (including `m6_fractal_globule_sensitivity.csv`) and `audit_summary.json` (81/81 checks passed) |
| `baseline_data/` | Read-only reference tables copied from the frozen baseline study for standalone reproducibility |
| `assets/` | All 9 publication figures in paired 300-DPI PNG and vector SVG formats |

---

## Module Guide (`scripts/`)

| Script | Module | Scope & Primary Outputs |
|---|---|---|
| `00_fetch_noncoding_and_cosmic_data.py` | 0 | Open public dataset ingestion manifest, UCSC REST fallback, and strict controlled-access quarantine |
| `01_quantum_fractal_dna_mutator.py` | 1 | 12-channel thermal kill-switch ($k_B T$, coherent/incoherent whole-genome SNR) & $\pi$-stack hole transport |
| `02_validate_somatic_aging_and_flight.py` | 2 | Zenodo normal-tissue WGS 5-fold CV predictive lift ($0/10$), COSMIC SBS96 NNLS, and Inspiration4 OSD-570 snRNA-seq |
| `03_validate_evolutionary_leaps.py` | 3 | UCSC hg38 HAR/HAQER sequence-proxy gBGC-controlled enrichment ($0/5$) and 9-regime Dual-Gate phase boundaries |
| `04_generate_figures_and_audit.py` | 4 | Publication figures 1--4 (PNG + SVG) |
| `05_audit_results.py` | 5 | Automated 81-check invariant, probability-simplex, bound, negative-control, non-empty 1000G window, and file-integrity audit |
| `06_fractal_globule_chromatin_target.py` | 6 | Deterministic 3D Hilbert fractal-globule track simulation ($81.92\,\mathrm{Mb}$, $15{,}000$ tracks/architecture; conditional & unconditional denominators + `60 nm` / $R_g$-matched sensitivities), $^{40}\mathrm{K}$ microdosimetry, and radical-pair exclusion boundaries (including $4.204\,\mathrm{nm}$ dipolar--Zeeman equality) |
| `07_osdr_spaceflight_indel_audit.py` | 7 | Live NASA OSDR REST audit (11 accessions; $0/11$ open VCFs), OSD-570 snATAC-seq non-coding/repeat DARs (`chr1/2/3/7` $2{,}639/8{,}751$ annotated DARs + `chr22` repeats), ISS mouse brain DE, and COSMIC v3.4 ID83 benchmark |
| `08_1000g_open_noncoding_indel_audit.py` | 8 | Single-chromosome ($10.00\,\mathrm{Mb}$ `chr22`) high-coverage 1000 Genomes unrestricted $\ge 5\,\mathrm{bp}$ ID8-associated audit via exact HTSlib R-tree Tabix + HTTP 206 BGZF streaming ($26.70\times$, $1{,}258$ vs. $1$) |
| `09_iodp_drift_core_spectral_audit.py` | 9 | ODP Site 983 & IODP Site U1308 AR(1)-pre-whitened 10,000-surrogate MTM coherence and 2,000-surrogate reversal-window tests |
| `10_generate_phase1_figures.py` | 10 | Publication figures 5--8 (PNG + SVG) |
| `11_somatic_id8_radiation_and_multichr_1000g.py` | 11 | Kuijk et al. ($n=75$ clones, 27 donors; donor-first + clone-level + `delins`-excluded sensitivities) & Zhang et al. ($n=56$ B cells) somatic ID8-associated RT vs. aging + 6-autosome ($60.00\,\mathrm{Mb}$) 1000 Genomes germline audit via exact HTSlib R-tree Tabix ($17.51\times$, $6{,}060$ vs. $5$; $0/6$ sea-level $R_c$ GCR-aligned) |
| `12_generate_module11_figure.py` | 12 | Main manuscript Figure 3 (somatic RT/aging + $60.00\,\mathrm{Mb}$ germline survival/rigidity) |

---

## Deterministic Reproduction

All scripts use portable relative paths, fixed process-independent seeds (`20261128` for Modules 0--5; `20261129` with fixed architecture offsets for Modules 6--12), and single-threaded linear algebra:

```bash
git clone https://github.com/nahuelaquiles/cosmic-quantum-dna-dosimetry.git
cd cosmic-quantum-dna-dosimetry
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# 1. Verify all 81 quantitative, statistical, and integrity invariants on archived outputs:
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/05_audit_results.py

# 2. Re-run core biophysical and 3D fractal-globule simulations offline (no network required):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/01_quantum_fractal_dna_mutator.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/06_fractal_globule_chromatin_target.py

# 3. Re-run open-data empirical modules (fetches unrestricted public EBI/UCSC/OSDR/PANGAEA/Zenodo records):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/07_osdr_spaceflight_indel_audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/08_1000g_open_noncoding_indel_audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/09_iodp_drift_core_spectral_audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/11_somatic_id8_radiation_and_multichr_1000g.py

# 4. Regenerate all figures and re-run the 81-check audit:
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/04_generate_figures_and_audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/10_generate_phase1_figures.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/12_generate_module11_figure.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/05_audit_results.py

# 5. Compile both PNAS Research Report and Supporting Information Appendix PDFs (TeX Live):
pdflatex pnas_manuscript && bibtex pnas_manuscript && pdflatex pnas_manuscript && pdflatex pnas_manuscript
pdflatex pnas_si_appendix && bibtex pnas_si_appendix && pdflatex pnas_si_appendix && pdflatex pnas_si_appendix
```

---

## Open-Data Provenance & Quarantine Policy

Every empirical dataset used in this study is an unrestricted open public resource. Controlled-access biomedical repositories (EGA, dbGaP, PCAWG, UK Biobank, HGRAC) were strictly quarantined and excluded:

- **Normal somatic WGS SNVs & B-cell indels:** Zenodo `10.5281/zenodo.20558289` (Zhang et al., *PNAS* 2019, `10.1073/pnas.1902510116`; Kim et al., *Nature* 2022; Luquette et al., *Nature Genetics* 2022)
- **Healthy stem-cell radiotherapy/chemotherapy/aging somatic indels:** Kuijk et al., *Nature Communications* 2022 (`10.1038/s41467-022-33663-5`)
- **Germline high-coverage phased WGS (2,590 unrelated founders):** EBI IGSR 1000 Genomes Project GRCh38 (Byrska-Bishop et al., *Cell* 2022)
- **Spaceflight multi-omics:** NASA OSDR (`OSD-570`, `OSD-352`, `OSD-612`, `OSD-613`, `OSD-366`), Axiom-1 (`GSE276490`), JAXA (`OSD-530`)
- **Mutational signatures & genome tracks:** COSMIC v3.4 (`SBS96`, `ID83`), UCSC hg38 (`ncbiRefSeqCurated`, `RepeatMasker`, `HAR`, `HAQER`, `phastCons`; Keough et al., *Science* 2023, `10.1126/science.abm1696`)
- **North Atlantic pelagic drift cores:** PANGAEA (`10.1594/PANGAEA.740067`, `.808977`, `.904398`, `.808945`, `.871936`, `.831743`)

---

## License

Code and documentation are released under the MIT License (`LICENSE`). Underlying open public datasets remain governed by their respective repository licenses.
