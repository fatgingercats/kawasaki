# Reproducibility Guide

This guide documents how to reproduce the statistical audits, curated summary tables, figures, and final bioRxiv/medRxiv v2 preprint from this repository and its paired Zenodo archive ([10.5281/zenodo.25787452](https://doi.org/10.5281/zenodo.25787452)).

---

## 1. Software Environment

- **Operating System Tested:** macOS (Apple Silicon / x86_64) and Linux (Ubuntu x86_64)
- **Python Version:** Python 3.11+ (`python3.12` used for final v2 build)
- **Core Dependencies:** Listed in [`requirements.txt`](requirements.txt) (`pandas`, `numpy`, `scipy`, `statsmodels`, `matplotlib`, `seaborn`, `pypdf`, `pytest`)
- **PDF Rendering:** Google Chrome headless (`--headless=new --no-pdf-header-footer --print-to-pdf=...`)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

---

## 2. Repository Structure & Execution Map

| Directory / File | Contents |
|---|---|
| `FINDINGS.json`, `NEGATIVE_RESULTS.csv`, `EVIDENCE_MATRIX.csv`, `HYPOTHESES.md`, `LIMITATIONS.md`, `RESEARCH_SUMMARY.md`, `CITATION.cff` | Machine-readable scientific index and provenance ledger |
| `preprint_biorxiv_v2/` | Final v2 manuscript Markdown (`manuscript_biorxiv_v2.md`), HTML, 35-page 300-DPI PDF, 8 figures (`figures/fig1..fig8.png`), Supplementary Table S1, and build scripts (`build_biorxiv_v2_pdf.py`, `make_new_figures_v2.py`) |
| `preprint_medrxiv/` | Archived v1 preprint preserved untouched for version traceability |
| `protocol/` | Preregistered analysis protocols and audit specifications |
| `src/` | 190 reproducible Python/shell analysis scripts organized by module (`m3_omics_forensics/`, `m4_secular_apc/`, `m6_heart/`, `m8_niche/`, and rounds `host16_*.py` through `host36.py`) |
| `outputs/` | Curated summary CSV/JSON outputs and audit logs (`outputs/tables/`, `outputs/audit01/`, `outputs/audit03/`, `outputs/audit04_20261229/`, `outputs/m6_heart/`, `outputs/host31_gwas_coronary_eqtl/`, `outputs/host32_1979_1982_1986_epidemics/`, `outputs/host33_1964_2024_forensic_audit/`, etc.) |
| `tests/` | Automated pytest unit tests validating scoring logic, matrix IO, and statistical bounds |

---

## 3. Running Unit Tests & Rebuilding the Preprint

### Run Automated Tests
```bash
pytest
```

### Regenerate V2 Figures (Figures 6–8) and Publication PDF
```bash
python3 preprint_biorxiv_v2/make_new_figures_v2.py
python3 preprint_biorxiv_v2/build_biorxiv_v2_pdf.py
```
Expected outputs:
- `preprint_biorxiv_v2/manuscript_biorxiv_v2.html`
- `preprint_biorxiv_v2/Kawasaki_Disease_Preprint_bioRxiv_v2.pdf` (35 pages, 300-DPI embedded figures, landscape tables)

---

## 4. Key Module Scripts by Domain

| Analytical Layer | Primary Script(s) | Primary Output(s) |
|---|---|---|
| Whole-blood FcγR, IL-1, metadata, and GSE63881/GSE73463 audits | `src/m3_omics_forensics/run_m3.py`, `fcgr_cellcomp_audit.py`, `confounder_audit.py` | `outputs/tables/m3_fcgr_gene_and_cellcomp_audit.csv`, `outputs/tables/m3_confounder_ivig_age_audit.csv` |
| Surveillance, pandemic age rebound, and regional models | `src/m4_secular_apc/run_m4.py` | `outputs/tables/m4_age_rebound_ratios.csv`, `outputs/audit01/age.csv` |
| Heart atlas donor-level VSMC vs endocardium & sensitivity audits | `src/m6_heart/dudu_m6_pseudobulk.py`, `m6_strict_filter_and_gwas.py`, `m6_devils_advocate.py` | `outputs/m6_heart/m6_strict_audit_VSMC_minus_Endo.csv`, `outputs/audit04_20261229/heart_atlas_donor_audit.csv` |
| 13-project sequencing, HERV, and extra virome screening | `src/m8_niche/dudu_m8b_trojan_virome.py`, `src/m8_niche/m8a_cross_atlas_audit.py` | `preprint_biorxiv_v2/Supplementary_Table_S1_Negative_Null_Ledger.csv` |
| Four-country BCG natural experiments & *in vivo* BCG mechanism | `src/host17_bcg.py`, `host20_bcg_deep.py`, `host20_bcg_mechanism.py`, `host22_japan_bcg2013_nat_exp.py`, `host23_bcg_26yr_audit.py` | `outputs/host20*/`, `outputs/host22*/`, `outputs/host23*/` |
| `CXCR3`/`SLAMF7`, KD vs MIS-C, and mouse LCWE vasculitis | `src/host21_axis_clinical.py`, `src/host34_arteries.py`, `src/host35_timing.py`, `src/host36.py` | `outputs/host21*/`, `outputs/host34*/`, `outputs/host35*/`, `outputs/host36*/` |
| `SLAMF7 rs563781-C` cross-ancestry eQTL & 2,000-perm GWAS null | `outputs/host31_gwas_coronary_eqtl/` | `outputs/host31_gwas_coronary_eqtl/` |
| 1979/1982/1986 epidemic forensics & 55-year JNSKD audit | `outputs/host32_1979_1982_1986_epidemics/`, `outputs/host33_1964_2024_forensic_audit/` | `outputs/host32*/`, `outputs/host33*/` |

---

## 5. External Public Data Access & Compliance

All primary datasets are publicly accessible under their original repository accessions:
- **GEO / SRA / ENA:** `GSE178491`, `GSE64486`, `GSE168732`, `GSE254657`, `GSE200743`, `GSE63881`, `GSE73461`, `GSE73463`, `GSE68004`, `GSE255555`, `GSE167028`, `GSE345987`, `GSE18606`, `GSE48498`, `GSE262098`, `GSE288201`, `GSE124218`, `GSE124217`, `GSE86627`, `GSE178765`, `DRP006594`, `SRP229553`, `SRP594059`, `DRP000446`, `DRP004680`/`PRJDB7117`, `ERP189738`, `PRJNA1370643`, `PRJDB9066`, `PRJNA1338940`, `PRJNA826467`.
- **Genetics & eQTL:** GWAS Catalog (`GCST90013537`, `GCST90014243`), GTEx v8, Ensembl / 1000 Genomes Phase 3, and **JECS PheWeb** (`kawasaki_disease_cum_4y`, https://jecs-pheweb.ncchd.go.jp/pheno/kawasaki_disease_cum_4y).
  - **Redistribution notice:** In compliance with JECS PheWeb Terms and Conditions, raw genome-wide JECS summary statistic files are **not redistributed** in this repository or in Zenodo. Researchers must download `kawasaki_disease_cum_4y` directly from JECS PheWeb under its terms of use.
- **Single-Cell Atlases & Immune Databases:** CELLxGENE human heart and lung atlases (Hill 2022, Sim 2021, Integrated Fetal/Adult Heart, OFT/Valve Normal, Spatial RCA) and VDJdb (`vdjdb-2026-11-06`).
- **Zenodo Archival Bundle:** `Kawasaki_Disease_TwoArm_Zenodo_v2.0.zip` ([DOI: 10.5281/zenodo.25787452](https://doi.org/10.5281/zenodo.25787452)), verified with `SHA256SUMS.txt`.
