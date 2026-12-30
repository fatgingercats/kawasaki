# A Two-Arm Model of Kawasaki Disease: SLAMF7 Genetics and Early-Life BCG/CXCR3 Immunity Converging on Infant Coronary Vulnerability (ELN/SOX17/MEOX1, Low SMAD7/NLRC5) Across 60-Year Surveillance, 13 Sequencing Projects, and Five Heart Atlases

[![Preprint](https://img.shields.io/badge/Preprint-bioRxiv%20%2F%20medRxiv%20v2-1E3A5F)](preprint_biorxiv_v2/Kawasaki_Disease_Preprint_bioRxiv_v2.pdf)
[![License](https://img.shields.io/badge/Code%20%26%20Data-Open%20Reproducible-0D9488)](#data-and-code-availability)
[![Zenodo](https://img.shields.io/badge/Zenodo%20DOI-10.5281%2Fzenodo.25787452-0D9488)](https://doi.org/10.5281/zenodo.25787452)

**Author:** Zilong Wu / 武子龙 (Orion Biotech / 三极塔生物, New Zealand; Sanjita (Beijing) Biotechnology Co., Ltd. / 三极塔（北京）生物科技有限公司, Beijing, China)  
**Contact:** `z.wu@orion-biotech.com`

---

## Preprint & Flagship Manuscript

- **Full Manuscript PDF (v2 — 35 pages, 8 high-resolution 300-DPI figures, 6 summary tables, 49 verified references):**  
  [`preprint_biorxiv_v2/Kawasaki_Disease_Preprint_bioRxiv_v2.pdf`](preprint_biorxiv_v2/Kawasaki_Disease_Preprint_bioRxiv_v2.pdf)
- **Markdown Source:** [`preprint_biorxiv_v2/manuscript_biorxiv_v2.md`](preprint_biorxiv_v2/manuscript_biorxiv_v2.md)
- **Supplementary Table S1 (Negative & Null Ledger):** [`preprint_biorxiv_v2/Supplementary_Table_S1_Negative_Null_Ledger.csv`](preprint_biorxiv_v2/Supplementary_Table_S1_Negative_Null_Ledger.csv)
- **Archived v1 Preprint (preserved untouched):** [`preprint_medrxiv/Kawasaki_Disease_Preprint_medRxiv.pdf`](preprint_medrxiv/Kawasaki_Disease_Preprint_medRxiv.pdf)

---

## Machine-Readable Scientific Discovery Index (AI-Ready)

This repository exposes a structured, machine-readable scientific index so human researchers and automated research agents can rapidly audit every finding, metric, evidence grade, negative result, limitation, and citation provenance:

| File | Description |
|---|---|
| [`RESEARCH_SUMMARY.md`](RESEARCH_SUMMARY.md) | Rapid entry point summarizing the Two-Arm Model and cross-linked finding IDs |
| [`FINDINGS.json`](FINDINGS.json) | Machine-readable JSON index of 18 core findings with numeric metrics, datasets, sample sizes, evidence grades, and caveats |
| [`HYPOTHESES.md`](HYPOTHESES.md) | Evidentiary status ledger across 14 Kawasaki disease etiological and mechanistic hypotheses |
| [`NEGATIVE_RESULTS.csv`](NEGATIVE_RESULTS.csv) | 26 verified negative findings, null bounds, and technical artifacts (RFC-4180 CSV) |
| [`EVIDENCE_MATRIX.csv`](EVIDENCE_MATRIX.csv) | 18-row crosswalk mapping datasets, control arms, sample reuse, validation status, and model discrimination |
| [`LIMITATIONS.md`](LIMITATIONS.md) | Explicit counterexamples, ecological/confounding boundaries, and prospective validation designs |
| [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) | Environment setup, module-to-output execution map, and public dataset compliance |
| [`CITATION.cff`](CITATION.cff) | Standardized CFF v1.2.0 author, affiliation, version, and Zenodo DOI metadata |

---

## Key Discoveries at a Glance

Across **60 years of Japanese national surveillance (`1965–2024`, `N = 475,529`)**, **four national BCG vaccination natural experiments (`>410,000` KD cases + `1.21M` birth cohort)**, **European (`N = 8,456`) and Japanese JECS (`N = 61,862`) GWAS**, **46 GEO blood transcriptomics series**, **13 public raw sequencing projects (14 tissue compartments)**, **six audited shared-epitope papers (`2008–2026`)**, **four *in vivo* human BCG transcriptomes**, **two independent human blood scRNA-seq cohorts**, **mouse LCWE aortitis scRNA-seq**, **prep-matched acute KD vs acute MIS-C RNA-seq**, and **five human heart atlases (`251,338` cells + `12,744` RCA spatial spots)**, this study establishes a **Two-Arm Architecture** of Kawasaki disease alongside a transparent negative-and-null boundary ledger:

1. **Verified Technical Artifacts & Null Boundaries (13 Sequencing Projects / 14 Datasets):**
   - Falsifies specific recurring artifacts: `DRP006594` EIAV retrovirus = 1,666-bp recombinant *pol* plasmid (`NC_001450.1:2294–3959`); `SRP594059` shared `IGH` clones = index hopping (`163/164` in controls); `GSE73463` = `GSE63881` sample duplicate (`cosine 0.959`); `GSE168732` `GSYN` motif = germline `TRBJ2-1`; `GSE254657` `SMAD7` difference = `10x v2/v3` chemistry artifact.
   - No reproducible support (within finite sample/depth bounds) for persistent known/dark-matter PalmDB viruses (`13` projects), *HERV-K18* or 27,750-locus HERV activation (`p = 0.52` vs febrile controls), superantigen `TRBV` skewing (`0/39`), KD-specific bulk blood IL-1 (`AUC 0.40–0.51`) or cell-adjusted FcγR activation (`0/5` FDR), ecological Jomon/Hokkaido ancestry gradients (`HC3 p = 0.152`), extrapolated maternal bias (`50.66%` over 25 years), single routinely monitored pathogens (`0/19` modern TWFE; 1980s NIID IASR phase mismatches), or externally replicated shared-peptide/inclusion-body proof of a foreign pathogen (Fréchet cumulative living peptide `[70.6%, 100.0%]`, `0/11` coronary IHC).

2. **Arm 1 — Transmissible Triggers, Independent `SLAMF7` Genetics, and Early-Life BCG-Amplifiable `CXCR3` Immunity:**
   - **Real Epidemic Waves:** Within-same-survey-wave comparisons of Japan's 1979, 1982, and 1986 spring mega-epidemics prove they were genuine coronary-damaging waves—not media panic or mild-rash misdiagnosis—with non-diluted fatality (`0.278%` vs `0.228%`; death triplets `14→34→8`, `16→46→15`, `10→18→9`), `93.3%` strict definite purity in 1982, flat `16.5%–17.0%` `≥1`-month cardiac sequelae, elevated sibling co-occurrence (`2.1%/1.9%`), and `M:F` compression (`1.313` vs `1.395`, `p = 4.24 × 10⁻⁵`). From `1995–96` to `2023–24`, strict `≥5/6` typical KD rose `3.44×` (`89.5 → 307.5 / 100k`; incomplete KD explains only `20.8%`).
   - **Novel Cross-Ancestry `SLAMF7` eQTL (`rs563781-C`):** Independent of `FCGR2A` (`726 kb` distant, `r² < 0.05` in EUR & JPT), replicated across Europe (`OR = 1.34, P = 6.68 × 10⁻⁶`) and Japanese JECS (`OR = 1.24, P = 8.62 × 10⁻³`; IVW meta `OR = 1.304, P = 1.84 × 10⁻⁷`), directly upregulating `SLAMF7` in GTEx v8 (`Esophagus_Mucosa P = 3.51 × 10⁻⁹`; `Spleen P = 2.26 × 10⁻⁵`), with risk-allele `C` frequency matching the global KD gradient (**1000G JPT `89.4%` > EAS `82.4%` > EUR `65.1%` > AFR `45.6%`**).
   - **Four-Country BCG Natural Experiments & Zero-Virus Coronary ISGs:** Shifting BCG vaccination age bidirectionally shifted infant KD timing in Japan (`Apr 2005`: `6–8m/9–11m +9.5%, p = 0.0037`; `Apr 2013`: `3–5m/9–11m -32.4%, p = 1.82 × 10⁻⁹`, with severity stratification separating `~20%` biological shift in typical/IVIG-resistant KD from extra `-22%` scar-clue loss in `1–2`-symptom incomplete KD), Taiwan (`Jan 2016 BCG -31.8%, HC3 p = 1.73 × 10⁻⁵` vs `Mar 2010 OPV→IPV` null `p = 0.865`), South Korea negative control (`-32.2%` birth drop, no BCG delay → `+10.4%`), and Finland (`2006` BCG stop → mean age `2.6 → 3.0y`). Mechanistically, *in vivo* Month-3 post-BCG human PBMCs challenged with non-viral *C. albicans* (`GSE124217`) reproduced the human KD autopsy coronary-wall transcriptome (`rho = +0.211, p = 2.08 × 10⁻¹¹⁹`; 24-gene leukAdj overlap `OR = 3.25, p = 2.56 × 10⁻⁶`: `IFI44L, RSAD2, ZBP1, OAS2, IFIT1/2, IFIH1, SLAMF7, CXCL9/10, STAT1`) with zero virus present, mirrored by blood `CXCR3+/SLAMF7+` T-cell depletion (`6/6` post-IVIG rebound in `GSE168732`, deepest in `KD_CAL` in `GSE254657`) and `39–40×` infiltration inside zero-virus mouse LCWE vasculitic aortas (`GSE178765`).

3. **Arm 2 — Universal Infant Coronary Smooth-Muscle Vulnerability & KD-vs-MIS-C Divergence:**
   - Across `251,338` human heart single cells (`Hill 2022`, `Sim 2021`, `Valve/OFT`, `Integrated Fetal/Adult`) + `12,744` adult spatial RCA spots, arterial/coronary EC markers `SOX17` (`>2.2×`) and `MEOX1` (`>2.1×`) separate vascular from endocardial/valve EC, while infant myocardial VSMCs occupy an active `ELN/FBLN5/NGFR/BEX3/BAMBI` remodeling state with **`22×` lower `SMAD7` brake (`1.71%` vs `38.75%`), `8×` lower `NLRC5` (`2.80%` vs `22.22%`), and low `PROCR/NT5E` mRNA** relative to same-heart infant endocardium—matching both the `2.41×` `<1y` coronary-vs-valve contrast and `1.41–1.67×` infant 1-month small-aneurysm persistence across Japanese surveys W26–W28 (while recognizing the `>=10y` late-presenting moderate/giant aneurysm counterexample, `Hill 2022` CHD infant boundary, and bulk `GSE64486` developmental-set permutation null `p ≈ 0.16`).
   - In prep-matched `GSE178491` `polyA` RNA-seq (`10` Acute KD vs `10` Acute MIS-C), KD broke significantly higher on arterial-remodeling **`PBX3` (`adj p = 0.0024`), `FBLN2` (`p = 0.013`), and `SOX17` (`adj p = 0.037`)**, while 2,000-permutation JECS GWAS testing confirmed zero aggregate GWAS enrichment across Arm-2 vascular genes (`emp p = 0.106–0.285`).

---

## Repository Structure

```text
kawasaki/
├── preprint_biorxiv_v2/            # Flagship v2 preprint (MD, HTML, 32-page PDF, 8 300-DPI figures, Supp Table S1)
├── preprint_medrxiv/               # Archived v1 preprint (preserved untouched)
├── protocol/                       # Preregistered analysis plans and configuration locks (M0–M5)
├── src/                            # Reproducible Python & shell scripts for all analyses (M1–M8, audit01–04, host01–36)
├── tests/                          # Automated verification and regression tests (pytest)
├── outputs/
│   ├── negative_and_null_ledger.csv
│   ├── causal_discovery_matrix.md
│   ├── audit01/ ... audit04_20261229/
│   ├── m6_heart/, m7_hitandrun/, m8_niche/, age_final/
│   └── host01/ ... host36/         # Round-by-round verified summary CSVs and READMEs
├── round1/, round2/                # Early hypothesis-elimination protocols and reports
└── RESEARCH_STATUS.md              # Chronological index of audit rounds
```

---

## Data and Code Availability

- **Public Repositories:** All primary raw datasets are publicly archived under their original accession numbers (`GSE178491`, `GSE64486`, `GSE168732`, `GSE254657`, `GSE200743`, `GSE63881`, `GSE73461`, `GSE73463`, `GSE68004`, `GSE255555`, `GSE167028`, `GSE345987`, `GSE18606`, `GSE48498`, `GSE262098`, `GSE288201`, `GSE124218`, `GSE124217`, `GSE86627`, `GSE178765`, `DRP006594`, `SRP229553`, `SRP594059`, `DRP000446`, `DRP004680`/`PRJDB7117`, `ERP189738`, `PRJNA1370643`, `PRJDB9066`, `PRJNA1338940`, `PRJNA826467`, GWAS Catalog `GCST90013537` and `GCST90014243`, GTEx v8, VDJdb `2026-11-06`, CELLxGENE human heart/lung atlases, and Jichi Medical University Japanese Nationwide Surveys 6–28).
- **Large Raw Downloads Excluded:** Raw sequencing FASTQs, `.h5ad` single-cell objects, and bulk GEO matrices (`data/`, ~53 GB) are excluded via `.gitignore` and can be re-fetched directly from their public accessions.
- **JECS PheWeb Compliance:** Raw full-genome JECS summary statistics (`kawasaki_disease_cum_4y`, *Nature* 2026) are not redistributed in this repository in accordance with JECS PheWeb Terms and Conditions (`https://jecs-pheweb.ncchd.go.jp/pheno/kawasaki_disease_cum_4y`).

---

## Citation

> Wu Z (武子龙). *A Two-Arm Architecture of Kawasaki Disease: SLAMF7 Genetics and Early-Life BCG-Amplifiable CXCR3 Immunity Converging on Infant Coronary Smooth-Muscle Vulnerability (ELN/SOX17/MEOX1, Low SMAD7/NLRC5) Across 60-Year Surveillance, 13 Sequencing Projects, and Five Heart Atlases.* bioRxiv / medRxiv Preprint v2 (2026). Code & audited outputs: `https://github.com/fatgingercats/kawasaki`; Archival supplementary data & figures DOI: `https://doi.org/10.5281/zenodo.25787452`.
