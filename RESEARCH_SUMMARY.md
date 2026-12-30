# Research Summary — Machine-Readable Entry Point

**Title:** A Two-Arm Model of Kawasaki Disease: SLAMF7 Genetics and Early-Life BCG/CXCR3 Immunity Converging on Infant Coronary Vulnerability (ELN/SOX17/MEOX1, Low SMAD7/NLRC5) Across 60-Year Surveillance, 13 Sequencing Projects, and Five Heart Atlases  
**Author:** Zilong Wu (武子龙) — Orion Biotech (三极塔生物), New Zealand; Sanjita (Beijing) Biotechnology Co., Ltd. (三极塔（北京）生物科技有限公司), Beijing, China (`z.wu@orion-biotech.com`)  
**Version:** 2.0.0 (2026-12-31)  
**Preprint PDF:** [`preprint_biorxiv_v2/Kawasaki_Disease_Preprint_bioRxiv_v2.pdf`](preprint_biorxiv_v2/Kawasaki_Disease_Preprint_bioRxiv_v2.pdf)  
**Markdown Source:** [`preprint_biorxiv_v2/manuscript_biorxiv_v2.md`](preprint_biorxiv_v2/manuscript_biorxiv_v2.md)  
**Zenodo Archive DOI:** [10.5281/zenodo.25787452](https://doi.org/10.5281/zenodo.25787452)  
**Repository:** https://github.com/fatgingercats/kawasaki

---

## Core Thesis (Two-Arm Model)

Kawasaki disease (KD) susceptibility and coronary artery aneurysm (CAA) susceptibility appear to be governed by two separable, interacting processes:

1. **Arm 1 — Immune Timing and Priming:** Transmissible triggers drove Japan's real 1979, 1982, and 1986 epidemics and the 2020 COVID-19 pandemic drop, yet no single persistent pathogen was detected across 13 sequencing projects or 19 monitored infections. Instead, shifts in infant KD timing following national BCG schedule changes in Japan and Taiwan, a cross-ancestry *SLAMF7* eQTL (`rs563781-C`), *in vivo* post-BCG fungal-stimulated interferon overlap with KD coronary tissue, and circulating/aortic `CXCR3+`/`SLAMF7+` T-cell dynamics point toward variation in early immune priming and inflammatory responsiveness.
2. **Arm 2 — Arterial Developmental Vulnerability:** Once KD develops, infants have roughly twice the risk of acute coronary artery lesions (`RR = 2.08`) and over three times the risk of moderate/giant aneurysms (`RR = 3.09`) compared with children aged 1–4 years, without any excess of valvular lesions (`RR = 0.80`). Across five human heart atlases (`251,338` single cells + `12,744` adult RCA spatial spots), infant vascular smooth muscle cells (VSMCs) display elevated elastogenesis (`ELN`, `FBLN5`, `SKIL`), lower detection of regulatory/barrier genes (`SMAD7`, `NLRC5`, `PROCR`, `NT5E`), and endothelial `SOX17`/`MEOX1` asymmetry relative to endocardium/valves.

Neither a transient **hit-and-run** infection cleared before sampling nor a **multi-trigger** model (different preceding exposures eliciting a convergent host response) is ruled out by current public data.

---

## Machine-Readable Repository Index

For automated parsing, scientific auditing, and agent-driven reuse, start with these root-level structured files:

| File | Format | Purpose |
|---|---|---|
| [`RESEARCH_SUMMARY.md`](RESEARCH_SUMMARY.md) | Markdown | Rapid human and agent entry point and index of all structured assets |
| [`FINDINGS.json`](FINDINGS.json) | JSON | 18 structured scientific findings with metrics, sample sizes, evidence status, caveats, and provenance |
| [`HYPOTHESES.md`](HYPOTHESES.md) | Markdown | Status ledger of 14 etiological and mechanistic hypotheses (supported, weakened/artifact, null, unresolved) |
| [`NEGATIVE_RESULTS.csv`](NEGATIVE_RESULTS.csv) | CSV | 26 verified negative findings, null bounds, and technical artifacts to prevent redundant re-investigation |
| [`EVIDENCE_MATRIX.csv`](EVIDENCE_MATRIX.csv) | CSV | Dataset-by-domain crosswalk mapping cohorts, controls, sample reuse, and model discrimination |
| [`LIMITATIONS.md`](LIMITATIONS.md) | Markdown | Explicit counterexamples, confounding boundaries, and prospective validation designs |
| [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) | Markdown | Environment setup, script-to-result map, dataset access rules, and unit test verification |
| [`CITATION.cff`](CITATION.cff) | CFF YAML | Standardized citation metadata, author affiliations, version, and Zenodo DOI |

---

## Headline Quantitative Findings (Cross-Linked to `FINDINGS.json`)

| Finding ID | Domain | Summary | Key Statistic | Evidence Status |
|---|---|---|---|---|
| `KD-EPI-001` | Epidemiology | 1979/1982/1986 Japan peaks were real coronary-damaging waves | Deaths `14→34→8`, `16→46→15`, `10→18→9`; CFR `0.278%` vs `0.228%`; M:F *P* = `4.24e-5` | Observational |
| `KD-EPI-002` | Epidemiology | 1995–96 to 2023–24 typical KD rose 3.44-fold | Typical `89.5 → 307.5/100k` (`3.44×`); incomplete/atypical `20.8%` of rise | Observational |
| `KD-EPI-003` | Epidemiology | 2020 COVID-19 drop smaller in infants; monotonic post-trough rebound | JP `−28.3%` (<1y) vs `−37.5%` (1–4y); KR `−20.7%` vs `−50.4%`; rebound ρ = `1.00`, *P* = `2/720` | Observational |
| `KD-BCG-001` | Vaccine Policy | Japan 2013 BCG delay shifted infant KD timing | `3–5m / 9–11m` ratio `−32.4%` (*P* = `1.82e-9`); ~`20%` in typical/IVIG-R KD | Ecological natural experiment |
| `KD-BCG-002` | Vaccine Policy | Taiwan 2016 BCG delay replicated shift; 2010 polio shift null; Korea control null | TW BCG `−31.8%` (HC3 *P* = `1.73e-5`); TW polio *P* = `0.865`; KR `+10.4%` | Ecological natural experiment |
| `KD-GEN-001` | Genetics | Cross-ancestry *SLAMF7* eQTL (`rs563781-C`), independent of *FCGR2A* | EU OR `1.34`, JECS OR `1.24`, meta OR `1.304` (*P* = `1.84e-7`); JPT AF `89.4%` > EUR `65.1%` > AFR `45.6%` | Observational genetic association |
| `KD-GEN-002` | Genetics | Six established GWAS loci explain little of Hawaii 15-fold gap | Multiplicative risk ratio `1.15×` (upper bound `4.07×`) vs Hawaii `~15×` | Quantitative population model |
| `KD-IMM-001` | Immunology | Post-BCG *C. albicans* PBMC response overlaps KD coronary ISGs with zero virus | `GSE124217` vs `GSE64486`: ρ = `+0.211` (*P* = `2.08e-119`); 24-gene leukAdj OR = `3.25` (*P* = `2.56e-6`) | Observational transcriptomic convergence |
| `KD-IMM-002` | Immunology | Blood `CXCR3+`/`SLAMF7+` T-cell rebound post-IVIG and mouse LCWE aortic enrichment | `6/6` post-IVIG CD8 rebound (`GSE168732`); `39–40×` aortic enrichment (`GSE178765`) | Observational + animal model |
| `KD-IMM-003` | Immunology | Prep-matched acute KD vs MIS-C divergence (`GSE178491` poly(A)) | `PBX3`, `FBLN2`, `SOX17` higher in KD; `SMAD7` in `GSE254657` was 10x chemistry artifact | Observational (small sample, *n* = `10` vs `10`) |
| `KD-VASC-001` | Cardiac Outcomes | Infants have 2× acute coronary risk without excess valvular lesions | Wave 28 (*N* = `29,841`): acute CAL RR `2.08`, mod/giant `3.09`, 1m CAL `3.24`, valve RR `0.80` | National surveillance |
| `KD-VASC-002` | Heart Atlas | Infant VSMC elastogenesis (`ELN`/`FBLN5`/`SKIL`) vs endocardium | Paired *ELN* Δ = `+3.444` (330-perm *P* = `0.00303`, *q* = `0.0495`); fetal–adult `+3.01` (*q* = `0.0035`) | Single-cell observational (CHD pediatric donors) |
| `KD-VASC-003` | Heart Atlas | Infant VSMC regulatory/barrier deficit (`SMAD7`, `NLRC5`, `PROCR`, `NT5E`) & `SOX17`/`MEOX1` | `SMAD7` `1.71%` vs `38.75%` (`1:22`); `NLRC5` `2.80%` vs `22.22%` (`1:8`); *PROCR* `−3.83` (*q* = `0.0251`) | Single-cell observational |
| `KD-ART-001` | Forensics | Verified technical artifacts across public KD omics datasets | `DRP006594` EIAV = `1,666`-bp *pol* cassette; `SRP594059` = index hopping; `GSE73463` = `GSE63881` duplicate | Verified technical artifact |
