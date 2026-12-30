# Kawasaki Disease Etiological and Mechanistic Hypotheses Ledger

This document tracks the current evidentiary status of 14 major hypotheses evaluated across 60 years of surveillance, four BCG policy natural experiments, cross-ancestry GWAS, 46 blood expression cohorts, 13 raw sequencing projects, six antibody studies, four *in vivo* BCG transcriptomes, mouse LCWE vasculitis, and five human heart atlases.

**Status Taxonomy:**
- `SUPPORTED_OBSERVATIONAL`: Consistent multi-cohort observational signal; requires prospective/individual-level causal validation.
- `PLAUSIBLE_UNRESOLVED`: Consistent with available evidence and cannot be excluded with current public datasets.
- `WEAKENED_OR_CONFOUNDED`: Initial signal attenuated or explained by technical artifacts, donor reuse, or cell-composition confounding.
- `NULL_WITHIN_BOUNDS`: No reproducible signal detected within evaluated cohorts, sample sizes, and sequencing depths.

---

## 1. Hypotheses Supported by Converging Observational Evidence (Require Prospective Causal Testing)

### H1. Two-Arm Separability (Illness Timing vs Arterial Injury Vulnerability)
- **Status:** `SUPPORTED_OBSERVATIONAL` (`KD-VASC-001`, `KD-BCG-001`, `KD-VASC-002`, `KD-VASC-003`)
- **Summary:** Determinants of *when* a susceptible child develops KD (immune priming, *SLAMF7*/`CXCR3` responsiveness, transmissible triggers) are separable from determinants of *where* vascular injury occurs once KD begins (developmental state of the infant coronary arterial wall).
- **Decisive Evidence:** In Japan's 2023–2024 survey (*N* = `29,841`), infants (`<1y`) had `2.08×` acute coronary lesions (`95% CI 1.89–2.28`) and `3.09×` moderate/giant aneurysms (`2.43–3.93`) versus ages `1–4y`, but **no excess of valvular lesions** (`RR = 0.80, 95% CI 0.61–1.06`) in the same hearts.
- **What Would Falsify It:** Age-matched healthy infant versus older-child epicardial coronary arteries showing no difference in `ELN`/`FBLN5`/`SMAD7`/`NLRC5`/`PROCR`/`SOX17`/`MEOX1` protein levels or inflammatory response, or complete explanation of the infant coronary excess by diagnostic/treatment delay.

### H2. Early-Life BCG Immune Priming Modulating Infant KD Timing
- **Status:** `SUPPORTED_OBSERVATIONAL` (`KD-BCG-001`, `KD-BCG-002`, `KD-IMM-001`, `KD-IMM-002`)
- **Summary:** Delaying infant BCG vaccination shifts the distribution of KD onset within infancy (Japan 2013 `−32.4%`, Taiwan 2016 `−31.8%`; Finland cessation mean age `2.6 → 3.0y`), whereas a polio schedule change in Taiwan (`P = 0.865`) and a sharp birth decline without BCG delay in South Korea (`+10.4%`) did not produce this shift. Severity stratification in Japan indicates both a diagnostic scar-recognition component (`−43.4%` in `1–2`-symptom incomplete KD) and a persistent `~20%` shift in typical (`≥5/6` criteria) and IVIG-resistant KD. Mechanistically, *in vivo* Month-3 post-BCG PBMCs stimulated with non-viral *C. albicans* (`GSE124217`) reproduce human KD coronary-wall interferon-stimulated genes (`OR = 3.25, P = 2.56 × 10⁻⁶`) without any virus present.
- **Key Caveat:** All four national comparisons are ecological; individual vaccination dates linked to KD onset are absent. Aggregate data do not show that BCG increases cumulative lifetime KD risk and do not justify altering childhood BCG schedules.

### H3. Cross-Ancestry *SLAMF7* Genetic Susceptibility (`rs563781-C`) Independent of *FCGR2A*
- **Status:** `SUPPORTED_OBSERVATIONAL` (`KD-GEN-001`)
- **Summary:** `rs563781-C` (`726 kb` from `FCGR2A`, LD `r² < 0.05` in EUR and JPT) shows directionally consistent KD association in Europe (`OR = 1.34, P = 6.68 × 10⁻⁶`) and Japanese JECS (`OR = 1.24, P = 8.62 × 10⁻³`; IVW meta `OR = 1.304, P = 1.84 × 10⁻⁷`, just short of `5 × 10⁻⁸`), upregulates *SLAMF7* expression in GTEx v8 (`Esophagus_Mucosa P = 3.51 × 10⁻⁹`, `Spleen P = 2.26 × 10⁻⁵`), and tracks the global KD incidence gradient (`JPT 89.4% > EAS 82.4% > EUR 65.1% > AFR 45.6%`).
- **What Would Confirm/Falsify It:** Independent replication in larger East Asian and multi-ancestry KD GWAS (`P < 5 × 10⁻⁸`) and functional eQTL testing in East Asian pediatric immune cells.

### H4. Developmental Infant Coronary Smooth-Muscle and Endothelial Vulnerability
- **Status:** `SUPPORTED_OBSERVATIONAL` (`KD-VASC-002`, `KD-VASC-003`)
- **Summary:** Across five human heart atlases, infant myocardial VSMCs show high active elastogenesis (`ELN` paired Δ = `+3.444`, *q* = `0.0495`; `FBLN5`, `SKIL`), low transcript detection of TGF-β/MHC-I/barrier regulators (`SMAD7` `1.71%` vs `38.75%`, `NLRC5` `2.80%` vs `22.22%`, `PROCR` paired Δ = `−3.83`, `NT5E`), and vascular-versus-endocardial `SOX17`/`MEOX1` asymmetry.
- **Counterexample / Boundary:** Older children (`≥10y`) still experience severe aneurysms (`host35`), demonstrating that infant arterial immaturity cannot account for all severe coronary outcomes.

### H5. Historical Japanese Epidemics (1979, 1982, 1986) Were Genuine Transmissible Waves
- **Status:** `SUPPORTED_OBSERVATIONAL` (`KD-EPI-001`, `KD-EPI-002`)
- **Summary:** Within-same-survey-cycle comparisons rule out media-driven misdiagnosis of mild viral rashes as the primary explanation for 1979, 1982, and 1986: deaths spiked alongside cases (`14→34→8`, `16→46→15`, `10→18→9`), CFR was not diluted (`0.278%` vs `0.228%`), `93.3%` of 1982 cases met strict definite criteria, persistent cardiac sequelae stayed flat (`16.5%–17.0%`), and male-to-female ratios compressed during epidemic years (`1.313` vs `1.395`, *P* = `4.24 × 10⁻⁵`). Separately, from `1995–96` to `2023–24`, strict typical (`≥5/6`) KD rose `3.44×`, while incomplete/atypical cases explained `20.8%` of the rise.

---

## 2. Hypotheses That Remain Plausible and Cannot Yet Be Distinguished

### H6. Transient "Hit-and-Run" Infectious Trigger
- **Status:** `PLAUSIBLE_UNRESOLVED` (`KD-SEQ-001`, `KD-EPI-001`, `KD-EPI-003`)
- **Summary:** A single transmissible agent that clears rapidly before clinical presentation (hospital sampling typically occurs on illness days `4–10`), or remains localized to an unsampled anatomical niche (e.g., upper airway mucosa before fever or regional lymphatics), remains consistent with both the 1979/1982/1986 epidemics, the 2020 NPI decline, and negative acute sequencing.

### H7. Multi-Trigger Convergent Host-Response Model
- **Status:** `PLAUSIBLE_UNRESOLVED` (`KD-EPI-003`, `KD-SEQ-001`, `KD-IMM-001`)
- **Summary:** Multiple distinct preceding respiratory, enteric, or environmental/microbial exposures acting on genetically and immunologically primed children (`SLAMF7`, BCG/trained-immunity window, `CXCR3` axis) could trigger a convergent acute vasculitis phenotype. This explains why no single monitored pathogen (`0/19` modern, `0` 1980s NIID calendars) or single sequenced virus accounts for all cases.

---

## 3. Hypotheses Weakened or Explained by Artifacts, Reuse, or Confounding

### H8. Serum Equine Infectious Anemia Virus (EIAV) Retrovirus Association (`DRP006594`)
- **Status:** `WEAKENED_OR_CONFOUNDED` (`KD-ART-001`)
- **Evidence:** Although initially significant (`q = 0.0158`), 100% of EIAV reads mapped exclusively to a single `1,666`-bp recombinant *pol* cassette (`NC_001450.1:2294–3959`) with zero reads across `gag`/`env`/LTR and zero replication in plasma cohort `SRP229553`—hallmark of laboratory reagent/plasmid contamination.

### H9. Whole-Blood Activating-vs-Inhibitory Fcγ Receptor Activation Specific to KD
- **Status:** `WEAKENED_OR_CONFOUNDED` (`KD-IMM-004`)
- **Evidence:** Four of five unadjusted whole-blood activating-minus-inhibitory FcγR contrasts were elevated (`GSE255555` KD vs bacterial was already null, *P* = `0.745`), but adjusting for neutrophil and monocyte markers attenuated all contrasts by `60.1%–129.4%` (`0/5` FDR-significant; `0/12` in sorted neutrophils `GSE345987`), indicating leukocyte-composition confounding.

### H10. Independent Multi-Cohort Proof of a Single Shared Foreign Viral Antigen (Rowley Antibody Series)
- **Status:** `WEAKENED_OR_CONFOUNDED` (`KD-AB-001`)
- **Evidence:** Living plasmablast reports from 2020, 2023, and 2025 drew repeatedly on overlapping donors (`KD1–KD12`) with evolving `IGHV3-74` antibody selection and shifting endpoints (`3/11`, `11/12`, `12/12`); fatal lung IHC (`20/20` vs `1/20`; `30/30` cumulative) contrasted with `0/11` coronary staining, no paired same-assay seroconversion, no quantitative `Kd` binding kinetics, and null external VirScan (`0/206` viruses in Quiat 2020, though `KDpeptide1/3` were absent from VirScan). The natural antigen remains unidentified.

### H11. Shared Public Plasmablast / B-Cell Clones Across Unrelated KD Patients
- **Status:** `WEAKENED_OR_CONFOUNDED` (`KD-ART-001`, `KD-SEQ-002`)
- **Evidence:** In bulk `IGH` sequencing (`SRP594059`), `163/164` apparently shared high-frequency clones also appeared in `7–8` of `9` controls (consistent with index hopping; `0/8` public permutation tests significant). In single-cell PBMC `scBCR` (`GSE168732`, `8,356` KD plasmablasts), clonal bursts were donor-private (`0` shared expanded clones; `IGHV3-74` *q* = `1.00`).

---

## 4. Hypotheses Null Within Evaluated Finite Bounds

### H12. Persistent Known or Novel ("Dark-Matter") Virus in Sampled Acute Tissues
- **Status:** `NULL_WITHIN_BOUNDS` (`KD-SEQ-001`)
- **Evidence:** Across 13 public sequencing projects (`14` anatomical compartment datasets spanning whole blood, serum, plasma, coronary FFPE, throat, nasopharynx, lymph node, stool, and PBMCs), no viral species or PalmDB RNA-dependent RNA polymerase (`RdRp`) contig met multiple-testing enrichment over matched controls.

### H13. Human Endogenous Retrovirus (*HERV-K18* / 27,750-Locus) or Classical Superantigen (`TRBV`) Driver
- **Status:** `NULL_WITHIN_BOUNDS` (`KD-SEQ-002`)
- **Evidence:** *HERV-K18* (`HML2_1q23.3`) did not differ between acute KD and same-prep febrile controls in blood (`17.0` vs `16.5`, *P* = `0.52`) or coronary tissue (`0.0` vs `1.0`, *P* = `1.00`); `0/1,670` blood loci and `0/2,102` coronary loci met FDR (`q < 0.05`). Across `39` `TRBV` families (`GSE168732`), `0/39` met FDR (minimum *q* = `0.371`; `TRBV11-2` *P* = `0.55–0.90`).

### H14. Six Established Common GWAS Loci, Ecological Jomon Ancestry, Maternal Bias, or Single Monitored Routine Infections Explaining Global/Temporal Patterns
- **Status:** `NULL_WITHIN_BOUNDS` (`KD-GEN-002`, `KD-EPI-003`)
- **Evidence:** Six common KD loci predict only a `1.15×` Japanese-vs-European risk ratio (`4.07×` limiting case) versus `~15×` in Hawaii; prefecture-level Jomon ancestry score (`JAS`) failed within-region adjustment (`HC3 P = 0.152`) and out-of-sample prediction; 25-year Japanese family histories showed `50.66%` maternal (`1,310` vs `1,276`, no sustained maternal excess); `0/19` routine infections tracked prefectural KD in fixed-effects models (minimum *q* = `0.9596`), and 1980s NIID calendars did not align with 1979/1982/1986 peaks.
