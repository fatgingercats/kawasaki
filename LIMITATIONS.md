# Limitations, Counterexamples, and Open Questions

This file explicitly documents the evidentiary boundaries, methodological limitations, negative counterexamples, and prospective studies required to test or falsify the Two-Arm Model of Kawasaki disease.

---

## 1. Ecological and Epidemiological Limitations

1. **No Individual-Level BCG Vaccination Dates (`KD-BCG-001`, `KD-BCG-002`):**
   - All four national BCG comparisons (Japan 2005/2013, Taiwan 2016, South Korea control, Finland 2006) rely on aggregate age-stratified surveillance counts rather than individual vaccination dates linked to KD diagnosis.
   - Aggregate data cannot separate biological immune-priming effects from BCG scar-erythema diagnostic recognition with exact precision, nor can they establish whether BCG vaccination changes individual cumulative lifetime KD risk.
   - **Clinical boundary:** These observational findings provide **no basis** for changing childhood BCG vaccination policies.

2. **ICD-9-CM to ICD-10-CM Coding Transition in Taiwan (January 2016):**
   - Taiwan shifted BCG vaccination from `0–1` month to `5–8` months in January 2016, the exact same month Taiwan's National Health Insurance transitioned from ICD-9-CM to ICD-10-CM. Although the primary outcome is an age ratio (`<1y / 1y`) rather than absolute case counts, differential coding behavior by age cannot be fully excluded without individual chart-validated records.

3. **Age-Specific Coronary Excess Partially Sensitive to Presentation Timing (`KD-VASC-001`):**
   - In Japanese Nationwide Survey wave 28 (`2023–2024`), infants had `RR = 2.08` for acute CAL and `RR = 0.80` for valvular lesions. However, when worst-case missingness bounds were restricted to typical cases presenting by illness day 7, the conservative lower bound fell below `1.0`, showing that delayed diagnosis and atypical presentation in infants likely explain part—though not necessarily all—of the excess coronary risk.

4. **Older-Child Severe Aneurysm Counterexample (`host35`):**
   - Children aged `≥10` years still develop severe and persistent coronary aneurysms (and present on or after illness day 8 more frequently: `52/436` vs `130/4,931`). Therefore, infant arterial immaturity is an **age-specific vulnerability amplifier**, not a necessary condition for aneurysm formation.

---

## 2. Genetic and Multi-Omic Limitations

5. **Sub-Genome-Wide Threshold and Population Bias for *SLAMF7* (`rs563781-C`, `KD-GEN-001`):**
   - The inverse-variance-weighted meta-analysis across Europe (`N = 8,456`) and JECS (`N = 61,862`) achieved `OR = 1.304, P = 1.84 × 10⁻⁷`, just short of the conventional `P < 5 × 10⁻⁸` genome-wide significance threshold.
   - GTEx v8 eQTL lookup is predominantly European-ancestry (`>85%` EUR); East Asian-specific regulatory effects near vascular genes (`BAMBI`, `NGFR`, `MEOX1`) cannot be ruled out using GTEx v8 alone.
   - JECS GWAS permutation tests across 26 arterial/two-arm loci were null (`emp P = 0.106–0.285`), meaning common germline variation does not broadly explain the developmental arterial gene set.

6. **Small Sample Size and Chemistry Sensitivity in Transcriptomic Comparisons (`KD-IMM-001`, `KD-IMM-002`, `KD-IMM-003`):**
   - *In vivo* Month-3 post-BCG *C. albicans* stimulation (`GSE124217`) comprises `5` adult donors, not infants.
   - Paired single-cell PBMC `CXCR3+` rebound (`GSE168732`) comprises `6` children before/after IVIG and `3` healthy controls.
   - Prep-matched poly(A) acute KD versus MIS-C (`GSE178491`) comprises only `10` KD and `10` MIS-C libraries; apparent `SMAD7` downregulation in `GSE254657` was traced to a `10x` v2/v3 chemistry mismatch rather than biology.
   - Whole-blood GEO series lacked `18/24` cohort-by-covariate metadata slots (`age`, `sex`, `IVIG status`, `day of illness`), and `25` acute `GSE63881` samples outside the `146`-sample published/GSE73463 title overlap all carried undocumented IVIG-resistant labels.

7. **Sequencing Depth, Pooling, and Timing Boundaries (`KD-SEQ-001`):**
   - Negative pathogen screening across 13 projects rules out high-prevalence persistent viruses in sampled acute compartments, not low-abundance transient infections cleared before fever days `4–10`, intracellular pathogens in unsampled lymphatics, or pooled fecal/nasopharyngeal rare signals (`PRJDB7117` pools preclude individual prevalence estimation; `PRJNA1370643` *n* = `5` KD has a 95% upper prevalence bound of `45.1%`).
   - Bulk FFPE coronary RNA-seq (`GSE64486`, `8` KD vs `7` controls) lacked public donor ages, preventing age-adjusted causal attribution of developmental transcripts in diseased arteries, and bulk developmental gene-set permutation was null (`P ≈ 0.16`, `6,435` permutations).

---

## 3. Human Heart Atlas Limitations (`KD-VASC-002`, `KD-VASC-003`)

8. **Diseased Pediatric Donors and Non-Epicardial Sampling (`Hill 2022`):**
   - All four postnatal infants (`2–8` months) in `Hill 2022` had congenital heart disease (`3` tetralogy of Fallot, `1` hypoplastic left heart syndrome), and tissue was ventricular myocardium rather than isolated epicardial coronary arteries paired with valve leaflets from healthy children.
   - In `Sim 2021`, the `4`-year-old normal child contributed only `59` VSMCs, requiring caution on exact pediatric percentages.
   - Elastic fiber pathway permutation reached significance in fetal-versus-adult normal hearts (`maxT P = 0.0245`) but **not** in the pediatric `Hill 2022` cohort (`nominal P = 0.815, maxT P = 1.0`), indicating that the pediatric signal is gene-specific (`ELN`, `FBLN5`, `SKIL`) rather than pathway-wide.
   - Transcript detection (`PROCR`, `NT5E`, `SMAD7`, `NLRC5`, `SOX17`, `MEOX1`) does not establish protein abundance, endothelial barrier integrity, or functional TGF-β/MHC-I signaling.

---

## 4. Prospective Studies Required to Settle Open Questions

| Open Question | Decisive Prospective Comparison |
|---|---|
| Does individual BCG timing alter KD onset or severity? | Birth-cohort or registry linkage with exact individual BCG dates, scar documentation, fever-day onset, diagnostic criteria count, and IVIG response. |
| Is the initiating exposure transient (hit-and-run) or multi-trigger? | Pre-illness longitudinal biospecimens and exposure diaries from large birth cohorts (e.g., JECS) comparing KD cases with matched household and community controls. |
| Is `KDpeptide3` / `KD7-1D3` recognition reproducible and pathogen-derived? | Blinded multi-center replication using illness-day-matched febrile controls, paired acute/convalescent IgA/IgG assays, complete per-child denominators, and quantitative `Kd` affinity measurements. |
| Does `SLAMF7 rs563781-C` replicate at genome-wide significance? | Large multi-ancestry East Asian + European KD GWAS meta-analysis with East Asian pediatric immune-cell eQTL colocalization. |
| Does infant coronary wall biology drive aneurysm susceptibility? | Age-matched healthy versus KD versus non-KD arteritis epicardial coronary artery spatial multi-omics and protein assays for `ELN`, `FBLN5`, `SMAD7`, `NLRC5`, `PROCR`, `SOX17`, and `MEOX1`. |
