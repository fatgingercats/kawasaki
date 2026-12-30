#!/usr/bin/env python3
"""
audit04_evidence_matrix.py — Section 5 Task 2:
Builds the complete Etiology Evidence Matrix (M1-M8B + host01-15 + audit04)
and runs the THREE mandatory sensitivity ablations:
  Ablation 1: Remove Rowley series (2008-2026)
  Ablation 2: Remove COVID-19 pre/post ecological observations
  Ablation 3: Remove BOTH Rowley series AND COVID-19 ecological observations
Outputs:
  - outputs/audit04_20261229/evidence_matrix.csv
  - outputs/audit04_20261229/ablation_summary.csv
"""
from pathlib import Path
import pandas as pd

OUT = Path("/Volumes/NVME/kawasaki/outputs/audit04_20261229")
OUT.mkdir(parents=True, exist_ok=True)

ROWS = [
    # 1. COVID-19 ecological drop & age shift
    {
        "evidence_id": "E01_COVID_AGE_SHIFT",
        "domain": "Epidemiology (COVID-19 Ecological)",
        "provenance": "Pre-Registered (M2) + Post-Hoc (audit03/host04)",
        "original_source": "JNSKD Waves 26-28 (2019-2024); Korean National Surveillance (Front Pediatr 2024, doi:10.3389/fped.2024.1307931)",
        "sample_reuse_group": "G_Epi_COVID_JP_KR",
        "denominator_and_window": "Japan 17,347 (2019) -> 11,173 (2020) -> 14,809 (2024); Korea 2019-2020; 47 prefectures 2003-2024 (1,034 pref-yrs)",
        "control_arm": "Pre-pandemic baselines (2019 single-year, 3y, 6y); non-shared-denominator placebo intervals",
        "supporting_evidence": "2020 drop replicated in JP (<1y -28.3% vs 1-4y -37.5%) and KR (-20.7% vs -50.4%); 2023-24 3-9y ratios 1.09-1.27x vs 2019",
        "counter_evidence": "Median 47-prefecture 2023-24 ratio vs 2018-19 is 1.002x (no universal overshoot); shared-trough rho=0.549 collapses to 0.048/-0.146 in non-shared controls; diagonal offset varies 19.5%-70.9% by baseline",
        "discriminative_status": "compatible_only",
        "supports_M1_single_agent": "compatible",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "weakly_conflicts_unless_mobility_covarying",
        "models_indistinguishable": "M1 (single dominant agent) vs M2 (multiple common infectious triggers) — NPIs suppressed ALL respiratory/enteric infections simultaneously",
        "decisive_falsifying_observation": "Birth-month x onset-month first-episode incidence with person-time denominators showing whether 2020 birth cohort had true deferred cumulative risk or permanent deficit",
        "ablation_tag": "COVID_ECOLOGICAL",
    },
    # 2. 47-prefecture x 19 IDWR pathogen TWFE
    {
        "evidence_id": "E02_IDWR_19PATHOGEN_TWFE",
        "domain": "Epidemiology (Surveillance Pathogens)",
        "provenance": "Pre-Registered (M2/M4)",
        "original_source": "JNSKD 47-prefecture annual KD rates x NIID IDWR 19 sentinel pathogens (2019-2024)",
        "sample_reuse_group": "G_Epi_COVID_JP_KR",
        "denominator_and_window": "47 prefectures x 6 years (2019-2024); 19 monitored pediatric pathogens",
        "control_arm": "Prefecture and year two-way fixed effects with prefecture-clustered SEs",
        "supporting_evidence": "None (0/19 TWFE FDR hits, min q=0.960; 0/18 rebound FDR hits)",
        "counter_evidence": "Annual prefecture aggregation has ecological attenuation; cannot exclude an unmonitored agent or multi-pathogen combination whose individual signals dilute",
        "discriminative_status": "discriminates_against_single_monitored_IDWR_agent",
        "supports_M1_single_agent": "compatible_only_if_unmonitored",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "compatible",
        "models_indistinguishable": "M1 (unmonitored novel agent) vs M2 (multiple triggers) vs M3 (non-infectious)",
        "decisive_falsifying_observation": "Weekly hospital-level individual PCR multiplex panels matched to KD onset dates across multiple seasons",
        "ablation_tag": "COVID_ECOLOGICAL",
    },
    # 3. 15-fold ancestry gap & Japanese regional/JECS GWAS
    {
        "evidence_id": "E03_GENETICS_JECS_ANCESTRY",
        "domain": "Host Genetics & Regional Ancestry",
        "provenance": "Pre-Registered (M1) + Post-Hoc (host05-09)",
        "original_source": "JECS Nature 2026 (N=61,862, 846 KD); GCST90013537; GCST90014243; Watanabe JAS (46 pref.); JNSKD 2003-2024; Holman Hawaii 2010",
        "sample_reuse_group": "G_Genetics_JECS_EUR",
        "denominator_and_window": "61,862 Japanese children (cum KD by age 4y, 7.90M QC SNPs); 46 prefectures x 22y; 6 established loci + ORAI1",
        "control_arm": "61,016 population controls; within-9-region HC3 + hospital response + TFR adjustment; LORO RMSE; BMD negative controls",
        "supporting_evidence": "JECS confirms BLK (5.14e-10) & CD40 (3.91e-8); JP<->EU shared ITPKC (Holm 3.55e-6); MHC-I/II suggestive peaks (p=3.0e-6) in JECS",
        "counter_evidence": "0 novel Japanese/Jomon major loci; JAS HC3 p=0.152 & resp+TFR RR=0.953/0.928 (null); Hokkaido rank 27/47 (RR=0.957); 6 GWAS loci explain 1.15x (max 4.07x) vs 15x Hawaii gap; MR 0/6; coloc 0/42",
        "discriminative_status": "compatible_only",
        "supports_M1_single_agent": "compatible",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "compatible",
        "models_indistinguishable": "M1 vs M2 vs M3 — strong host genetic susceptibility is compatible with single pathogen, multi-trigger, or host-driven threshold models",
        "decisive_falsifying_observation": "Large East Asian rare-variant WGS + HLA fine-mapping separating susceptibility from CAL severity and testing gene-by-environment interaction",
        "ablation_tag": "CORE_INDEPENDENT",
    },
    # 4. 25-year familial history & recurrence/IVIG resistance
    {
        "evidence_id": "E04_FAMILIAL_RECURRENCE_IVIG",
        "domain": "Clinical Epidemiology (Familial & Recurrence)",
        "provenance": "Post-Hoc (host10-12)",
        "original_source": "JNSKD Waves 16-28 (1999-2024); Beijing Children's Hospital 90 paired recurrent KD (PMC9091694); JAHA 2026 (n>43,000)",
        "sample_reuse_group": "G_Clinical_Recurrence",
        "denominator_and_window": "2,586 parental records (waves 17-27); 1,315 recurrent vs 28,520 first-episode (wave 28); 90 paired recurrent children",
        "control_arm": "Paternal vs maternal history; within-patient first vs recurrent episode (McNemar); non-recurrent KD",
        "supporting_evidence": "First-episode IVIG resistance predicts repeat resistance (RR=3.64, Fisher p=0.014; fragile: 5->4 gives p=0.073)",
        "counter_evidence": "Maternal share is 50.66% (48.71-52.60%, refuting wave-16 75.8% maternal bias); within-patient resistance escalation McNemar p=0.210 (null); wave-28 bounds cannot separate new recurrent CAL from prior residual lesions",
        "discriminative_status": "compatible_only",
        "supports_M1_single_agent": "compatible",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "compatible",
        "models_indistinguishable": "M1 vs M2 vs M3 — repeat IVIG refractoriness reflects stable host trait rather than proven antigen-specific immune memory",
        "decisive_falsifying_observation": "Longitudinal same-child pairing of first-episode convalescent vs pre-recurrence antigen-specific B/T memory clones aligned by fever day",
        "ablation_tag": "CORE_INDEPENDENT",
    },
    # 5. Multi-cohort blood transcriptomics (M3/host04/host12)
    {
        "evidence_id": "E05_BLOOD_TRANSCRIPTOMICS",
        "domain": "Host Blood Transcriptomics",
        "provenance": "Pre-Registered (M3) + Post-Hoc (host04/12)",
        "original_source": "46 GEO series (GSE255555, GSE73461, GSE68004, GSE63881, GSE73463, GSE178491, GSE345987)",
        "sample_reuse_group": "G_GEO_Blood_Note_GSE73463_Dup_GSE63881",
        "denominator_and_window": "Acute pre-/post-IVIG whole blood; GSE63881 n=171 acute (146 paper intersection + 25 extra GEO resistant-labeled)",
        "control_arm": "Viral/bacterial febrile controls; neutrophil/monocyte composition adjustment; paired sorted neutrophils",
        "supporting_evidence": "GSE63881 5-gene plasma-cell Age x CAL interaction (+0.278, q=0.0186; cell-adj q=0.075)",
        "counter_evidence": "IL-1 AUC 0.40-0.51 vs viral/bacterial infections; FcγR ratio attenuates 5/5 -> 0/5 FDR after myeloid adjustment; GSE73463 duplicates GSE63881 (cosine 0.959); 54-test cell-module min q=0.185",
        "discriminative_status": "compatible_only",
        "supports_M1_single_agent": "compatible",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "compatible",
        "models_indistinguishable": "M1 vs M2 vs M3 — bulk acute blood reflects shared innate/myeloid inflammatory response",
        "decisive_falsifying_observation": "Independent pre-IVIG cohort with exact age in months, illness day, and adjudicated CAL validating Age x plasma-cell score",
        "ablation_tag": "CORE_INDEPENDENT",
    },
    # 6. Original 10-project multi-tissue virome / HERV / superantigen / repertoire forensics (M5+M7)
    {
        "evidence_id": "E06_M5M7_10PROJECT_VIROME_HERV_REP",
        "domain": "Multi-Tissue Pathogen, HERV & Repertoire Forensics (M5/M7)",
        "provenance": "Post-Hoc Exploratory (M5/M7/host06)",
        "original_source": "10 projects (11 compartments): GSE178491, GSE64486, DRP006594, SRP229553, DRP000446, PRJDB7117/DRP004680 (NP+Stool), ERP189738, PRJNA1370643, SRP594059, GSE168732",
        "sample_reuse_group": "G_Seq_10Projects_PRJDB7117_Shared",
        "denominator_and_window": "Blood, serum/plasma, coronary FFPE, Day 2-6 throat, LN, viral-enriched NP pools, stool RNA+DNA & WGS (n=5 KD), bulk IGH, 8,356 scBCR PB (6 KD pairs)",
        "control_arm": "Same-prep febrile controls (GSE178491, ERP189738), respiratory/diarrheal pools (PRJDB7117), non-KD coronary (GSE64486), healthy controls",
        "supporting_evidence": "Positive controls detected in every compartment; falsified DRP006594 EIAV (1,666-bp pol plasmid), HERV-K18 vs febrile ctrl (p=0.52), SRP594059 index hopping, TRBJ2-1 germline motif",
        "counter_evidence": "0 FDR-significant known/PalmDB viruses, HERV loci (0/27,750), superantigens, TRBV skew (0/39), VDJdb-2026 viral TCRs (0/15), or shared expanded PB clones. Scope bounds: Day 5+ sampling misses cleared Day 1-3 agents; PRJNA1370643 n=5 DNA-only (~45.1% 95% upper bound); GSE168732 n=6 pairs cannot rule out 3D-structural convergence",
        "discriminative_status": "conflicts_with_persistent_high_prevalence_M1_in_sampled_compartments",
        "supports_M1_single_agent": "conflicts_if_persistent_detectable; compatible_only_if_hit_and_run_or_unsampled_niche",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "compatible",
        "models_indistinguishable": "M1 (Day 1-3 cleared/sequestered) vs M2 (heterogeneous triggers) vs M3 (non-infectious)",
        "decisive_falsifying_observation": "Day 1-3 pre-IVIG household-contact swabs, pre-onset JECS birth-cohort biobank sequencing, or paired Day 3 vs Day 30 IgA VirScan seroconversion",
        "ablation_tag": "CORE_INDEPENDENT",
    },
    # 7. NEW M8B — 3 additional untouched KD cohorts (CAGE, 2025 WBC, <24h Pre-IVIG scRNA)
    {
        "evidence_id": "E07_M8B_3NEW_COHORTS_VIROME",
        "domain": "Deep/Intracellular Virome Forensics — M8B (3 Untouched Cohorts)",
        "provenance": "Post-Hoc Exploratory (M8B, 2026-12-29)",
        "original_source": "PRJDB9066 (Japan 17-run 5'-cap CAGE-seq: KD pre/post-IVIG vs HC); PRJNA1338940 (2025 WBC RNA-seq: 14 completed runs Acute KD vs Febrile Ctrl); PRJNA826467/GSE200743 (<24h Pre-IVIG scRNA-seq R2: 5 completed runs)",
        "sample_reuse_group": "G_Seq_M8B_3NewProjects",
        "denominator_and_window": "36 completed runs across 3 untouched projects (5'-cap CAGE, deep paired WBC, <24h pre-IVIG polyA scRNA)",
        "control_arm": "Healthy controls (PRJDB9066); matched febrile controls (PRJNA1338940 & PRJNA826467)",
        "supporting_evidence": "Zero human viral pathogens, zero PalmDB RdRp, zero superantigens, and zero Rowley peptide motifs across all 3 cohorts (PRJDB9066 hits = 3 phiX174 spike-ins + 1 low-identity repetitive/herpes-like contig equally present in 14/14 KD and 3/3 HC, p=0.676)",
        "counter_evidence": "Equal-depth subsampling (0.5M-1.0M reads/run) and peripheral blood compartment still cannot detect a virus confined strictly to bronchial mucosa or cleared before admission; 6/20 PRJNA1338940 and 1/6 PRJNA826467 runs dropped on ENA streaming",
        "discriminative_status": "conflicts_with_intracellular_WBC_Trojan_horse_viremia",
        "supports_M1_single_agent": "conflicts_if_blood_cell_associated_viremia; compatible_only_if_cleared_or_nonblood_niche",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "compatible",
        "models_indistinguishable": "M1 (non-blood mucosal/cleared) vs M2 vs M3",
        "decisive_falsifying_observation": "Fresh-frozen acute KD bronchial epithelium or cervical lymph-node deep RNA-seq + paired IgA seroconversion",
        "ablation_tag": "CORE_INDEPENDENT",
    },
    # 8. Published Rowley Shared-Epitope & Bronchial ICI series (2008-2026) + VirScan comparator
    {
        "evidence_id": "E08_ROWLEY_SHARED_EPITOPE_ICI",
        "domain": "Shared-Epitope Plasmablast & Autopsy ICI Literature",
        "provenance": "External Comparator + Post-Hoc Audit (host13-15/audit04)",
        "original_source": "Rowley 2008 (PMC2216059), 2020 (PMC7296860), 2023 (PMC10428203), 2025 (PMC12822914), Du/Rowley 2026 (PMID:43109897); Quiat 2020 VirScan (PMC8171798)",
        "sample_reuse_group": "G_Rowley_SingleCenter_Reused_KD1_12",
        "denominator_and_window": "Living KD1-KD12 exact reuse (all post-IVIG d8-24, 8/12 CAA) + 5 new 2026 composite OR; fatal lungs 20/20 vs 1/20 (+10 new 2026, no new ctrl); 0/11 coronary IHC; VirScan 37 vs 37",
        "control_arm": "2020 serum WB (1/9 FC, 0/17 IC; Holm p=0.163 late vs FC/early); 2025 autopsy infant ctrl (1/20); no febrile-ctrl PB mAb arm",
        "supporting_evidence": "Within originating lab, KD7-1D3 stains 20/20 fatal KD lungs vs 1/20 infant controls (p=3.05e-10) and mAbs from 12/12 living KD patients bind synthetic KDpeptide3",
        "counter_evidence": "Exact cohort reuse KD1-KD12; targeted IGHV3-74 pre-selection; PoW-gated per-patient negative mAb denominators (Fréchet random-draw bounds: 2020 KDpep1 [2.6%,27.3%], 2025 KDpep3 [51.8%,93.0%]); 2026 composite peptide [12-17/17]; 0 paired same-assay sera; 0/11 coronary staining; 0 external lab replication; 0 Kd/ΔΔG labels; natural antigen identity unproven (host mimicry unexcluded)",
        "discriminative_status": "weakly_favors_M1_only_if_externally_replicated_as_foreign_antigen",
        "supports_M1_single_agent": "weak_single_lab_support_pending_external_replication",
        "supports_M2_multi_trigger": "compatible_if_host_mimic_or_preselection_artifact",
        "supports_M3_noninf_host": "compatible_if_host_autoantigen_or_stress_body",
        "models_indistinguishable": "M1 (single foreign agent) vs M2/M3 (shared disease-induced host/stress epitope) until natural antigen is cloned & externally replicated",
        "decisive_falsifying_observation": "Blinded independent multi-center replication of KDpeptide3 & KD7-1D3 in fever-day-matched febrile controls with full per-patient tested denominators and paired same-assay seroconversion",
        "ablation_tag": "ROWLEY_SERIES",
    },
    # 9. Coronary-vs-Valve Age Paradox (Waves 26-28 + Wave 28 5-age-bin profile)
    {
        "evidence_id": "E09_CORONARY_VS_VALVE_PARADOX",
        "domain": "Organ-Specific Vulnerability (Coronary vs Valve)",
        "provenance": "Post-Hoc Exploratory (host04/05/audit04)",
        "original_source": "JNSKD Waves 26 (2019-20), 27 (2021-22), 28 (2023-24, n=29,841)",
        "sample_reuse_group": "G_JNSKD_Cardiac_Outcomes",
        "denominator_and_window": "Registered KD cases across 3 consecutive waves (non-unifiable age cutoffs: <2 vs >=2 in W26-27; 5 age bins 0y/1-2y/3-4y/5-9y/>=10y in W28)",
        "control_arm": "Same-heart acute valvular lesions; fractional/integer partial-identification bounds for missingness, atypical diagnosis, and presentation day",
        "supporting_evidence": "Small-aneurysm-to-valve age ratio 1.378 (W26), 1.959 (W27), 2.408 (W28, missing floor 1.643; <1y vs >=1y ALL = 2.450; 0-2y vs >=3y = 1.581). 0y has 9.84x CAL/valve ratio despite earliest presentation (73.6% <=d4) and lowest valve rate (1.22%)",
        "counter_evidence": ">=10y adolescents form a distinct late-presenting giant-aneurysm counterexample (1.40% giant vs 0.20% in 0y; 2.30% valve); restricting W28 to typical + <=d7 drops worst-case floor below 1 (0.559 CAL; 0.346 cor/valve); cannot separate coronary from other medium arteries",
        "discriminative_status": "discriminates_organ_vulnerability_from_susceptibility_NOT_pathogen_count",
        "supports_M1_single_agent": "compatible",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "compatible",
        "models_indistinguishable": "M1 vs M2 vs M3 (answers WHO gets CAL among cases, not how many triggers cause KD)",
        "decisive_falsifying_observation": "Individual-level longitudinal Z-score transition table stratified by month of age, illness day, clinical type, and echo frequency",
        "ablation_tag": "CORE_INDEPENDENT",
    },
    # 10. Five Human Heart Atlases + M8A Airway & Pediatric Lung Atlases
    {
        "evidence_id": "E10_HEART_AND_LUNG_DEV_ATLASES",
        "domain": "Developmental Vascular & Airway Niche (M6 + M8A)",
        "provenance": "Post-Hoc Exploratory (M6/host06/M8A/audit04)",
        "original_source": "5 Heart Atlases (Hill 2022, Normal Fetal/Adult, Sim 2021, Valve/OFT, Spatial RCA; 43 donors, 0 shared IDs) + 4 Airway/Lung Atlases (Madissoon, LungMAP 31w/3y/31y, Nasal/Bronchial)",
        "sample_reuse_group": "G_Human_Organ_Atlases_9Datasets",
        "denominator_and_window": "Donor-level pseudobulk; 0 healthy postnatal <1y heart donors exist publicly (Hill <1y n=4 all CHD); LungMAP has healthy postnatal 3y vs 31y",
        "control_arm": "Within-cell-type age contrasts (VSMC_only) separated from VSMC-Endo; 0% CHD fetal/adult replication; paired within-donor bronchus vs trachea",
        "supporting_evidence": "Within-cell-type VSMC_only replicates ELN (Hill +3.33 p=0.0075; Normal +3.81 p=0.0004), SKIL, and NGFR/p75NTR (Hill +2.24 p=0.0163; Normal +1.41 p=0.0095; Sim 4.20->3.32->1.64). Healthy 3y vs 31y LungMAP shows lower MHC-I/II master switches NLRC5 (ciliated p=0.0193, macrophage p=0.0098) & CIITA (ciliated p=0.0438, vascular_EC p=0.0170)",
        "counter_evidence": "Postnatal <1y heart effect excluding CHD is UNESTIMABLE (0 healthy <1y donors); unbiased genome-wide Bronchus Ciliated x Infant Heart VSMC-Endo intersection = 0 genes (falsifies naive unique shared surface receptor); NOX4/NGF/NTF3/NTRK2 fail healthy VSMC_only; PROCR/NT5E/PSMB9 0/4 infant VSMC could reflect low cell-count dropout; myocardial VSMC != epicardial coronary artery",
        "discriminative_status": "compatible_only_mechanistic_candidate",
        "supports_M1_single_agent": "compatible",
        "supports_M2_multi_trigger": "compatible",
        "supports_M3_noninf_host": "compatible",
        "models_indistinguishable": "M1 vs M2 vs M3 (provides host developmental & antigen-presentation maturation substrate, not proof of pathogen count or immune privilege)",
        "decisive_falsifying_observation": "Healthy <1y human epicardial coronary vs aorta/pulmonary artery paired snRNA-seq + protein immunostaining for ELN, NGFR, PROCR, NLRC5",
        "ablation_tag": "CORE_INDEPENDENT",
    },
]

df = pd.DataFrame(ROWS)
df.to_csv(OUT / "evidence_matrix.csv", index=False)

# Run the THREE mandatory ablations (Section 5 Task 2)
ablations = [
    {
        "ablation": "0_FULL_EVIDENCE_SET",
        "removed": "None (all 10 evidence rows retained)",
        "n_rows_remaining": len(df),
        "single_agent_M1_priority": "NOT_ESTABLISHED_OVER_M2 (tie / parallel retention with M2 & M3)",
        "reasoning": "Only E08 (Rowley single-lab ICI/peptide) leans toward M1, and E08 is severely bounded by cohort reuse, IGHV3-74 pre-selection, missing negative denominators, 0 external replication, and unproven foreign origin. E01/E02 support transmissible exposure equally well under M1 or M2. E06/E07 conflict with persistent detectable M1 in 13 sequencing projects.",
    },
    {
        "ablation": "1_REMOVE_ROWLEY_SERIES",
        "removed": "E08_ROWLEY_SHARED_EPITOPE_ICI",
        "n_rows_remaining": int((df["ablation_tag"] != "ROWLEY_SERIES").sum()),
        "single_agent_M1_priority": "ZERO_INDEPENDENT_PRIORITY_OVER_M2",
        "reasoning": "Without Rowley 2008-2026, ZERO lines of evidence favor a single pathogen (M1) over multiple common triggers (M2). COVID-19 drops (E01), 0/19 IDWR TWFE (E02), genetics (E03), recurrence (E04), blood omics (E05), 13-project sequencing nulls (E06-E07), coronary paradox (E09), and developmental atlases (E10) are all equally or more parsimoniously explained by M2.",
    },
    {
        "ablation": "2_REMOVE_COVID_ECOLOGICAL",
        "removed": "E01_COVID_AGE_SHIFT + E02_IDWR_19PATHOGEN_TWFE",
        "n_rows_remaining": int((df["ablation_tag"] != "COVID_ECOLOGICAL").sum()),
        "single_agent_M1_priority": "DEPENDS_SOLELY_ON_UNREPLICATED_SINGLE_LAB_E08",
        "reasoning": "Without COVID-19 ecological evidence, infectious transmissibility loses its strongest modern natural experiment; M1 rests exclusively on unreplicated single-center E08 against 13 negative sequencing projects (E06-E07) and strong host genetic/developmental signals (E03, E09, E10) compatible with M2 and M3.",
    },
    {
        "ablation": "3_REMOVE_BOTH_ROWLEY_AND_COVID",
        "removed": "E08_ROWLEY_SHARED_EPITOPE_ICI + E01_COVID_AGE_SHIFT + E02_IDWR_19PATHOGEN_TWFE",
        "n_rows_remaining": int((~df["ablation_tag"].isin(["ROWLEY_SERIES", "COVID_ECOLOGICAL"])).sum()),
        "single_agent_M1_priority": "NO_PRIORITY_AT_ALL (M1, M2, M3 strictly indistinguishable; M2/M3 equally or better aligned with negative virome screens)",
        "reasoning": "Removing both Rowley and COVID-19 ecological series leaves genetics (E03), clinical recurrence (E04), blood omics (E05), 13 negative sequencing projects (E06-E07), coronary-vs-valve anatomy (E09), and heart/lung developmental atlases (E10). None of these provides any positive discriminative support for M1 over M2 or M3; all three models must be retained in parallel without calibrated probabilities.",
    },
]
adf = pd.DataFrame(ablations)
adf.to_csv(OUT / "ablation_summary.csv", index=False)
print("Saved evidence_matrix.csv (10 rows) and ablation_summary.csv (4 rows) to", OUT)
print(adf[["ablation", "n_rows_remaining", "single_agent_M1_priority"]].to_string(index=False))
