#!/usr/bin/env python3
"""
audit04_compute.py — Independent Section 5 Computational Audit (Tasks 3 & 4)
Outputs written strictly to /Volumes/NVME/kawasaki/outputs/audit04_20261229/
without modifying any prior outputs or original manuscript.
"""
import json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, fisher_exact
from scipy.optimize import minimize

ROOT = Path("/Volumes/NVME/kawasaki")
OUT = ROOT / "outputs/audit04_20261229"
OUT.mkdir(parents=True, exist_ok=True)
M6 = ROOT / "outputs/m6_heart"
M8A = ROOT / "outputs/m8_niche/m8a_out"
H4 = ROOT / "outputs/host04"
H15 = ROOT / "outputs/host15"


def clopper_pearson(k, n, alpha=0.05):
    from scipy.stats import beta as beta_dist
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1 - alpha / 2, k + 1, n - k))
    return round(lo, 4), round(hi, 4)


def exact_frechet_random_draw_bounds(pos_counts, total_tested):
    """
    Exact mathematical bounds for mean_i(k_i / n_i) across M patients given:
      - known per-patient positives k_i (len M)
      - known cohort total tested antibodies N = total_tested
      - integer n_i >= max(1, k_i) and sum(n_i) = N
    Zero imputation of missing denominators as negative!
    Exact greedy algorithm works because f_i(n) = k_i / n is strictly convex and decreasing in n:
      - To MAXIMIZE sum(k_i / n_i): keep n_i = max(1, k_i) for all patients with k_i > 0
        and dump ALL leftover slack (N - sum(max(1, k_i))) onto a patient with k_i == 0
        (or if all k_i > 0, onto the patient with the SMALLEST k_i, since dumping onto one
        convex term loses less than spreading!).
      - To MINIMIZE sum(k_i / n_i): greedily increment n_i by +1 for whichever patient gives
        the LARGEST marginal drop k_i/n_i - k_i/(n_i+1) at each step (exact for separable convex!).
    """
    M = len(pos_counts)
    base = [max(1, k) for k in pos_counts]
    slack = total_tested - sum(base)
    if slack < 0:
        return np.nan, np.nan

    # Exact MIN via greedy steepest descent (exact because k_i/n is convex on integers!)
    n_min = list(base)
    for _ in range(slack):
        best_j = max(range(M), key=lambda j: pos_counts[j] / n_min[j] - pos_counts[j] / (n_min[j] + 1))
        n_min[best_j] += 1
    min_mean = float(np.mean([pos_counts[j] / n_min[j] for j in range(M)]))

    # Exact MAX: convexity guarantees optimum puts ALL slack on ONE index! Check all M choices.
    best_max = -1.0
    n_max = None
    for j in range(M):
        cand = list(base)
        cand[j] += slack
        val = float(np.mean([pos_counts[i] / cand[i] for i in range(M)]))
        if val > best_max:
            best_max = val
            n_max = cand
    return round(min_mean, 4), round(best_max, 4), n_min, n_max


def run_shared_epitope_audit():
    """Section 5 Task 3: Separate supp availability vs author reporting + exact identifiable bounds."""
    ov = pd.read_csv(H15 / "overlap.csv")
    ov.to_csv(OUT / "cohort_overlap.csv", index=False)

    # Exact mathematical bounds for per-patient random-draw single-antibody positivity
    # 2020 PMC7296860: N=60 mAbs tested across 11 patients (KD1-KD11)
    # Strong IHC positives per patient (from PMC7296860 Table 1): [1,0,0,1,0,2,2,0,1,0,3] -> sum=10
    # KDpeptide1 ELISA positives per patient: [0,0,0,1,0,2,0,2,0,0,0] -> sum=5
    # 2025 PMC12822914: N=58 total mAbs tested across 12 patients (KD1-KD12)
    # All IHC positives per patient (from PMC12822914 Table 1): [4,1,1,1,2,4,3,1,6,2,9,2] -> sum=36
    # All KDpeptide3 positives per patient (from PMC12822914 Table 1): [3,1,1,1,2,3,4,4,2,4,2,5] -> sum=32
    # Wait: verify sum(pos_mAb_2025_KDpep3) vs total tested in 2025!
    living = ov[ov["entity_type"] == "living_pb_patient"]
    k_2020_ihc_strong = [int(x) for x in pd.to_numeric(living["pos_mAb_2020_IHC_strong"], errors="coerce").dropna()]
    k_2020_pep1 = [int(x) for x in pd.to_numeric(living["pos_mAb_2020_KDpep1"], errors="coerce").dropna()]
    k_2025_ihc = [int(x) for x in pd.to_numeric(living["pos_mAb_2025_IHC_all"], errors="coerce").dropna()]
    k_2025_pep3 = [int(x) for x in pd.to_numeric(living["pos_mAb_2025_KDpep3"], errors="coerce").dropna()]

    bounds_rows = []
    specs = [
        ("Rowley_2020_PMC7296860", "KD1-KD11 (n=11)", "IHC_strong_ICI", 60, k_2020_ihc_strong,
         "PoW_gated_at_PMC (S2/S3 PDFs); EuropePMC_timeout", "referred_to_supp_not_in_main_tables"),
        ("Rowley_2020_PMC7296860", "KD1-KD11 (n=11)", "KDpeptide1_ELISA", 60, k_2020_pep1,
         "PoW_gated_at_PMC (S2/S3 PDFs); EuropePMC_timeout", "referred_to_supp_not_in_main_tables"),
        ("Rowley_2025_PMC12822914", "KD1-KD12 (n=12, exact reuse)", "IHC_all_ICI", 58, k_2025_ihc,
         "PoW_gated_at_PMC (supp_tables.docx); EuropePMC_timeout", "referred_to_supp_not_in_main_tables"),
        ("Rowley_2025_PMC12822914", "KD1-KD12 (n=12, exact reuse)", "KDpeptide3_ELISA_all_tested", 58, k_2025_pep3,
         "PoW_gated_at_PMC (supp_tables.docx); EuropePMC_timeout", "referred_to_supp_not_in_main_tables"),
    ]
    for study, cohort, assay, n_tot, k_list, supp_stat, auth_stat in specs:
        mn, mx, n_min_alloc, n_max_alloc = exact_frechet_random_draw_bounds(k_list, n_tot)
        pat_pos = sum(1 for k in k_list if k > 0)
        bounds_rows.append({
            "study": study, "cohort": cohort, "assay": assay,
            "n_patients": len(k_list), "patients_at_least_1_pos": pat_pos,
            "patient_level_rate": round(pat_pos / len(k_list), 4),
            "pooled_pos_mAbs": sum(k_list), "cohort_total_tested_mAbs": n_tot,
            "pooled_mAb_rate": round(sum(k_list) / n_tot, 4),
            "identifiable_random_draw_min": mn,
            "identifiable_random_draw_max": mx,
            "supp_file_availability": supp_stat,
            "author_reporting_status": auth_stat,
            "note": "Exact Fréchet bounds on mean_i(k_i/n_i) given sum(n_i)=N_total and n_i>=max(1,k_i); zero missing denominators imputed."
        })

    # Add 2026 composite endpoint & 2020 serum WB identifiable bounds
    bounds_rows.append({
        "study": "Du_Rowley_2026_PMID43109897", "cohort": "Cumulative KD1-KD17 (12 reused + 5 new)", "assay": "KDpeptide3_living_PB",
        "n_patients": 17, "patients_at_least_1_pos": np.nan, "patient_level_rate": np.nan,
        "pooled_pos_mAbs": np.nan, "cohort_total_tested_mAbs": np.nan, "pooled_mAb_rate": np.nan,
        "identifiable_random_draw_min": round(12 / 17, 4), "identifiable_random_draw_max": round(17 / 17, 4),
        "supp_file_availability": "abstract_only_no_fulltext_yet",
        "author_reporting_status": "composite_OR_endpoint_only (ICI or peptide or both)",
        "note": "Patient-level cumulative peptide positivity bounded [12/17=70.6%, 17/17=100.0%]; 47=30 fatal+17 living cannot be pooled."
    })
    bounds_rows.append({
        "study": "Rowley_2020_PMC7296860", "cohort": "Pre-IVIG Serum WB (late d8-28 vs early d4-5 vs FC vs IC)", "assay": "GST_3X_KDpep1_Serum_IgG_WB",
        "n_patients": 45, "patients_at_least_1_pos": np.nan, "patient_level_rate": np.nan,
        "pooled_pos_mAbs": np.nan, "cohort_total_tested_mAbs": np.nan, "pooled_mAb_rate": np.nan,
        "identifiable_random_draw_min": np.nan, "identifiable_random_draw_max": np.nan,
        "supp_file_availability": "PoW_gated_at_PMC (S5/S6 PDFs)",
        "author_reporting_status": "per_patient_FC_fever_days_and_GST_exclusion_N_referred_to_supp",
        "note": "Late 5/8 vs early 1/11 (Holm p=0.163), vs FC 1/9 (Holm p=0.163), vs IC 0/17 (Holm p=0.00527); 0 overlapping fever days; 0 paired same-assay sera."
    })

    bdf = pd.DataFrame(bounds_rows)
    bdf.to_csv(OUT / "shared_epitope_bounds.csv", index=False)
    print("\n=== TASK 3: SHARED-EPITOPE EXACT IDENTIFIABILITY BOUNDS ===")
    print(bdf[["study", "assay", "patient_level_rate", "pooled_mAb_rate", "identifiable_random_draw_min", "identifiable_random_draw_max", "supp_file_availability"]].to_string(index=False))


def run_coronary_survey_audit():
    """Section 5 Task 4A: Check age-cutoff unification across waves 26-28 + Wave 28 5-age-bin U-shaped profile."""
    # Exact transcribed counts from official Wave 28 Table 28 (n=29,603) and Table 31 (n=29,704)
    w28_age = [
        {"age_bin": "0y (<1y)",   "n_cal": 4909,  "small": 472, "medium": 106, "giant": 10, "unk_cal": 1, "any_cal": 589,  "n_val": 4919,  "valve": 60,  "stenosis": 6, "mi": 0},
        {"age_bin": "1-2y",       "n_cal": 12369, "small": 633, "medium": 82,  "giant": 8,  "unk_cal": 5, "any_cal": 728,  "n_val": 12414, "valve": 179, "stenosis": 4, "mi": 0},
        {"age_bin": "3-4y",       "n_cal": 7270,  "small": 347, "medium": 50,  "giant": 10, "unk_cal": 0, "any_cal": 407,  "n_val": 7296,  "valve": 121, "stenosis": 3, "mi": 1},
        {"age_bin": "5-9y",       "n_cal": 4625,  "small": 251, "medium": 71,  "giant": 8,  "unk_cal": 0, "any_cal": 330,  "n_val": 4641,  "valve": 78,  "stenosis": 2, "mi": 1},
        {"age_bin": ">=10y",      "n_cal": 430,   "small": 13,  "medium": 15,  "giant": 6,  "unk_cal": 0, "any_cal": 34,   "n_val": 434,   "valve": 10,  "stenosis": 0, "mi": 0},
    ]
    df28 = pd.DataFrame(w28_age)
    for col in ["small", "medium", "giant", "any_cal"]:
        df28[f"{col}_pct"] = (100 * df28[col] / df28["n_cal"]).round(2)
    df28["med_plus_pct"] = (100 * (df28["medium"] + df28["giant"]) / df28["n_cal"]).round(2)
    df28["valve_pct"] = (100 * df28["valve"] / df28["n_val"]).round(2)
    df28["cal_to_valve_ratio"] = ((df28["any_cal"] / df28["n_cal"]) / (df28["valve"] / df28["n_val"])).round(2)
    df28["small_to_valve_ratio"] = ((df28["small"] / df28["n_cal"]) / (df28["valve"] / df28["n_val"])).round(2)
    df28.to_csv(OUT / "wave28_5age_bin_profile.csv", index=False)

    # Alternative age-cutoff sensitivity in Wave 28: (<1y vs 1-4y), (<1y vs >=1y ALL), (0-2y vs >=3y)
    alt_rows = []
    for label, idx_y, idx_o in [
        ("Wave28: <1y vs 1-4y (primary)", [0], [1, 2]),
        ("Wave28: <1y vs >=1y (ALL older)", [0], [1, 2, 3, 4]),
        ("Wave28: 0-2y vs >=3y (nearest to <2 vs >=2)", [0, 1], [2, 3, 4]),
    ]:
        ny_c = df28.iloc[idx_y]["n_cal"].sum(); no_c = df28.iloc[idx_o]["n_cal"].sum()
        ny_v = df28.iloc[idx_y]["n_val"].sum(); no_v = df28.iloc[idx_o]["n_val"].sum()
        vy = df28.iloc[idx_y]["valve"].sum(); vo = df28.iloc[idx_o]["valve"].sum()
        rr_v = (vy / ny_v) / (vo / no_v)
        for ep in ["small", "medium_plus", "giant", "any_cal"]:
            if ep == "medium_plus":
                cy = (df28.iloc[idx_y]["medium"] + df28.iloc[idx_y]["giant"]).sum()
                co = (df28.iloc[idx_o]["medium"] + df28.iloc[idx_o]["giant"]).sum()
            else:
                cy = df28.iloc[idx_y][ep].sum(); co = df28.iloc[idx_o][ep].sum()
            rr_c = (cy / ny_c) / (co / no_c)
            ror = rr_c / rr_v
            # Conservative zero-overlap SE on log(C0/V0) - log(C1/V1)
            se = math.sqrt(1/cy + 1/vy + 1/co + 1/vo)
            lo95 = math.exp(math.log(ror) - 1.96 * se)
            hi95 = math.exp(math.log(ror) + 1.96 * se)
            alt_rows.append({
                "contrast": label, "endpoint": ep,
                "young_c": int(cy), "young_n": int(ny_c), "old_c": int(co), "old_n": int(no_c),
                "rr_coronary": round(rr_c, 3), "rr_valve": round(rr_v, 3),
                "ratio_cor_over_valve": round(ror, 3), "ci95_low_cons": round(lo95, 3), "ci95_high_cons": round(hi95, 3),
            })
    adf = pd.DataFrame(alt_rows)
    adf.to_csv(OUT / "coronary_survey_audit.csv", index=False)
    print("\n=== TASK 4A: WAVE 28 5-AGE-BIN PROFILE (NOTE >=10y COUNTEREXAMPLE!) ===")
    print(df28[["age_bin", "n_cal", "small_pct", "medium_pct", "giant_pct", "any_cal_pct", "valve_pct", "cal_to_valve_ratio"]].to_string(index=False))
    print("\n=== WAVE 28 ALTERNATIVE AGE-CUTOFF SENSITIVITY ===")
    print(adf.to_string(index=False))


def run_heart_atlas_donor_audit():
    """Section 5 Task 4B: Full donor roster across 5 heart atlases, overlap check, leave-one-cohort-out & exclude-CHD audit."""
    hm = pd.read_csv(M6 / "hill2022_meta.csv")
    fm = pd.read_csv(M6 / "fetal_adult_normal_meta.csv")
    sm = pd.read_csv(M6 / "sim2021_normal_meta.csv")
    vm = pd.read_csv(M6 / "valve_oft_meta.csv")

    donor_rows = []
    # Hill 2022
    for did, grp in hm.groupby("donor_id"):
        r0 = grp.iloc[0]
        cm = dict(zip(grp["comp"], grp["n_cells"]))
        donor_rows.append({
            "atlas": "Hill_2022_pediatric_heart", "donor_id": str(did),
            "age_desc": f"{r0['age_yr']:.2f}y ({r0['age_bin']})", "is_postnatal_infant_lt1y": (r0["age_bin"] == "infant_<1y"),
            "is_chd_or_diseased": True, "disease_background": str(r0["disease"]),
            "tissue_origin": "myocardium_ventricle_chd_surgery (NOT isolated epicardial RCA)",
            "n_VSMC": int(cm.get("vascular associated smooth muscle cell", 0)),
            "n_Endo": int(cm.get("endocardial cell", 0)),
            "n_ArtEC": int(cm.get("arterial_EC_sub", 0)),
            "n_EC_all": int(cm.get("all_vascular_EC", 0)),
            "n_Fib": int(cm.get("fibroblast of cardiac tissue", 0)),
        })
    # Integrated Fetal/Adult Normal
    for did, grp in fm.groupby("donor_id"):
        r0 = grp.iloc[0]
        cm = dict(zip(grp["comp"], grp["n_cells"]))
        donor_rows.append({
            "atlas": "Integrated_Fetal_Adult_Normal", "donor_id": str(did),
            "age_desc": str(r0["age_bin"]), "is_postnatal_infant_lt1y": False,
            "is_chd_or_diseased": False, "disease_background": "healthy_normal",
            "tissue_origin": "normal_whole_heart_or_myocardium (NOT isolated epicardial RCA)",
            "n_VSMC": int(cm.get("VSMC", 0)),
            "n_Endo": int(cm.get("endocardial_EC", 0)),
            "n_ArtEC": int(cm.get("arterial_EC", 0)),
            "n_EC_all": int(cm.get("arterial_EC", 0) + cm.get("capillary_EC", 0) + cm.get("venous_EC", 0)),
            "n_Fib": 0,
        })
    # Sim 2021 Normal
    for did, grp in sm.groupby("donor_id"):
        r0 = grp.iloc[0]
        cm = dict(zip(grp["cell_type"], grp["n_cells"]))
        donor_rows.append({
            "atlas": "Sim_2021_Normal_Maturation", "donor_id": str(did),
            "age_desc": f"{r0['age_yr']:.2f}y ({r0['age_bin']})", "is_postnatal_infant_lt1y": False,
            "is_chd_or_diseased": False, "disease_background": "healthy_normal",
            "tissue_origin": "normal_left_ventricle_myocardium (no endocardial compartment)",
            "n_VSMC": int(cm.get("smooth muscle cell", 0)),
            "n_Endo": 0, "n_ArtEC": 0, "n_EC_all": int(cm.get("endothelial cell", 0)),
            "n_Fib": int(cm.get("fibroblast", 0)),
        })
    # Valve/OFT Normal
    for did, grp in vm.groupby("donor_id"):
        r0 = grp.iloc[0]
        cm = dict(zip(grp["cell_type"], grp["n_cells"]))
        donor_rows.append({
            "atlas": "Valve_OFT_Normal", "donor_id": str(did),
            "age_desc": str(r0["age_bin"]), "is_postnatal_infant_lt1y": False,
            "is_chd_or_diseased": False, "disease_background": "healthy_normal",
            "tissue_origin": "fetal_OFT_or_adult_aortic_valve (NOT coronary VSMC)",
            "n_VSMC": 0, "n_Endo": int(cm.get("endothelial cell", 0)), "n_ArtEC": 0,
            "n_EC_all": int(cm.get("endothelial cell", 0)), "n_Fib": int(cm.get("valve interstitial cell", 0)),
        })
    # Spatial RCA
    donor_rows.append({
        "atlas": "Spatial_RCA_Adult", "donor_id": "Spatial_RCA_pooled_adult",
        "age_desc": "adult", "is_postnatal_infant_lt1y": False,
        "is_chd_or_diseased": False, "disease_background": "adult_donor_RCA",
        "tissue_origin": "epicardial_right_coronary_artery_spatial_spots (12,744 spots; NO infant RCA)",
        "n_VSMC": -1, "n_Endo": 0, "n_ArtEC": -1, "n_EC_all": -1, "n_Fib": -1,
    })

    ddf = pd.DataFrame(donor_rows)
    # Verify donor_id uniqueness across atlases
    id_counts = ddf.groupby("donor_id")["atlas"].nunique()
    shared_ids = id_counts[id_counts > 1].index.tolist()
    ddf["shared_donor_across_atlases"] = ddf["donor_id"].isin(shared_ids)
    ddf.to_csv(OUT / "heart_atlas_donor_audit.csv", index=False)

    # Sensitivity audit: within-cell-type age diff vs cross-cell-type interaction,
    # + drop Hill (exclude ALL CHD!) + drop Normal + drop Sim2021
    pb_h = pd.read_csv(M6 / "hill2022_pseudobulk.csv.gz", index_col=0)
    pb_f = pd.read_csv(M6 / "fetal_adult_normal_pseudobulk.csv.gz", index_col=0)
    pb_s = pd.read_csv(M6 / "sim2021_normal_pseudobulk.csv.gz", index_col=0)

    cand_genes = ["ELN", "FBLN5", "SKIL", "PROCR", "NT5E", "NOX4", "NGFR", "NGF", "NTF3", "NTRK2", "PSMB9", "ISG15", "MX1", "NLRC5", "CIITA"]
    sens_rows = []
    # Hill paired donors (have both VSMC and endocardial)
    h_v = hm[hm["comp"] == "vascular associated smooth muscle cell"].set_index("donor_id")
    h_e = hm[hm["comp"] == "endocardial cell"].set_index("donor_id")
    h_inf = sorted(set(h_v[h_v["age_bin"] == "infant_<1y"].index) & set(h_e.index))
    h_chd = sorted(set(h_v[h_v["age_bin"] == "child_3_17y"].index) & set(h_e.index))

    f_v = fm[fm["comp"] == "VSMC"].set_index("donor_id")
    f_e = fm[fm["comp"] == "endocardial_EC"].set_index("donor_id")
    f_dev = sorted(set(f_v[f_v["age_bin"] == "developing_normal"].index) & set(f_e.index))
    f_adu = sorted(set(f_v[f_v["age_bin"] == "adult_normal"].index) & set(f_e.index))

    s_v = sm[sm["cell_type"] == "smooth muscle cell"]
    s_fet = s_v[s_v["age_bin"] == "fetal"]["_grp"].tolist()
    s_chi = s_v[s_v["age_bin"] == "child_4_14y"]["_grp"].tolist()
    s_adu = s_v[s_v["age_bin"] == "adult"]["_grp"].tolist()

    for g in cand_genes:
        row = {"gene": g}
        if g in pb_h.index:
            hv_i = pb_h.loc[g, [f"{d}|vascular associated smooth muscle cell" for d in h_inf]].values
            hv_c = pb_h.loc[g, [f"{d}|vascular associated smooth muscle cell" for d in h_chd]].values
            he_i = pb_h.loc[g, [f"{d}|endocardial cell" for d in h_inf]].values
            he_c = pb_h.loc[g, [f"{d}|endocardial cell" for d in h_chd]].values
            row["hill_VSMC_only_diff"] = round(float(hv_i.mean() - hv_c.mean()), 2)
            row["hill_VSMC_only_p"] = round(float(ttest_ind(hv_i, hv_c, equal_var=False).pvalue), 4)
            row["hill_Endo_only_diff"] = round(float(he_i.mean() - he_c.mean()), 2)
            row["hill_interaction_diff"] = round(float((hv_i - he_i).mean() - (hv_c - he_c).mean()), 2)
            row["hill_inf_VSMC_nz"] = f"{int((hv_i > 0).sum())}/{len(hv_i)}"
            row["hill_chd_VSMC_nz"] = f"{int((hv_c > 0).sum())}/{len(hv_c)}"
        if g in pb_f.index:
            fv_d = pb_f.loc[g, [f"{d}|VSMC" for d in f_dev]].values
            fv_a = pb_f.loc[g, [f"{d}|VSMC" for d in f_adu]].values
            fe_d = pb_f.loc[g, [f"{d}|endocardial_EC" for d in f_dev]].values
            fe_a = pb_f.loc[g, [f"{d}|endocardial_EC" for d in f_adu]].values
            row["norm_VSMC_only_diff"] = round(float(fv_d.mean() - fv_a.mean()), 2)
            row["norm_VSMC_only_p"] = round(float(ttest_ind(fv_d, fv_a, equal_var=False).pvalue), 4)
            row["norm_Endo_only_diff"] = round(float(fe_d.mean() - fe_a.mean()), 2)
            row["norm_interaction_diff"] = round(float((fv_d - fe_d).mean() - (fv_a - fe_a).mean()), 2)
        if g in pb_s.index:
            sf = pb_s.loc[g, s_fet].values; sc = pb_s.loc[g, s_chi].values; sa = pb_s.loc[g, s_adu].values
            row["sim_fetal_4_14y_adult_VSMC"] = f"{sf.mean():.2f}->{sc.mean():.2f}->{sa.mean():.2f}"
            row["sim_child_vs_adult_diff"] = round(float(sc.mean() - sa.mean()), 2)
        # Explicit verdict when ALL CHD donors are excluded!
        row["postnatal_lt1y_excluding_all_CHD"] = "UNESTIMABLE (0 healthy <1y donors in public heart atlases)"
        row["fetal_vs_adult_excluding_all_CHD"] = (
            "REPLICATED" if (abs(row.get("norm_VSMC_only_diff", 0)) >= 1.0 and row.get("norm_VSMC_only_p", 1) < 0.05)
            else "NOT_SIGNIFICANT_IN_VSMC_ALONE"
        )
        sens_rows.append(row)

    sdf = pd.DataFrame(sens_rows)
    sdf.to_csv(OUT / "heart_atlas_sensitivity.csv", index=False)
    print(f"\n=== TASK 4B: 5-ATLAS DONOR ROSTER (n={len(ddf)} donors, shared_ids={shared_ids}) ===")
    print("Healthy postnatal <1y donors across ALL 5 heart atlases:", int(((ddf["is_postnatal_infant_lt1y"]) & (~ddf["is_chd_or_diseased"])).sum()))
    print("\n=== WITHIN-CELL-TYPE AGE vs INTERACTION & EXCLUDE-CHD SENSITIVITY ===")
    print(sdf[["gene", "hill_VSMC_only_diff", "hill_VSMC_only_p", "hill_Endo_only_diff", "hill_inf_VSMC_nz", "norm_VSMC_only_diff", "norm_VSMC_only_p", "sim_fetal_4_14y_adult_VSMC", "fetal_vs_adult_excluding_all_CHD"]].to_string(index=False))


if __name__ == "__main__":
    run_shared_epitope_audit()
    run_coronary_survey_audit()
    run_heart_atlas_donor_audit()
