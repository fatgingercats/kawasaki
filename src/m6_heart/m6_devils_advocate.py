#!/usr/bin/env python3
"""M6 Devil's Advocate Audit:
1. Extract exact clinical metadata (age, sex, cause of death, illness day) from GSE64486_family.soft.gz
   and test whether GSE64486 KD vs Control is AGE-CONFOUNDED!
2. Re-run GSE64486 DE adjusting for AGE (if available!) and re-test M6 <-> GSE64486 correlation!
3. Print donor-by-donor trajectories across ALL 3 developmental atlases (fetal_adult_normal, sim2021_normal, hill2022)
   + spatial_rca + valve_oft for the top replicated coronary-vs-endocardial candidates!
4. Test whether the replicated Elastic Fiber / ECM assembly axis (ELN, FBLN5, EFEMP1, FBN1, LOX, ADAMTS8/18)
   and the Endocardial-enriched / Infant-VSMC-absent barrier axis (PROCR, NT5E, ITGA8) are true postnatal <1y switches
   or artifacts of n_cells / CHD / fetal-only biology!
"""
import gzip, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind
import statsmodels.api as sm

ROOT = Path("/Volumes/NVME/kawasaki")
M6 = ROOT / "outputs/m6_heart"

print("================ 1. GSE64486 SAMPLE CLINICAL METADATA (AGE CONFOUNDING CHECK!) ================")
soft = ROOT / "data/raw/m3_omics/geo/GSE64486_family.soft.gz"
samples = []
cur = None
for l in gzip.open(soft, "rt"):
    l = l.rstrip("\n")
    if l.startswith("^SAMPLE"):
        if cur:
            samples.append(cur)
        cur = {"gsm": l.split(" = ")[1]}
    elif cur is not None:
        if l.startswith("!Sample_title"):
            cur["title"] = l.split(" = ", 1)[1]
        elif l.startswith("!Sample_characteristics_ch1"):
            val = l.split(" = ", 1)[1]
            if ": " in val:
                k, v = val.split(": ", 1)
                cur[k.strip()] = v.strip()
        elif l.startswith("!Sample_supplementary_file_1"):
            m = re.search(r"_(\d+X\d+)_", l)
            if m:
                cur["col"] = "X" + m.group(1)
if cur:
    samples.append(cur)

sdf = pd.DataFrame(samples)
print(sdf.to_string(index=False))
sdf.to_csv(M6 / "gse64486_clinical_meta.csv", index=False)

# Try to parse age in years if an age column exists!
age_cols = [c for c in sdf.columns if "age" in c.lower()]
print("\nDetected age columns in GSE64486:", age_cols)

def parse_gse_age(s):
    s = str(s).lower()
    m = re.search(r"([\d.]+)\s*(?:mo|month)", s)
    if m: return float(m.group(1)) / 12.0
    m = re.search(r"([\d.]+)\s*(?:yr|year|y\b)", s)
    if m: return float(m.group(1))
    m = re.search(r"([\d.]+)\s*(?:wk|week)", s)
    if m: return float(m.group(1)) / 52.0
    m = re.search(r"([\d.]+)\s*(?:d|day)", s)
    if m: return float(m.group(1)) / 365.0
    try:
        return float(s)
    except Exception:
        return np.nan

if age_cols:
    sdf["age_yr"] = sdf[age_cols[0]].map(parse_gse_age)
    sdf["is_kd"] = sdf["title"].str.startswith("KD").astype(int)
    kd_ages = sdf[sdf["is_kd"] == 1]["age_yr"].dropna()
    ct_ages = sdf[sdf["is_kd"] == 0]["age_yr"].dropna()
    print(f"  KD ages (yr):   n={len(kd_ages)}, median={kd_ages.median():.2f}, vals={sorted(np.round(kd_ages, 2).tolist())}")
    print(f"  Ctrl ages (yr): n={len(ct_ages)}, median={ct_ages.median():.2f}, vals={sorted(np.round(ct_ages, 2).tolist())}")
    if len(kd_ages) and len(ct_ages):
        print(f"  MWU p (KD vs Ctrl age): {mannwhitneyu(kd_ages, ct_ages).pvalue:.4g}")

    # Re-test GSE64486 DE adjusting for age_yr AND log(age_yr + 0.1)!
    p = ROOT / "data/raw/m3_omics/geo"
    cols = sdf["col"].tolist()
    x = pd.read_csv(p / "GSE64486_GSE64486_expression_broad.txt.gz", sep="\t").groupby("Gene.Symbol")[cols].mean()
    x = x[x.std(axis=1) > 0].dropna()
    valid = sdf["age_yr"].notna().values
    Y = x.values[:, valid].T  # (n_valid, G)
    is_kd = sdf.loc[valid, "is_kd"].values.astype(float)
    log_age = np.log1p(sdf.loc[valid, "age_yr"].values.astype(float))
    # Leukocyte score
    leuk_genes = [g for g in ["PTPRC", "CD14", "CD68", "CSF1R", "CD3D", "CD3E", "MS4A1", "MZB1", "JCHAIN", "S100A8", "S100A9", "ITGAM"] if g in x.index]
    xz = (x.loc[leuk_genes].T - x.loc[leuk_genes].mean(axis=1)) / x.loc[leuk_genes].std(axis=1)
    leuk = xz.mean(axis=1).values[valid]

    def vec_ols(Xmat, Ymat, coef_idx=1):
        XtX_inv = np.linalg.pinv(Xmat.T @ Xmat)
        B = XtX_inv @ (Xmat.T @ Ymat)
        resid = Ymat - Xmat @ B
        df = Xmat.shape[0] - np.linalg.matrix_rank(Xmat)
        s2 = (resid ** 2).sum(axis=0) / df
        se = np.sqrt(np.maximum(s2 * XtX_inv[coef_idx, coef_idx], 1e-18))
        t = B[coef_idx] / se
        from scipy.stats import t as tdist
        p = 2 * tdist.sf(np.abs(t), df)
        return B[coef_idx], p

    b_ageAdj, p_ageAdj = vec_ols(np.column_stack([np.ones(valid.sum()), is_kd, log_age]), Y, 1)
    b_ageEffect, p_ageEffect = vec_ols(np.column_stack([np.ones(valid.sum()), is_kd, log_age]), Y, 2)
    b_ageLeuk, p_ageLeuk = vec_ols(np.column_stack([np.ones(valid.sum()), is_kd, log_age, leuk]), Y, 1)
    # Also test AGE effect ONLY within the 7 Controls and ONLY within the 8 KD cases!
    kd_mask = sdf["is_kd"].values == 1
    ct_mask = sdf["is_kd"].values == 0
    kd_age_r = np.array([spearmanr(x.values[i, kd_mask & valid], sdf.loc[kd_mask & valid, "age_yr"])[0] for i in range(len(x))])
    ct_age_r = np.array([spearmanr(x.values[i, ct_mask & valid], sdf.loc[ct_mask & valid, "age_yr"])[0] for i in range(len(x))])

    age_df = pd.DataFrame({
        "gene": x.index,
        "kd_beta_ageAdj": b_ageAdj, "kd_p_ageAdj": p_ageAdj,
        "kd_beta_ageLeukAdj": b_ageLeuk, "kd_p_ageLeukAdj": p_ageLeuk,
        "gse_age_beta": b_ageEffect, "gse_age_p": p_ageEffect,
        "kd_within_age_r": kd_age_r, "ctrl_within_age_r": ct_age_r,
    }).set_index("gene")
    age_df.to_csv(M6 / "gse64486_age_adjusted_de.csv.gz")

    all_t = pd.read_csv(M6 / "m6_all_donor_pseudobulk_tests.csv.gz")
    print("\n  [CRITICAL TEST: Does M6 <-> GSE64486 correlation survive AGE adjustment inside GSE64486?!]")
    for ds, tst in [
        ("fetal_adult_normal", "interaction_dev_vs_adult__VSMC_minus_Endo"),
        ("fetal_adult_normal", "interaction_dev_vs_adult__ArtEC_minus_Endo"),
        ("fetal_adult_normal", "dev_vs_adult__VSMC"),
        ("hill2022", "interaction_infant_vs_child__VSMC_minus_Endo"),
        ("hill2022", "interaction_infant_vs_child__ArtEC_minus_Endo"),
        ("sim2021_normal", "fetal_vs_postnatal__smooth muscle cell"),
    ]:
        tdf = all_t[(all_t["dataset"] == ds) & (all_t["test"] == tst)].set_index("gene")
        c = tdf.index.intersection(age_df.index)
        r1, p1 = spearmanr(tdf.loc[c, "log2fc"], age_df.loc[c, "kd_beta_ageAdj"])
        r2, p2 = spearmanr(tdf.loc[c, "log2fc"], age_df.loc[c, "kd_beta_ageLeukAdj"])
        r3, p3 = spearmanr(tdf.loc[c, "log2fc"], -age_df.loc[c, "gse_age_beta"])  # -age_beta = younger higher!
        print(f"    {ds:18s} {tst:45s} | KD(ageAdj) r={r1:+.4f}(p={p1:.2e}) | KD(age+leuk) r={r2:+.4f}(p={p2:.2e}) | GSE_YoungAge r={r3:+.4f}(p={p3:.2e})")

print("\n================ 2. DONOR-BY-DONOR TIMELINE ACROSS ALL 3 HEART ATLASES ================")
pb_h = pd.read_csv(M6 / "hill2022_pseudobulk.csv.gz", index_col=0)
meta_h = pd.read_csv(M6 / "hill2022_meta.csv")
pb_n = pd.read_csv(M6 / "fetal_adult_normal_pseudobulk.csv.gz", index_col=0)
meta_n = pd.read_csv(M6 / "fetal_adult_normal_meta.csv")
pb_s = pd.read_csv(M6 / "sim2021_normal_pseudobulk.csv.gz", index_col=0)
meta_s = pd.read_csv(M6 / "sim2021_normal_meta.csv")

key_genes = ["ELN", "FBLN5", "EFEMP1", "FBN1", "LOX", "PROCR", "NT5E", "SKIL", "NOX4", "CFH", "ITGA8", "CXCL12", "CD40", "CNN1", "HLA-DPA1", "UACA", "OMD", "ADAMTS8", "ADAMTS18", "ITPKC"]

rows = []
for g in key_genes:
    r = {"gene": g}
    # Normal Fetal vs Adult VSMC & Endo
    for comp, tag in [("VSMC", "N_VSMC"), ("arterial_EC", "N_ArtEC"), ("endocardial_EC", "N_Endo")]:
        c_dev = meta_n[(meta_n["age_bin"]=="developing_normal") & (meta_n["comp"]==comp)]["_grp"].tolist()
        c_ad = meta_n[(meta_n["age_bin"]=="adult_normal") & (meta_n["comp"]==comp)]["_grp"].tolist()
        if g in pb_n.index:
            r[f"{tag}_fetal"] = round(float(pb_n.loc[g, c_dev].mean()), 2)
            r[f"{tag}_adult"] = round(float(pb_n.loc[g, c_ad].mean()), 2)
    # Sim2021 Normal VSMC: Fetal (19w) -> Child (4-14y) -> Adult (35-42y)
    for ab, tag in [("fetal", "S_fet"), ("child_4_14y", "S_chd"), ("adult", "S_ad")]:
        cols = meta_s[(meta_s["age_bin"]==ab) & (meta_s["cell_type"]=="smooth muscle cell")]["_grp"].tolist()
        if g in pb_s.index and cols:
            r[f"{tag}_VSMC"] = round(float(pb_s.loc[g, cols].mean()), 2)
    # Hill2022 VSMC: <1y (2-8mo) -> 3-4y -> 9-17y
    don = meta_h[meta_h["comp"]=="vascular associated smooth muscle cell"].copy()
    if g in pb_h.index:
        c_inf = don[don["age_yr"] < 1]["_grp"].tolist()
        c_34 = don[(don["age_yr"] >= 1) & (don["age_yr"] <= 5)]["_grp"].tolist()
        c_old = don[don["age_yr"] > 5]["_grp"].tolist()
        r["H_VSMC_<1y"] = round(float(pb_h.loc[g, c_inf].mean()), 2) if c_inf else np.nan
        r["H_VSMC_3-4y"] = round(float(pb_h.loc[g, c_34].mean()), 2) if c_34 else np.nan
        r["H_VSMC_11-17y"] = round(float(pb_h.loc[g, c_old].mean()), 2) if c_old else np.nan
        # Continuous Spearman correlation with age_yr across ALL 11 Hill2022 VSMC donors!
        vals = [float(pb_h.loc[g, c]) for c in don["_grp"]]
        rr, pp = spearmanr(don["age_yr"].values, vals)
        r["H_VSMC_age_r"] = round(float(rr), 2)
        r["H_VSMC_age_p"] = round(float(pp), 4)
        # Same for VSMC - Endo!
        ve_ages, ve_vals = [], []
        for _, row in don.iterrows():
            c2 = f"{row['donor_id']}|endocardial cell"
            if c2 in pb_h.columns:
                ve_ages.append(row["age_yr"])
                ve_vals.append(float(pb_h.loc[g, row["_grp"]] - pb_h.loc[g, c2]))
        if len(ve_ages) >= 6:
            r2, p2 = spearmanr(ve_ages, ve_vals)
            r["H_VE_age_r"] = round(float(r2), 2)
            r["H_VE_age_p"] = round(float(p2), 4)
    rows.append(r)

tdf = pd.DataFrame(rows)
tdf.to_csv(M6 / "m6_developmental_timeline.csv", index=False)
print(tdf.to_string(index=False))

print("\n================ 3. EXACT DONOR-BY-DONOR VALUES IN HILL 2022 FOR ELN, FBLN5, PROCR, SKIL, NOX4 ================")
don_list = meta_h[["donor_id", "age_yr", "disease"]].drop_duplicates().sort_values("age_yr")
for g in ["ELN", "FBLN5", "PROCR", "NT5E", "SKIL", "NOX4", "CFH", "HLA-DPA1"]:
    print(f"\n  --- {g} ---")
    drows = []
    for _, dr in don_list.iterrows():
        d = dr["donor_id"]
        row = {"donor": d, "age_yr": round(dr["age_yr"], 2), "disease": dr["disease"]}
        for comp, tag in [("vascular associated smooth muscle cell", "VSMC"), ("arterial_EC_sub", "ArtEC"), ("endocardial cell", "Endo")]:
            c = f"{d}|{comp}"
            row[tag] = round(float(pb_h.loc[g, c]), 2) if (c in pb_h.columns and g in pb_h.index) else np.nan
        row["VSMC-Endo"] = round(row["VSMC"] - row["Endo"], 2) if pd.notna(row["VSMC"]) and pd.notna(row["Endo"]) else np.nan
        row["ArtEC-Endo"] = round(row["ArtEC"] - row["Endo"], 2) if pd.notna(row["ArtEC"]) and pd.notna(row["Endo"]) else np.nan
        drows.append(row)
    print(pd.DataFrame(drows).to_string(index=False))
