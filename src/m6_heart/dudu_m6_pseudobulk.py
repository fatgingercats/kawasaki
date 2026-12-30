#!/usr/bin/env python3
"""M6: Hypothesis-neutral donor-level pseudobulk analysis of the human developmental
coronary-vs-endocardial/valve window across 5 CELLxGENE human heart atlases:
  1. hill2022_infant_heart.h5ad       (4 <1y infants vs 9 children 3-17y; vascular EC, VSMC, endocardial EC)
  2. sim2021_maturation_heart.h5ad    (9 NORMAL healthy donors: 3 fetal 19-20w, 3 child 4-14y, 3 adult 35-42y)
  3. integrated_fetal_adult_heart.h5ad (13 NORMAL healthy donors: 7 developing vs 6 adult; arterial EC, SMC, endocardial EC)
  4. valve_oft_heart.h5ad             (7 NORMAL healthy donors: developing OFT & adult aortic valve VIC + EC)
  5. spatial_rca.h5ad                 (NORMAL adult right coronary artery spatial ground truth)

Strict anti-pseudoreplication: ALL statistics are computed on DONOR-LEVEL log2-CPM pseudobulk!
Outputs saved to /home/dmin/kawasaki/m6_heart/out/ (compact CSVs + summary).
"""
import gc, json, re
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind
from statsmodels.stats.multitest import multipletests

BASE = Path("/home/dmin/kawasaki/m6_heart")
OUT = BASE / "out"
OUT.mkdir(parents=True, exist_ok=True)

PRESPEC_GENES = [
    # Maternal IgG / Fc / Immune homing
    "FCGRT", "FCGR2A", "FCGR2B", "FCGR3A", "PIGR", "FCAMR",
    "CXCL12", "CXCL13", "CCL19", "CCL21", "CCL28", "VCAM1", "ICAM1", "SELE", "SELP", "ACKR1", "MADCAM1",
    # IL-1 / TNF / Complement regulators
    "IL1R1", "IL1RAP", "IL1R2", "IL1RN", "TNFRSF1A", "CD55", "CD59", "CD46", "CFH", "C3",
    # KD GWAS + Calcium / Calcineurin
    "ITPKC", "CASP3", "BLK", "CD40", "ORAI1", "STIM1", "NFATC1", "NFATC2", "NFATC3", "NFATC4", "CD48", "SLAMF7", "LY9",
    # Coronary Elastin / ECM / Remodeling / Notch / TGF-beta
    "ELN", "FBLN5", "FBN1", "LOX", "LOXL1", "MMP2", "MMP9", "MMP14", "TIMP1", "TIMP2", "TIMP3",
    "TGFBR1", "TGFBR2", "TGFB1", "TGFB2", "SMAD2", "SMAD3", "NOTCH1", "NOTCH2", "NOTCH3", "JAG1", "DLL4", "GJA5", "DKK2", "SEMA3G", "POSTN", "ACTA2", "MYH11", "TAGLN", "CNN1",
    # Rowley mimic
    "ITM2B",
]


def get_gene_symbols(adata):
    for col in ("feature_name", "gene_symbols", "gene_symbol", "symbol"):
        if col in adata.var.columns:
            return adata.var[col].astype(str).values
    return adata.var_names.astype(str).values


def extract_raw_matrix(adata):
    """Return raw count matrix (or adata.X if already counts) plus note."""
    X = adata.raw.X if adata.raw is not None else adata.X
    # Verify whether X looks like counts or log-normalized
    sample = X[:min(200, X.shape[0]), :]
    if sparse.issparse(sample):
        vals = sample.data
    else:
        vals = np.asarray(sample).ravel()
        vals = vals[vals > 0]
    mx = float(np.max(vals)) if len(vals) else 0.0
    is_int = bool(len(vals) and np.allclose(vals[:min(500, len(vals))], np.round(vals[:min(500, len(vals))])))
    return X, is_int, mx


def pseudobulk_by_groups(adata, group_df: pd.DataFrame, min_cells=15):
    """Aggregate raw counts (or expm1 if log1p-normalized) per group -> log2(CPM + 1)."""
    X, is_int, mx = extract_raw_matrix(adata)
    genes = get_gene_symbols(adata)
    # Deduplicate gene symbols by keeping first occurrence (or summing later)
    # Build mapping gene_symbol -> column indices if duplicated
    res = {}
    meta_rows = []
    use_expm1 = (not is_int) and (mx < 20.0)
    print(f"    matrix check: shape={X.shape}, is_int={is_int}, max={mx:.2f}, use_expm1={use_expm1}", flush=True)

    for grp_key, idxs in group_df.groupby("_grp").indices.items():
        if len(idxs) < min_cells:
            continue
        sub = X[idxs, :]
        if use_expm1:
            if sparse.issparse(sub):
                sub = sub.copy()
                sub.data = np.expm1(sub.data)
                vec = np.asarray(sub.sum(axis=0)).ravel()
            else:
                vec = np.expm1(np.asarray(sub)).sum(axis=0)
        else:
            vec = np.asarray(sub.sum(axis=0)).ravel()
        tot = float(vec.sum())
        if tot <= 0:
            continue
        cpm = vec / tot * 1e6
        res[grp_key] = np.log2(cpm + 1.0)
        r0 = group_df.iloc[idxs[0]].to_dict()
        r0["_grp"] = grp_key
        r0["n_cells"] = int(len(idxs))
        r0["total_counts"] = round(tot, 1)
        meta_rows.append(r0)

    df = pd.DataFrame(res, index=genes)
    # Collapse duplicate gene symbols cleanly by max (or sum in linear; here negligible)
    if df.index.duplicated().any():
        df = df.groupby(level=0).max()
    return df, pd.DataFrame(meta_rows)


def parse_age_years(stage: str) -> float:
    s = str(stage).lower()
    if "carnegie" in s or "embryonic" in s or "week post-fertilization" in s:
        m = re.search(r"(\d+)(?:th|st|nd|rd)?\s*week", s)
        return -0.5 + (int(m.group(1)) / 52.0 if m else 0.1)
    m = re.search(r"(\d+)-month-old", s)
    if m:
        return int(m.group(1)) / 12.0
    m = re.search(r"(\d+)-year-old", s)
    if m:
        return float(m.group(1))
    if "sixth decade" in s: return 55.0
    if "seventh decade" in s: return 65.0
    if "eighth decade" in s: return 75.0
    if "adult" in s: return 45.0
    return np.nan


def diff_test(mat: pd.DataFrame, cols_a: list, cols_b: list, min_expr=1.0):
    """Welch t-test + Mann-Whitney + log2FC across donor pseudobulk columns."""
    rows = []
    A = mat[cols_a].values
    B = mat[cols_b].values
    genes = mat.index.values
    # Filter to genes expressed (max group mean >= min_expr)
    ma = np.mean(A, axis=1)
    mb = np.mean(B, axis=1)
    keep = np.maximum(ma, mb) >= min_expr
    idx_keep = np.where(keep)[0]
    for i in idx_keep:
        xa, xb = A[i], B[i]
        lfc = float(ma[i] - mb[i])
        _, pt = ttest_ind(xa, xb, equal_var=False)
        u, pm = mannwhitneyu(xa, xb, alternative="two-sided")
        auc = u / (len(xa) * len(xb))
        rows.append((genes[i], round(float(ma[i]), 3), round(float(mb[i]), 3), round(lfc, 3), round(float(auc), 3), float(pt), float(pm)))
    df = pd.DataFrame(rows, columns=["gene", "mean_a", "mean_b", "log2fc", "auc", "p_welch", "p_mwu"])
    if len(df):
        df["p_welch"] = df["p_welch"].fillna(1.0)
        df["q_welch"] = multipletests(df["p_welch"], method="fdr_bh")[1]
        df["q_mwu"] = multipletests(df["p_mwu"], method="fdr_bh")[1]
    return df.sort_values("p_welch")


def run_hill2022():
    print("\n================ 1. HILL 2022 (4 <1y INFANTS vs 9 CHILDREN 3-17y) ================", flush=True)
    a = ad.read_h5ad(BASE / "hill2022_infant_heart.h5ad")
    obs = a.obs.copy()
    obs["age_yr"] = obs["development_stage"].astype(str).map(parse_age_years).astype(float)
    obs["age_bin"] = np.where(obs["age_yr"] < 1.0, "infant_<1y", "child_3_17y")

    # Also identify arterial coronary ECs inside 'endothelial cell' using canonical arterial markers (GJA5, DKK2, SEMA3G, HEY1, EFNB2)!
    genes = get_gene_symbols(a)
    g2i = {g: i for i, g in enumerate(genes)}
    art_markers = [g for g in ["GJA5", "DKK2", "SEMA3G", "EFNB2", "DLL4", "HEY1"] if g in g2i]
    X_raw, _, _ = extract_raw_matrix(a)
    art_idx = [g2i[g] for g in art_markers]
    ec_mask = (obs["cell_type"] == "endothelial cell").values
    art_sum = np.asarray(X_raw[:, art_idx].sum(axis=1)).ravel()
    obs["comp"] = obs["cell_type"].astype(str)
    obs.loc[ec_mask & (art_sum >= 2), "comp"] = "arterial_EC_sub"
    print("  Compartment counts in Hill2022:", obs["comp"].value_counts().head(10).to_dict())

    keep_comps = ["endothelial cell", "arterial_EC_sub", "vascular associated smooth muscle cell", "endocardial cell", "pericyte", "fibroblast of cardiac tissue", "macrophage"]
    sub_mask = obs["comp"].isin(keep_comps).values
    obs_s = obs[sub_mask].copy()
    # Keep BOTH full vascular EC and arterial_EC_sub by building two passes or clean comp map
    # Actually let's also add an 'all_vascular_EC' view alongside arterial_EC_sub!
    obs_s["_grp"] = obs_s["donor_id"].astype(str) + "|" + obs_s["comp"].astype(str)
    # Build pseudobulk on full 'a' subset
    a_sub = a[sub_mask].copy()
    pb, pmeta = pseudobulk_by_groups(a_sub, obs_s, min_cells=10)
    # Also compute ALL endothelial cell (including arterial_EC_sub) per donor
    obs_ec = obs[obs["cell_type"] == "endothelial cell"].copy()
    obs_ec["comp"] = "all_vascular_EC"
    obs_ec["_grp"] = obs_ec["donor_id"].astype(str) + "|all_vascular_EC"
    pb_ec, pmeta_ec = pseudobulk_by_groups(a[obs["cell_type"] == "endothelial cell"], obs_ec, min_cells=15)
    pb = pd.concat([pb, pb_ec], axis=1)
    pmeta = pd.concat([pmeta, pmeta_ec], ignore_index=True)

    pb.to_csv(OUT / "hill2022_pseudobulk.csv.gz")
    pmeta[["_grp", "donor_id", "age_yr", "age_bin", "disease", "sex", "comp", "n_cells"]].to_csv(OUT / "hill2022_meta.csv", index=False)

    print("  Donor x Compartment availability (n_cells >= 10):")
    print(pmeta.pivot_table(index=["donor_id", "age_yr", "age_bin", "disease"], columns="comp", values="n_cells", fill_value=0).to_string())

    # Test A: Infant (<1y) vs Child (3-17y) inside each vascular/endocardial compartment!
    results = []
    for comp in ["all_vascular_EC", "arterial_EC_sub", "vascular associated smooth muscle cell", "endocardial cell", "pericyte", "fibroblast of cardiac tissue"]:
        sub_m = pmeta[pmeta["comp"] == comp] if comp != "all_vascular_EC" else pmeta[pmeta["_grp"].str.endswith("|all_vascular_EC")]
        inf_cols = sub_m[sub_m["age_bin"] == "infant_<1y"]["_grp"].tolist()
        ch_cols = sub_m[sub_m["age_bin"] == "child_3_17y"]["_grp"].tolist()
        if len(inf_cols) >= 3 and len(ch_cols) >= 3:
            dt = diff_test(pb, inf_cols, ch_cols, min_expr=1.5)
            dt["dataset"] = "hill2022"
            dt["test"] = f"infant_vs_child__{comp}"
            results.append(dt)
            print(f"\n  [Hill2022] Infant (n={len(inf_cols)}) vs Child (n={len(ch_cols)}) in {comp}: tested={len(dt)}, q_welch<0.05={(dt['q_welch']<0.05).sum()}, q<0.10={(dt['q_welch']<0.10).sum()}")
            print(dt.head(10)[["gene", "mean_a", "mean_b", "log2fc", "auc", "p_welch", "q_welch"]].to_string(index=False))

    # Test B: INTRA-DONOR PAIRED INTERACTION: (VSMC - Endocardial) and (Vascular_EC - Endocardial) in Infant (<1y) vs Child (3-17y)!
    for target_comp, label in [("vascular associated smooth muscle cell", "VSMC_minus_Endo"), ("all_vascular_EC", "VascEC_minus_Endo"), ("arterial_EC_sub", "ArtEC_minus_Endo")]:
        diff_cols = {}
        diff_ages = {}
        for d_id in pmeta["donor_id"].unique():
            c1 = f"{d_id}|{target_comp}"
            c2 = f"{d_id}|endocardial cell"
            if c1 in pb.columns and c2 in pb.columns:
                diff_cols[d_id] = pb[c1] - pb[c2]
                diff_ages[d_id] = pmeta[pmeta["donor_id"] == d_id]["age_bin"].iloc[0]
        inf_d = [d for d, b in diff_ages.items() if b == "infant_<1y"]
        ch_d = [d for d, b in diff_ages.items() if b == "child_3_17y"]
        if len(inf_d) >= 3 and len(ch_d) >= 3:
            dmat = pd.DataFrame(diff_cols)
            # Only keep genes expressed >= 1.5 in at least one compartment
            dt = diff_test(dmat, inf_d, ch_d, min_expr=-999)
            # Filter to genes with mean >= 1.5 in raw pb
            expr_ok = pb.mean(axis=1) >= 1.0
            dt = dt[dt["gene"].isin(pb.index[expr_ok])].copy()
            dt["q_welch"] = multipletests(dt["p_welch"], method="fdr_bh")[1]
            dt["q_mwu"] = multipletests(dt["p_mwu"], method="fdr_bh")[1]
            dt["dataset"] = "hill2022"
            dt["test"] = f"interaction_infant_vs_child__{label}"
            results.append(dt)
            print(f"\n  [Hill2022 INTERACTION] ({label}) Infant (n={len(inf_d)}) vs Child (n={len(ch_d)}): tested={len(dt)}, q_welch<0.05={(dt['q_welch']<0.05).sum()}")
            print(dt.head(10)[["gene", "mean_a", "mean_b", "log2fc", "auc", "p_welch", "q_welch"]].to_string(index=False))

    del a, a_sub; gc.collect()
    return pd.concat(results, ignore_index=True) if results else pd.DataFrame()


def run_integrated_fetal_adult():
    print("\n================ 2. INTEGRATED FETAL vs ADULT NORMAL HEARTS (13 NORMAL DONORS) ================", flush=True)
    a = ad.read_h5ad(BASE / "integrated_fetal_adult_heart.h5ad")
    obs = a.obs.copy()
    obs["age_bin"] = np.where(obs["development_stage"].astype(str).str.contains("embryonic|week|foetal|fetal", case=False), "developing_normal", "adult_normal")
    print("  age_bin x cell_type (top vascular/endo):")
    ct_map = {
        "endothelial cell of artery": "arterial_EC",
        "smooth muscle cell": "VSMC",
        "endocardial cell": "endocardial_EC",
        "capillary endothelial cell": "capillary_EC",
        "vein endothelial cell": "venous_EC",
        "endothelial cell": "other_EC",
    }
    obs["comp"] = obs["cell_type"].astype(str).map(ct_map)
    sub_m = obs["comp"].notna().values
    obs_s = obs[sub_m].copy()
    print(obs_s.groupby(["age_bin", "comp"])["donor_id"].nunique().unstack(fill_value=0).to_string())
    obs_s["_grp"] = obs_s["donor_id"].astype(str) + "|" + obs_s["comp"].astype(str)
    pb, pmeta = pseudobulk_by_groups(a[sub_m], obs_s, min_cells=10)
    pb.to_csv(OUT / "fetal_adult_normal_pseudobulk.csv.gz")
    pmeta[["_grp", "donor_id", "age_bin", "comp", "n_cells"]].to_csv(OUT / "fetal_adult_normal_meta.csv", index=False)

    results = []
    # A. Developing vs Adult within arterial_EC, VSMC, endocardial_EC
    for comp in ["arterial_EC", "VSMC", "endocardial_EC", "capillary_EC"]:
        sm = pmeta[pmeta["comp"] == comp]
        dev_c = sm[sm["age_bin"] == "developing_normal"]["_grp"].tolist()
        ad_c = sm[sm["age_bin"] == "adult_normal"]["_grp"].tolist()
        if len(dev_c) >= 3 and len(ad_c) >= 3:
            dt = diff_test(pb, dev_c, ad_c, min_expr=1.5)
            dt["dataset"] = "fetal_adult_normal"
            dt["test"] = f"dev_vs_adult__{comp}"
            results.append(dt)
            print(f"\n  [Normal Fetal vs Adult] {comp} (dev={len(dev_c)} vs adult={len(ad_c)}): tested={len(dt)}, q<0.05={(dt['q_welch']<0.05).sum()}")
            print(dt.head(8)[["gene", "mean_a", "mean_b", "log2fc", "auc", "p_welch", "q_welch"]].to_string(index=False))

    # B. Intra-donor paired Arterial_EC - Endocardial_EC and VSMC - Endocardial_EC: Developing vs Adult!
    for tcomp, lbl in [("arterial_EC", "ArtEC_minus_Endo"), ("VSMC", "VSMC_minus_Endo")]:
        diff_cols, diff_ages = {}, {}
        for d_id in pmeta["donor_id"].unique():
            c1, c2 = f"{d_id}|{tcomp}", f"{d_id}|endocardial_EC"
            if c1 in pb.columns and c2 in pb.columns:
                diff_cols[d_id] = pb[c1] - pb[c2]
                diff_ages[d_id] = pmeta[pmeta["donor_id"] == d_id]["age_bin"].iloc[0]
        dev_d = [d for d, b in diff_ages.items() if b == "developing_normal"]
        ad_d = [d for d, b in diff_ages.items() if b == "adult_normal"]
        if len(dev_d) >= 3 and len(ad_d) >= 3:
            dmat = pd.DataFrame(diff_cols)
            expr_ok = pb.mean(axis=1) >= 1.0
            dt = diff_test(dmat.loc[pb.index[expr_ok]], dev_d, ad_d, min_expr=-999)
            dt["dataset"] = "fetal_adult_normal"
            dt["test"] = f"interaction_dev_vs_adult__{lbl}"
            results.append(dt)
            print(f"\n  [Normal INTERACTION] ({lbl}) Dev (n={len(dev_d)}) vs Adult (n={len(ad_d)}): tested={len(dt)}, q<0.05={(dt['q_welch']<0.05).sum()}")
            print(dt.head(10)[["gene", "mean_a", "mean_b", "log2fc", "auc", "p_welch", "q_welch"]].to_string(index=False))

        # Also baseline Arterial_EC vs Endocardial_EC and VSMC vs Endocardial_EC across ALL donors!
        all_d = list(diff_cols.keys())
        if len(all_d) >= 5:
            # Paired one-sample mean difference
            dmat = pd.DataFrame(diff_cols)
            expr_ok = pb.mean(axis=1) >= 1.0
            sub_d = dmat.loc[pb.index[expr_ok]]
            from scipy.stats import ttest_1samp
            tstat, p1 = ttest_1samp(sub_d.values, 0.0, axis=1)
            q1 = multipletests(np.nan_to_num(p1, nan=1.0), method="fdr_bh")[1]
            bdf = pd.DataFrame({
                "gene": sub_d.index, "mean_a": sub_d.mean(axis=1).values.round(3), "mean_b": 0.0,
                "log2fc": sub_d.mean(axis=1).values.round(3), "auc": np.nan, "p_welch": p1, "p_mwu": np.nan, "q_welch": q1, "q_mwu": np.nan,
                "dataset": "fetal_adult_normal", "test": f"baseline_paired__{lbl}"
            }).sort_values("p_welch")
            results.append(bdf)
            print(f"\n  [Normal BASELINE PAIRED] {lbl} (n={len(all_d)} donors): q<0.05={(bdf['q_welch']<0.05).sum()}")

    del a; gc.collect()
    return pd.concat(results, ignore_index=True) if results else pd.DataFrame()


def run_sim2021_and_valve():
    print("\n================ 3. SIM 2021 NORMAL MATURATION (3 FETAL, 3 CHILD, 3 ADULT) ================", flush=True)
    a = ad.read_h5ad(BASE / "sim2021_maturation_heart.h5ad")
    obs = a.obs.copy()
    obs["age_yr"] = obs["development_stage"].astype(str).map(parse_age_years).astype(float)
    obs["age_bin"] = np.where(obs["age_yr"] < 0, "fetal", np.where(obs["age_yr"] < 18, "child_4_14y", "adult"))
    sub_m = obs["cell_type"].isin(["endothelial cell", "smooth muscle cell", "fibroblast"]).values
    obs_s = obs[sub_m].copy()
    obs_s["_grp"] = obs_s["donor_id"].astype(str) + "|" + obs_s["cell_type"].astype(str)
    pb, pmeta = pseudobulk_by_groups(a[sub_m], obs_s, min_cells=10)
    pb.to_csv(OUT / "sim2021_normal_pseudobulk.csv.gz")
    pmeta[["_grp", "donor_id", "age_yr", "age_bin", "cell_type", "n_cells"]].to_csv(OUT / "sim2021_normal_meta.csv", index=False)

    results = []
    for ct in ["endothelial cell", "smooth muscle cell"]:
        sm = pmeta[pmeta["cell_type"] == ct]
        # Young (fetal+child) vs Adult, AND Fetal vs Postnatal!
        for name, b1, b2 in [("fetal_vs_postnatal", ["fetal"], ["child_4_14y", "adult"]), ("fetal_vs_adult", ["fetal"], ["adult"]), ("child_vs_adult", ["child_4_14y"], ["adult"])]:
            c1 = sm[sm["age_bin"].isin(b1)]["_grp"].tolist()
            c2 = sm[sm["age_bin"].isin(b2)]["_grp"].tolist()
            if len(c1) >= 3 and len(c2) >= 3:
                dt = diff_test(pb, c1, c2, min_expr=1.5)
                dt["dataset"] = "sim2021_normal"
                dt["test"] = f"{name}__{ct}"
                results.append(dt)
                print(f"  [Sim2021] {name} in {ct} ({len(c1)} vs {len(c2)}): tested={len(dt)}, q<0.05={(dt['q_welch']<0.05).sum()}")
    del a; gc.collect()

    print("\n================ 4. VALVE OFT (NORMAL AORTIC VALVE) vs SPATIAL RIGHT CORONARY ARTERY ================", flush=True)
    av = ad.read_h5ad(BASE / "valve_oft_heart.h5ad")
    ov = av.obs.copy()
    ov["age_bin"] = np.where(ov["development_stage"].astype(str).str.contains("adult", case=False), "adult_valve", "dev_oft")
    ov["_grp"] = ov["donor_id"].astype(str) + "|" + ov["cell_type"].astype(str)
    pb_v, pm_v = pseudobulk_by_groups(av, ov, min_cells=15)
    pb_v.to_csv(OUT / "valve_oft_pseudobulk.csv.gz")
    pm_v[["_grp", "donor_id", "age_bin", "cell_type", "n_cells"]].to_csv(OUT / "valve_oft_meta.csv", index=False)
    for ct in ["endothelial cell", "valve interstitial cell"]:
        sm = pm_v[pm_v["cell_type"] == ct]
        c1 = sm[sm["age_bin"] == "dev_oft"]["_grp"].tolist()
        c2 = sm[sm["age_bin"] == "adult_valve"]["_grp"].tolist()
        if len(c1) >= 2 and len(c2) >= 2:
            dt = diff_test(pb_v, c1, c2, min_expr=1.5)
            dt["dataset"] = "valve_oft_normal"
            dt["test"] = f"dev_vs_adult__{ct}"
            results.append(dt)
            print(f"  [Valve OFT] dev vs adult in {ct} ({len(c1)} vs {len(c2)}): tested={len(dt)}, q<0.05={(dt['q_welch']<0.05).sum()}")
    del av; gc.collect()

    # Spatial Right Coronary Artery ground-truth mean log2-CPM per cell type
    ar = ad.read_h5ad(BASE / "spatial_rca.h5ad")
    or_ = ar.obs.copy()
    or_["_grp"] = "RCA|" + or_["cell_type"].astype(str)
    pb_r, pm_r = pseudobulk_by_groups(ar, or_, min_cells=20)
    pb_r.to_csv(OUT / "spatial_rca_pseudobulk.csv.gz")
    del ar; gc.collect()
    return pd.concat(results, ignore_index=True) if results else pd.DataFrame()


def main():
    r1 = run_hill2022()
    r2 = run_integrated_fetal_adult()
    r3 = run_sim2021_and_valve()
    all_r = pd.concat([r1, r2, r3], ignore_index=True)
    all_r.to_csv(OUT / "m6_all_donor_pseudobulk_tests.csv.gz", index=False)
    print(f"\nSaved {len(all_r):,} donor-level test rows to {OUT / 'm6_all_donor_pseudobulk_tests.csv.gz'}")

    # Spotlight on pre-specified biological axes across ALL tests!
    sp = all_r[all_r["gene"].isin(PRESPEC_GENES)]
    sp.to_csv(OUT / "m6_prespecified_axes.csv", index=False)
    print("\n================ PRESPECIFIED AXES WITH p_welch < 0.01 ACROSS DEVELOPMENTAL / CORONARY-VS-VALVE TESTS ================")
    hits = sp[sp["p_welch"] < 0.01].sort_values(["gene", "p_welch"])
    print(hits[["gene", "dataset", "test", "log2fc", "auc", "p_welch", "q_welch"]].head(60).to_string(index=False))

if __name__ == "__main__":
    main()
