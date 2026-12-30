#!/usr/bin/env python3
"""M6 Cross-Anchoring & Confounder Audit:
1. Cross-atlas replication between Hill 2022 (<1y vs 3-17y), Integrated Normal Fetal vs Adult,
   Sim 2021 Normal (Fetal/Child/Adult), Valve OFT Normal, and Spatial Right Coronary Artery (RCA).
2. Strict confounder audit on Hill 2022:
   - n_cells dropout check (require non-zero expression and OLS adjustment for log(n_cells))
   - CHD disease stratification (exclude DCM/HCM -> CHD-only <1y vs 3-11y; plus within-HLHS check)
   - Decomposition of paired interaction (VSMC - Endo, ArtEC - Endo) into VSMC/ArtEC vs Endo trajectories!
3. Cross-anchor with GSE64486 actual KD coronary artery wall (8 KD vs 7 non-KD controls):
   - Unadjusted Welch/MWU, Untreated KD (n=4) vs Ctrl (n=7), Batch-adjusted (X8502/X8898),
     AND Leukocyte-infiltration-adjusted (myeloid + lymphocyte proxy)!
   - Genome-wide Spearman correlation + Fisher exact enrichment + Reactome pathway enrichment!
4. Cross-anchor with GSE63881 acute KD blood Age x CAL interaction (outputs/host04/interaction_genes.csv)
   and KD GWAS known loci + developmental coronary-vs-valve ligand-receptor pairing!
"""
import gzip, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr, ttest_ind
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

ROOT = Path("/Volumes/NVME/kawasaki")
M6 = ROOT / "outputs/m6_heart"
OUT = M6


def load_gse64486():
    """Exact verified GSE64486 sample mapping from host02_artery.py."""
    p = ROOT / "data/raw/m3_omics/geo"
    meta = {}
    for l in gzip.open(p / "GSE64486_family.soft.gz", "rt"):
        if l.startswith("!Sample_title"):
            title = l.strip().split(" = ")[1]
        if l.startswith("!Sample_supplementary_file_1"):
            meta["X" + re.search(r"_(\d+X\d+)_", l)[1]] = title
    cols = list(meta.keys())
    titles = [meta[c] for c in cols]
    assert all(t.startswith("KD") for t in titles[:8])
    x = pd.read_csv(p / "GSE64486_GSE64486_expression_broad.txt.gz", sep="\t").groupby("Gene.Symbol")[cols].mean()
    x = x[x.std(axis=1) > 0].dropna()
    # Build sample metadata
    smeta = pd.DataFrame({
        "col": cols,
        "title": titles,
        "is_kd": [1]*8 + [0]*7,
        "is_untreated_kd": [1 if ("untreated" in t.lower() or i < 4) else 0 for i, t in enumerate(titles)],
        "batch": [c.split("X")[1] if "X" in c else "other" for c in cols],
    })
    # Better batch prefix: first 5 chars e.g. X8502, X8898
    smeta["prefix"] = [c[:5] for c in cols]
    return x, smeta


def compute_gse64486_de(x: pd.DataFrame, smeta: pd.DataFrame):
    """Compute unadjusted, untreated-only, batch-adjusted, and leukocyte-adjusted DE in GSE64486."""
    # Leukocyte infiltration proxy (median z-score of canonical pan-leukocyte/myeloid/B/T markers)
    leuk_genes = [g for g in ["PTPRC", "CD14", "CD68", "CSF1R", "CD3D", "CD3E", "MS4A1", "MZB1", "JCHAIN", "S100A8", "S100A9", "ITGAM"] if g in x.index]
    xz = (x.loc[leuk_genes].T - x.loc[leuk_genes].mean(axis=1)) / x.loc[leuk_genes].std(axis=1)
    leuk_score = xz.mean(axis=1).values

    # Also intrinsic VSMC/EC content score (to check if wall thinning / VSMC loss drives downregulation!)
    vsmc_genes = [g for g in ["MYH11", "TAGLN", "CNN1", "ACTA2", "DES", "MYOCD", "LMOD1"] if g in x.index]
    vz = (x.loc[vsmc_genes].T - x.loc[vsmc_genes].mean(axis=1)) / x.loc[vsmc_genes].std(axis=1)
    vsmc_score = vz.mean(axis=1).values

    is_kd = smeta["is_kd"].values.astype(float)
    b_8502 = (smeta["prefix"] == "X8502").values.astype(float)
    b_8898 = (smeta["prefix"] == "X8898").values.astype(float)

    print(f"GSE64486 sample titles & batches:")
    smeta_p = smeta.copy()
    smeta_p["leuk_score"] = np.round(leuk_score, 3)
    smeta_p["vsmc_score"] = np.round(vsmc_score, 3)
    print(smeta_p[["col", "title", "is_kd", "prefix", "leuk_score", "vsmc_score"]].to_string(index=False))
    print(f"  Leukocyte score KD vs Ctrl: MWU p={mannwhitneyu(leuk_score[:8], leuk_score[8:]).pvalue:.4g}")
    print(f"  VSMC score      KD vs Ctrl: MWU p={mannwhitneyu(vsmc_score[:8], vsmc_score[8:]).pvalue:.4g}")

    X_leuk = np.column_stack([np.ones(15), is_kd, leuk_score])
    X_batch = np.column_stack([np.ones(15), is_kd, b_8502, b_8898])
    X_both = np.column_stack([np.ones(15), is_kd, leuk_score, b_8502, b_8898])

    # Vectorized OLS helper: beta = (X'X)^-1 X'Y
    def vec_ols(Xmat, Ymat):
        XtX_inv = np.linalg.pinv(Xmat.T @ Xmat)
        B = XtX_inv @ (Xmat.T @ Ymat)  # (p, G)
        resid = Ymat - Xmat @ B
        df = Xmat.shape[0] - np.linalg.matrix_rank(Xmat)
        s2 = (resid ** 2).sum(axis=0) / df
        se = np.sqrt(np.maximum(s2 * XtX_inv[1, 1], 1e-18))
        t = B[1] / se
        from scipy.stats import t as tdist
        p = 2 * tdist.sf(np.abs(t), df)
        return B[1], t, p

    Y = x.values.T  # (15, G)
    ma = Y[:8].mean(axis=0)
    mb = Y[8:].mean(axis=0)
    lfc = ma - mb
    t_raw, p_raw = ttest_ind(Y[:8], Y[8:], axis=0, equal_var=False)
    p_mwu = mannwhitneyu(Y[:8], Y[8:], axis=0, method="asymptotic").pvalue
    lfc_unt = Y[:4].mean(axis=0) - mb
    _, p_unt = ttest_ind(Y[:4], Y[8:], axis=0, equal_var=False)

    b_leuk, t_leuk, p_leuk = vec_ols(X_leuk, Y)
    b_batch, t_batch, p_batch = vec_ols(X_batch, Y)
    b_both, t_both, p_both = vec_ols(X_both, Y)

    df = pd.DataFrame({
        "gene": x.index,
        "kd_mean": np.round(ma, 3),
        "ctrl_mean": np.round(mb, 3),
        "kd_lfc": np.round(lfc, 3),
        "kd_t": np.round(t_raw, 3),
        "kd_p": p_raw,
        "kd_q": multipletests(np.nan_to_num(p_raw, nan=1.0), method="fdr_bh")[1],
        "kd_p_mwu": p_mwu,
        "unt_lfc": np.round(lfc_unt, 3),
        "unt_p": p_unt,
        "batch_beta": np.round(b_batch, 3),
        "batch_p": p_batch,
        "leuk_beta": np.round(b_leuk, 3),
        "leuk_p": p_leuk,
        "both_beta": np.round(b_both, 3),
        "both_p": p_both,
    }).set_index("gene")
    df.to_csv(OUT / "gse64486_coronary_de_full.csv.gz")
    print(f"  GSE64486 DE summary: total={len(df)}, q<0.05={(df['kd_q']<0.05).sum()}, p<0.01={(df['kd_p']<0.01).sum()}, leuk-adj p<0.05={(df['leuk_p']<0.05).sum()}")
    return df


def audit_hill2022_confounders(genes_to_check: list, pb_h: pd.DataFrame, meta_h: pd.DataFrame):
    """For candidate genes in Hill 2022, audit n_cells, disease (CHD-only excluding DCM/HCM),
    within-HLHS, and decompose VSMC vs Endocardial expression separately!"""
    # Build donor-level table for VSMC, all_vascular_EC, arterial_EC_sub, endocardial cell
    donors = meta_h[["donor_id", "age_yr", "age_bin", "disease"]].drop_duplicates().set_index("donor_id")
    # Cell counts pivot
    nc = meta_h.pivot_table(index="donor_id", columns="comp", values="n_cells", fill_value=0)

    rows = []
    for g in genes_to_check:
        if g not in pb_h.index:
            continue
        rec = {"gene": g}
        for comp, tag in [("vascular associated smooth muscle cell", "VSMC"), ("endocardial cell", "Endo"), ("all_vascular_EC", "VascEC"), ("arterial_EC_sub", "ArtEC")]:
            inf_vals, ch_vals, chd_old_vals = [], [], []
            hlhs_inf, hlhs_old = [], []
            xs_age, xs_nc, ys = [], [], []
            for d_id, row in donors.iterrows():
                c = f"{d_id}|{comp}"
                if c not in pb_h.columns:
                    continue
                val = float(pb_h.loc[g, c])
                xs_age.append(1.0 if row["age_bin"] == "infant_<1y" else 0.0)
                xs_nc.append(np.log1p(nc.loc[d_id, comp] if comp in nc.columns else 0))
                ys.append(val)
                if row["age_bin"] == "infant_<1y":
                    inf_vals.append(val)
                    if "hypoplastic" in str(row["disease"]).lower():
                        hlhs_inf.append(val)
                else:
                    ch_vals.append(val)
                    if "cardiomyopathy" not in str(row["disease"]).lower():
                        chd_old_vals.append(val)
                    if "hypoplastic" in str(row["disease"]).lower():
                        hlhs_old.append(val)
            rec[f"{tag}_inf"] = round(float(np.mean(inf_vals)), 2) if inf_vals else np.nan
            rec[f"{tag}_ch"] = round(float(np.mean(ch_vals)), 2) if ch_vals else np.nan
            rec[f"{tag}_chdOnly_old"] = round(float(np.mean(chd_old_vals)), 2) if chd_old_vals else np.nan
            rec[f"{tag}_inf_nonzero"] = sum(v > 0.1 for v in inf_vals)
            rec[f"{tag}_ch_nonzero"] = sum(v > 0.1 for v in ch_vals)
            if len(inf_vals) >= 3 and len(chd_old_vals) >= 3:
                _, p_chd = ttest_ind(inf_vals, chd_old_vals, equal_var=False)
                rec[f"{tag}_p_chdOnly"] = round(float(p_chd), 5)
            # OLS adjusting for log(n_cells)
            if len(ys) >= 7:
                try:
                    fit = sm.OLS(ys, sm.add_constant(np.column_stack([xs_age, xs_nc]))).fit()
                    rec[f"{tag}_beta_ncAdj"] = round(float(fit.params[1]), 2)
                    rec[f"{tag}_p_ncAdj"] = round(float(fit.pvalues[1]), 5)
                except Exception:
                    pass
            if hlhs_inf and hlhs_old:
                rec[f"{tag}_hlhs_diff"] = round(float(np.mean(hlhs_inf) - np.mean(hlhs_old)), 2)

        # Also paired VSMC - Endo on CHD-only (excluding DCM/HCM)!
        inf_d, ch_d, chd_d, hlhs_i_d, hlhs_o_d = [], [], [], [], []
        age_x, nc_ratio, y_diff = [], [], []
        for d_id, row in donors.iterrows():
            c1, c2 = f"{d_id}|vascular associated smooth muscle cell", f"{d_id}|endocardial cell"
            if c1 in pb_h.columns and c2 in pb_h.columns:
                dv = float(pb_h.loc[g, c1] - pb_h.loc[g, c2])
                age_x.append(1.0 if row["age_bin"] == "infant_<1y" else 0.0)
                nc_ratio.append(np.log1p(nc.loc[d_id, "vascular associated smooth muscle cell"]) - np.log1p(nc.loc[d_id, "endocardial cell"]))
                y_diff.append(dv)
                if row["age_bin"] == "infant_<1y":
                    inf_d.append(dv)
                    if "hypoplastic" in str(row["disease"]).lower():
                        hlhs_i_d.append(dv)
                else:
                    ch_d.append(dv)
                    if "cardiomyopathy" not in str(row["disease"]).lower():
                        chd_d.append(dv)
                    if "hypoplastic" in str(row["disease"]).lower():
                        hlhs_o_d.append(dv)
        if len(inf_d) >= 3 and len(chd_d) >= 3:
            rec["VSMC_Endo_lfc_chdOnly"] = round(float(np.mean(inf_d) - np.mean(chd_d)), 2)
            rec["VSMC_Endo_p_chdOnly"] = round(float(ttest_ind(inf_d, chd_d, equal_var=False).pvalue), 5)
        if hlhs_i_d and hlhs_o_d:
            rec["VSMC_Endo_hlhs_diff"] = round(float(np.mean(hlhs_i_d) - np.mean(hlhs_o_d)), 2)
        if len(y_diff) >= 7:
            try:
                fit = sm.OLS(y_diff, sm.add_constant(np.column_stack([age_x, nc_ratio]))).fit()
                rec["VSMC_Endo_beta_ncAdj"] = round(float(fit.params[1]), 2)
                rec["VSMC_Endo_p_ncAdj"] = round(float(fit.pvalues[1]), 5)
            except Exception:
                pass
        rows.append(rec)
    return pd.DataFrame(rows)


def main():
    all_t = pd.read_csv(M6 / "m6_all_donor_pseudobulk_tests.csv.gz")
    pb_h = pd.read_csv(M6 / "hill2022_pseudobulk.csv.gz", index_col=0)
    meta_h = pd.read_csv(M6 / "hill2022_meta.csv")
    pb_n = pd.read_csv(M6 / "fetal_adult_normal_pseudobulk.csv.gz", index_col=0)
    meta_n = pd.read_csv(M6 / "fetal_adult_normal_meta.csv")
    pb_s = pd.read_csv(M6 / "sim2021_normal_pseudobulk.csv.gz", index_col=0)
    meta_s = pd.read_csv(M6 / "sim2021_normal_meta.csv")
    pb_v = pd.read_csv(M6 / "valve_oft_pseudobulk.csv.gz", index_col=0)
    meta_v = pd.read_csv(M6 / "valve_oft_meta.csv")
    pb_r = pd.read_csv(M6 / "spatial_rca_pseudobulk.csv.gz", index_col=0)

    def get_t(ds, test):
        return all_t[(all_t["dataset"] == ds) & (all_t["test"] == test)].set_index("gene")

    print("================ 1. CROSS-ATLAS REPLICATION (HILL2022 <1y vs NORMAL HEARTS) ================")
    pairs = [
        ("VSMC_minus_Endo_interaction", ("hill2022", "interaction_infant_vs_child__VSMC_minus_Endo"), ("fetal_adult_normal", "interaction_dev_vs_adult__VSMC_minus_Endo")),
        ("ArtEC_minus_Endo_interaction", ("hill2022", "interaction_infant_vs_child__ArtEC_minus_Endo"), ("fetal_adult_normal", "interaction_dev_vs_adult__ArtEC_minus_Endo")),
        ("VascEC_minus_Endo_interaction", ("hill2022", "interaction_infant_vs_child__VascEC_minus_Endo"), ("fetal_adult_normal", "interaction_dev_vs_adult__ArtEC_minus_Endo")),
        ("VSMC_age", ("hill2022", "infant_vs_child__vascular associated smooth muscle cell"), ("fetal_adult_normal", "dev_vs_adult__VSMC")),
        ("ArtEC_age", ("hill2022", "infant_vs_child__arterial_EC_sub"), ("fetal_adult_normal", "dev_vs_adult__arterial_EC")),
        ("VSMC_hill_vs_sim2021", ("hill2022", "infant_vs_child__vascular associated smooth muscle cell"), ("sim2021_normal", "fetal_vs_postnatal__smooth muscle cell")),
        ("EC_hill_vs_sim2021", ("hill2022", "infant_vs_child__all_vascular_EC"), ("sim2021_normal", "fetal_vs_postnatal__endothelial cell")),
    ]

    rep_tables = {}
    for label, (d1, t1), (d2, t2) in pairs:
        a = get_t(d1, t1)
        b = get_t(d2, t2)
        common = a.index.intersection(b.index)
        a, b = a.loc[common], b.loc[common]
        r, p = spearmanr(a["log2fc"], b["log2fc"])
        # Same-direction replication at p<0.01 in BOTH, and at q<0.05 in normal + p<0.01 in Hill
        sig_both_up = common[(a["p_welch"] < 0.01) & (b["p_welch"] < 0.01) & (a["log2fc"] > 0) & (b["log2fc"] > 0)]
        sig_both_dn = common[(a["p_welch"] < 0.01) & (b["p_welch"] < 0.01) & (a["log2fc"] < 0) & (b["log2fc"] < 0)]
        opp_both = common[(a["p_welch"] < 0.01) & (b["p_welch"] < 0.01) & (a["log2fc"] * b["log2fc"] < 0)]
        # Fisher test for same-direction overlap at p<0.05
        a_up = (a["p_welch"] < 0.05) & (a["log2fc"] > 0)
        b_up = (b["p_welch"] < 0.05) & (b["log2fc"] > 0)
        _, p_fish_up = fisher_exact([[int((a_up & b_up).sum()), int((a_up & ~b_up).sum())], [int((~a_up & b_up).sum()), int((~a_up & ~b_up).sum())]], alternative="greater")
        a_dn = (a["p_welch"] < 0.05) & (a["log2fc"] < 0)
        b_dn = (b["p_welch"] < 0.05) & (b["log2fc"] < 0)
        _, p_fish_dn = fisher_exact([[int((a_dn & b_dn).sum()), int((a_dn & ~b_dn).sum())], [int((~a_dn & b_dn).sum()), int((~a_dn & ~b_dn).sum())]], alternative="greater")
        print(f"  {label:32s}: N={len(common):5d}, Spearman r={r:+.3f} (p={p:.2e}) | p<0.01 concordant UP={len(sig_both_up):3d}, DN={len(sig_both_dn):3d}, OPP={len(opp_both):3d} | Fisher(p<.05) UP p={p_fish_up:.2e}, DN p={p_fish_dn:.2e}")
        m = pd.DataFrame({
            "gene": common,
            "hill_lfc": a["log2fc"].values, "hill_p": a["p_welch"].values, "hill_q": a["q_welch"].values, "hill_auc": a["auc"].values,
            "norm_lfc": b["log2fc"].values, "norm_p": b["p_welch"].values, "norm_q": b["q_welch"].values, "norm_auc": b["auc"].values,
        })
        m["same_dir"] = (m["hill_lfc"] * m["norm_lfc"]) > 0
        m["fisher_comb_score"] = -np.log10(np.maximum(m["hill_p"], 1e-300)) - np.log10(np.maximum(m["norm_p"], 1e-300))
        rep_tables[label] = m

    # Save replicated VSMC_minus_Endo and ArtEC_minus_Endo interaction genes!
    for lbl in ["VSMC_minus_Endo_interaction", "ArtEC_minus_Endo_interaction", "VSMC_age", "ArtEC_age"]:
        df = rep_tables[lbl]
        rep = df[(df["same_dir"]) & (df["hill_p"] < 0.01) & (df["norm_p"] < 0.01)].sort_values("fisher_comb_score", ascending=False)
        rep.to_csv(OUT / f"replicated_{lbl}.csv", index=False)
        print(f"\n  Top 20 REPLICATED (p<0.01 both, same dir) in {lbl} (total={len(rep)}):")
        print(rep.head(20)[["gene", "hill_lfc", "hill_p", "hill_q", "norm_lfc", "norm_p", "norm_q"]].to_string(index=False))

    print("\n================ 2. GSE64486 ACTUAL KD CORONARY ARTERY WALL DE & CROSS-ANCHORING ================")
    x_kd, smeta_kd = load_gse64486()
    kd_de = compute_gse64486_de(x_kd, smeta_kd)

    # Cross-anchor every M6 developmental contrast with GSE64486 KD coronary DE (raw AND leukocyte-adjusted!)
    print("\n  [Genome-wide Spearman & Fisher cross-anchor: M6 Developmental Heart vs GSE64486 KD Coronary Wall]")
    m6_contrasts = [
        ("fetal_adult_normal", "baseline_paired__VSMC_minus_Endo"),
        ("fetal_adult_normal", "baseline_paired__ArtEC_minus_Endo"),
        ("fetal_adult_normal", "interaction_dev_vs_adult__VSMC_minus_Endo"),
        ("fetal_adult_normal", "interaction_dev_vs_adult__ArtEC_minus_Endo"),
        ("fetal_adult_normal", "dev_vs_adult__VSMC"),
        ("fetal_adult_normal", "dev_vs_adult__arterial_EC"),
        ("fetal_adult_normal", "dev_vs_adult__endocardial_EC"),
        ("hill2022", "interaction_infant_vs_child__VSMC_minus_Endo"),
        ("hill2022", "interaction_infant_vs_child__ArtEC_minus_Endo"),
        ("hill2022", "infant_vs_child__vascular associated smooth muscle cell"),
        ("hill2022", "infant_vs_child__arterial_EC_sub"),
        ("sim2021_normal", "fetal_vs_postnatal__smooth muscle cell"),
        ("sim2021_normal", "fetal_vs_postnatal__endothelial cell"),
        ("valve_oft_normal", "dev_vs_adult__endothelial cell"),
    ]
    anchor_rows = []
    for ds, tst in m6_contrasts:
        tdf = get_t(ds, tst)
        common = tdf.index.intersection(kd_de.index)
        r_raw, p_raw = spearmanr(tdf.loc[common, "log2fc"], kd_de.loc[common, "kd_lfc"])
        r_lk, p_lk = spearmanr(tdf.loc[common, "log2fc"], kd_de.loc[common, "leuk_beta"])
        r_bt, p_bt = spearmanr(tdf.loc[common, "log2fc"], kd_de.loc[common, "batch_beta"])
        # Enrichment of M6-UP (p<0.01) among KD-UP (p<0.05) and KD-DN (p<0.05)
        m_up = (tdf.loc[common, "p_welch"] < 0.01) & (tdf.loc[common, "log2fc"] > 0)
        m_dn = (tdf.loc[common, "p_welch"] < 0.01) & (tdf.loc[common, "log2fc"] < 0)
        k_up = (kd_de.loc[common, "kd_p"] < 0.05) & (kd_de.loc[common, "kd_lfc"] > 0)
        k_dn = (kd_de.loc[common, "kd_p"] < 0.05) & (kd_de.loc[common, "kd_lfc"] < 0)
        or_uu, p_uu = fisher_exact([[int((m_up & k_up).sum()), int((m_up & ~k_up).sum())], [int((~m_up & k_up).sum()), int((~m_up & ~k_up).sum())]])
        or_ud, p_ud = fisher_exact([[int((m_up & k_dn).sum()), int((m_up & ~k_dn).sum())], [int((~m_up & k_dn).sum()), int((~m_up & ~k_dn).sum())]])
        anchor_rows.append({
            "dataset": ds, "test": tst, "n_genes": len(common),
            "r_kd_raw": round(r_raw, 4), "p_kd_raw": p_raw,
            "r_kd_leukAdj": round(r_lk, 4), "p_kd_leukAdj": p_lk,
            "r_kd_batchAdj": round(r_bt, 4), "p_kd_batchAdj": p_bt,
            "OR_M6up_KDup": round(or_uu, 2), "p_M6up_KDup": p_uu,
            "OR_M6up_KDdn": round(or_ud, 2), "p_M6up_KDdn": p_ud,
        })
    adf = pd.DataFrame(anchor_rows)
    adf.to_csv(OUT / "m6_vs_gse64486_enrichment.csv", index=False)
    print(adf.to_string(index=False))

    # Also test specifically: REPLICATED (Hill2022 + Normal) developmental VSMC_minus_Endo & VSMC genes vs GSE64486!
    print("\n  [Enrichment of REPLICATED (Hill+Normal p<0.01) M6 genes in GSE64486 KD Coronary Wall:]")
    for lbl in ["VSMC_minus_Endo_interaction", "ArtEC_minus_Endo_interaction", "VSMC_age", "ArtEC_age"]:
        df = rep_tables[lbl].set_index("gene")
        common = df.index.intersection(kd_de.index)
        sub = df.loc[common]
        ksub = kd_de.loc[common]
        for direction, mask in [("REP_YOUNG_UP", (sub["same_dir"]) & (sub["hill_p"]<0.01) & (sub["norm_p"]<0.01) & (sub["hill_lfc"]>0)),
                                ("REP_YOUNG_DN", (sub["same_dir"]) & (sub["hill_p"]<0.01) & (sub["norm_p"]<0.01) & (sub["hill_lfc"]<0))]:
            n_rep = int(mask.sum())
            if n_rep < 3:
                continue
            k_up = (ksub["kd_p"] < 0.05) & (ksub["kd_lfc"] > 0)
            k_dn = (ksub["kd_p"] < 0.05) & (ksub["kd_lfc"] < 0)
            or_u, pu = fisher_exact([[int((mask & k_up).sum()), int((mask & ~k_up).sum())], [int((~mask & k_up).sum()), int((~mask & ~k_up).sum())]])
            or_d, pdn = fisher_exact([[int((mask & k_dn).sum()), int((mask & ~k_dn).sum())], [int((~mask & k_dn).sum()), int((~mask & ~k_dn).sum())]])
            # Also leuk-adjusted KD
            kl_up = (ksub["leuk_p"] < 0.05) & (ksub["leuk_beta"] > 0)
            kl_dn = (ksub["leuk_p"] < 0.05) & (ksub["leuk_beta"] < 0)
            orl_u, plu = fisher_exact([[int((mask & kl_up).sum()), int((mask & ~kl_up).sum())], [int((~mask & kl_up).sum()), int((~mask & ~kl_up).sum())]])
            orl_d, pld = fisher_exact([[int((mask & kl_dn).sum()), int((mask & ~kl_dn).sum())], [int((~mask & kl_dn).sum()), int((~mask & ~kl_dn).sum())]])
            print(f"    {lbl:28s} {direction:13s} (n={n_rep:3d}): KD_UP n={int((mask&k_up).sum()):2d} OR={or_u:.2f} (p={pu:.2e}) | KD_DN n={int((mask&k_dn).sum()):2d} OR={or_d:.2f} (p={pdn:.2e}) | LeukAdj UP p={plu:.2e} DN p={pld:.2e}")
            hits = common[mask & (ksub["kd_p"] < 0.05)]
            if len(hits):
                print("      Overlap genes (kd_p<0.05):", ", ".join([f"{g}(kdLFC={ksub.loc[g,'kd_lfc']:+.2f},p={ksub.loc[g,'kd_p']:.3g},lkB={ksub.loc[g,'leuk_beta']:+.2f})" for g in hits[:15]]))

    print("\n================ 3. CROSS-ANCHOR WITH GSE63881 BLOOD AGE x CAL INTERACTION ================")
    ig = pd.read_csv(ROOT / "outputs/host04/interaction_genes.csv").set_index("feature")
    for ds, tst in [("fetal_adult_normal", "interaction_dev_vs_adult__VSMC_minus_Endo"),
                    ("fetal_adult_normal", "interaction_dev_vs_adult__ArtEC_minus_Endo"),
                    ("fetal_adult_normal", "dev_vs_adult__VSMC"),
                    ("hill2022", "interaction_infant_vs_child__VSMC_minus_Endo"),
                    ("hill2022", "interaction_infant_vs_child__ArtEC_minus_Endo")]:
        tdf = get_t(ds, tst)
        c = tdf.index.intersection(ig.index)
        r, p = spearmanr(tdf.loc[c, "log2fc"], ig.loc[c, "r"])
        print(f"  {ds:20s} {tst:45s} vs GSE63881 Age*CAL: N={len(c):5d}, Spearman r={r:+.4f} (p={p:.3g})")

    print("\n================ 4. REACTOME PATHWAY ENRICHMENT ON REPLICATED M6 VSMC_minus_Endo & ArtEC_minus_Endo ================")
    gmt_path = ROOT / "data/raw/m3_omics/reactome/ReactomePathways.gmt"
    reactome = {}
    for line in open(gmt_path):
        parts = line.strip().split("\t")
        if len(parts) >= 12:
            reactome[f"{parts[1]} {parts[0]}"] = set(parts[2:])

    for lbl in ["VSMC_minus_Endo_interaction", "ArtEC_minus_Endo_interaction", "VSMC_age"]:
        df = rep_tables[lbl]
        univ = set(df["gene"])
        for tag, gset in [("YOUNG_UP", set(df[(df["same_dir"]) & (df["hill_p"]<0.05) & (df["norm_p"]<0.05) & (df["hill_lfc"]>0)]["gene"])),
                          ("YOUNG_DN", set(df[(df["same_dir"]) & (df["hill_p"]<0.05) & (df["norm_p"]<0.05) & (df["hill_lfc"]<0)]["gene"]))]:
            prows = []
            for pname, pgenes in reactome.items():
                pg = pgenes & univ
                if len(pg) < 10 or len(pg) > 250:
                    continue
                ov = gset & pg
                if len(ov) < 3:
                    continue
                _, pval = fisher_exact([[len(ov), len(gset - pg)], [len(pg - gset), len(univ - gset - pg)]], alternative="greater")
                prows.append((pname, len(ov), len(pg), pval, ",".join(sorted(ov)[:8])))
            if prows:
                pdf = pd.DataFrame(prows, columns=["pathway", "overlap", "size", "p", "genes"]).sort_values("p")
                pdf["q"] = multipletests(pdf["p"], method="fdr_bh")[1]
                pdf.to_csv(OUT / f"reactome_{lbl}_{tag}.csv", index=False)
                print(f"\n  Reactome {lbl} {tag} (gene_set={len(gset)}, q<0.05={(pdf['q']<0.05).sum()}):")
                print(pdf.head(10)[["pathway", "overlap", "size", "p", "q", "genes"]].to_string(index=False))

    print("\n================ 5. DEEP CONFOUNDER & BIOLOGICAL AUDIT OF KEY REPLICATED + PRESPECIFIED + GWAS GENES ================")
    spotlight = [
        # Elastin / ECM / Coronary lamina
        "ELN", "FBLN5", "FBN1", "LOX", "LOXL1", "MMP2", "MMP9", "MMP14", "TIMP1", "TIMP2", "TIMP3",
        "TGFBR1", "TGFBR2", "TGFB1", "TGFB2", "SMAD3", "SKIL",
        # VSMC contractile maturation & barrier
        "ACTA2", "MYH11", "TAGLN", "CNN1", "PROCR", "TSPAN12", "FLNA",
        # Plasma cell / Immune homing / FcRn / Complement
        "CXCL12", "CXCR4", "CCL19", "CCL21", "VCAM1", "ICAM1", "SELE", "ACKR1",
        "FCGRT", "FCGR2A", "CD55", "CD59", "CD46", "CFH", "C3", "IL1R1", "IL1RAP", "IL1RN",
        # KD GWAS loci + Calcium/NFAT
        "ITPKC", "CASP3", "BLK", "CD40", "ORAI1", "STIM1", "NFATC1", "NFATC2", "NFATC3", "NFATC4", "CD48", "FAM167A", "NMNAT2", "HLA-DPA1", "HLA-DQB2",
        # Top unbiased replicated VSMC_minus_Endo hits
    ]
    # Add top 15 unbiased replicated VSMC_minus_Endo & ArtEC_minus_Endo hits
    for lbl in ["VSMC_minus_Endo_interaction", "ArtEC_minus_Endo_interaction"]:
        df = rep_tables[lbl]
        top_u = df[(df["same_dir"]) & (df["hill_p"]<0.01) & (df["norm_p"]<0.01)].sort_values("fisher_comb_score", ascending=False)["gene"].head(12).tolist()
        for g in top_u:
            if g not in spotlight:
                spotlight.append(g)

    aud = audit_hill2022_confounders(spotlight, pb_h, meta_h)
    # Merge with Normal Fetal/Adult, Sim2021, Spatial RCA, Valve OFT, and GSE64486 KD Coronary DE!
    n_ve = get_t("fetal_adult_normal", "interaction_dev_vs_adult__VSMC_minus_Endo")
    n_ae = get_t("fetal_adult_normal", "interaction_dev_vs_adult__ArtEC_minus_Endo")
    n_vsmc = get_t("fetal_adult_normal", "dev_vs_adult__VSMC")
    n_endo = get_t("fetal_adult_normal", "dev_vs_adult__endocardial_EC")
    s_vsmc = get_t("sim2021_normal", "fetal_vs_postnatal__smooth muscle cell")
    s_ch = get_t("sim2021_normal", "child_vs_adult__smooth muscle cell")

    # Compute mean expression in Normal Valve OFT adult EC & VIC, and Spatial RCA VSMC & ArtEC
    v_ec_cols = meta_v[(meta_v["age_bin"]=="adult_valve") & (meta_v["cell_type"]=="endothelial cell")]["_grp"].tolist()
    v_vic_cols = meta_v[(meta_v["age_bin"]=="adult_valve") & (meta_v["cell_type"]=="valve interstitial cell")]["_grp"].tolist()

    extra = []
    for g in aud["gene"]:
        r = {"gene": g}
        if g in n_ve.index:
            r["norm_VE_lfc"] = n_ve.loc[g, "log2fc"]; r["norm_VE_q"] = round(float(n_ve.loc[g, "q_welch"]), 4)
        if g in n_ae.index:
            r["norm_AE_lfc"] = n_ae.loc[g, "log2fc"]; r["norm_AE_q"] = round(float(n_ae.loc[g, "q_welch"]), 4)
        if g in n_vsmc.index:
            r["norm_VSMC_dev"] = n_vsmc.loc[g, "mean_a"]; r["norm_VSMC_ad"] = n_vsmc.loc[g, "mean_b"]
        if g in n_endo.index:
            r["norm_Endo_dev"] = n_endo.loc[g, "mean_a"]; r["norm_Endo_ad"] = n_endo.loc[g, "mean_b"]
        if g in s_vsmc.index:
            r["sim_VSMC_fetal"] = s_vsmc.loc[g, "mean_a"]; r["sim_VSMC_post"] = s_vsmc.loc[g, "mean_b"]
        if g in s_ch.index:
            r["sim_VSMC_child"] = s_ch.loc[g, "mean_a"]; r["sim_VSMC_adult"] = s_ch.loc[g, "mean_b"]
        if g in pb_r.index:
            r["RCA_VSMC"] = round(float(pb_r.loc[g, "RCA|blood vessel smooth muscle cell"]), 2)
            r["RCA_ArtEC"] = round(float(pb_r.loc[g, "RCA|endothelial cell of artery"]), 2)
        if g in pb_v.index and v_ec_cols:
            r["Valve_EC"] = round(float(pb_v.loc[g, v_ec_cols].mean()), 2)
            r["Valve_VIC"] = round(float(pb_v.loc[g, v_vic_cols].mean()), 2) if v_vic_cols else np.nan
        if g in kd_de.index:
            r["KD_lfc"] = kd_de.loc[g, "kd_lfc"]; r["KD_p"] = round(float(kd_de.loc[g, "kd_p"]), 4)
            r["KD_leukB"] = kd_de.loc[g, "leuk_beta"]; r["KD_leukP"] = round(float(kd_de.loc[g, "leuk_p"]), 4)
        extra.append(r)

    full_aud = aud.merge(pd.DataFrame(extra), on="gene", how="left")
    full_aud.to_csv(OUT / "m6_spotlight_confounder_audit.csv", index=False)

    show_cols = ["gene", "VSMC_inf", "VSMC_ch", "VSMC_chdOnly_old", "Endo_inf", "Endo_ch", "VSMC_Endo_lfc_chdOnly", "VSMC_Endo_p_chdOnly", "VSMC_Endo_p_ncAdj", "norm_VE_lfc", "norm_VE_q", "RCA_VSMC", "Valve_EC", "KD_lfc", "KD_p", "KD_leukB"]
    avail = [c for c in show_cols if c in full_aud.columns]
    print(full_aud[avail].to_string(index=False))

if __name__ == "__main__":
    main()
