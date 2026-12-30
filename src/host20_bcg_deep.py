#!/usr/bin/env python3
"""
host20_bcg_deep.py — Unbiased 20,751-gene KD vs (Bacterial & Viral) Specificity Screen
                   + Empirical Human BCG Trained Immunity (GSE262098: BCG vs RPMI & BCG vs LPS)
                     projected onto KD Blood (GSE73461, GSE68004, GSE63881) & Coronary Wall (GSE64486).
"""
import sys, gzip, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, t as t_dist, fisher_exact, ttest_rel
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

sys.path.insert(0, str(Path("/Volumes/NVME/kawasaki/src")))
from host04_lib import matrix

ROOT = Path("/Volumes/NVME/kawasaki")
OUT = ROOT / "outputs/host20_bcg_mech"
OUT.mkdir(parents=True, exist_ok=True)

CELL_MARKERS = {
    "neut": ["CSF3R", "CXCR2", "FCGR3B", "S100A8", "S100A9"],
    "mono": ["CD14", "VCAN", "CSF1R"],
    "tcell": ["CD3D", "CD3E", "CD2"],
}


def load_ensg_to_symbol():
    # Map ENSG -> GeneID -> Symbol using NCBI official tables on disk
    gi = pd.read_csv(ROOT / "data/raw/m3_omics/ncbi_gene/Homo_sapiens.gene_info.gz",
                     sep="\t", usecols=["GeneID", "Symbol"])
    id2sym = dict(zip(gi["GeneID"], gi["Symbol"]))
    g2e = pd.read_csv(ROOT / "data/raw/m3_omics/ncbi_gene/gene2ensembl.gz",
                      sep="\t", usecols=["#tax_id", "GeneID", "Ensembl_gene_identifier"])
    g2e = g2e[g2e["#tax_id"] == 9606]
    ens2sym = {}
    for gid, ens in zip(g2e["GeneID"], g2e["Ensembl_gene_identifier"]):
        if gid in id2sym and ens not in ens2sym:
            ens2sym[ens] = id2sym[gid]
    return ens2sym


def build_gse262098_bcg_signatures(ens2sym):
    rdir = ROOT / "data/raw/m9_bcg/gse262098_raw"
    files = sorted(rdir.glob("*.counts.gz"))
    cols = {}
    for f in files:
        name = f.name.replace(".counts.gz", "").replace("_RNAseq", "")
        # e.g. GSM8157505_exp1_d1_BCG -> exp1_d1_BCG
        short = "_".join(name.split("_")[1:])
        s = pd.read_csv(f, sep="\t", header=None, names=["ensg", "cnt"])
        s = s[s["ensg"].str.startswith("ENSG")]
        s["ensg_base"] = s["ensg"].str.split(".").str[0]
        s["sym"] = s["ensg_base"].map(ens2sym)
        s = s.dropna(subset=["sym"]).groupby("sym")["cnt"].sum()
        cols[short] = s
    cnt_df = pd.DataFrame(cols).fillna(0.0)
    # log2(CPM + 1)
    cpm = cnt_df.div(cnt_df.sum(axis=0), axis=1) * 1e6
    log_df = np.log2(cpm + 1.0)
    log_df.to_csv(OUT / "gse262098_bcg_log2cpm.csv.gz", compression="gzip")

    # Paired 3-donor contrasts: exp1, exp2, exp3
    sigs = {}
    summary_rows = []
    for name, a_pat, b_pat in [
        ("BCG_d1_vs_RPMI", ["exp1_d1_BCG", "exp2_d1_BCG", "exp3_d1_BCG"], ["exp1_d1_RPMI", "exp2_d1_RPMI", "exp3_d1_RPMI"]),
        ("BCG_d6_vs_RPMI", ["exp1_d6_BCG", "exp2_d6_BCG", "exp3_d6_BCG"], ["exp1_d6_RPMI", "exp2_d6_RPMI", "exp3_d6_RPMI"]),
        ("BCG_d6_vs_LPS_d6", ["exp1_d6_BCG", "exp2_d6_BCG", "exp3_d6_BCG"], ["exp1_d6_LPS", "exp2_d6_LPS", "exp3_d6_LPS"]),
        ("BCG_d1_vs_LPS_d1", ["exp1_d1_BCG", "exp2_d1_BCG", "exp3_d1_BCG"], ["exp1_d1_LPS", "exp2_d1_LPS", "exp3_d1_LPS"]),
    ]:
        A = log_df[a_pat].values
        B = log_df[b_pat].values
        diff = A - B
        lfc = diff.mean(axis=1)
        mean_max = np.maximum(A.mean(axis=1), B.mean(axis=1))
        _, p_rel = ttest_rel(A, B, axis=1)
        p_rel = np.where(np.isfinite(p_rel), p_rel, 1.0)
        de = pd.DataFrame({
            "gene": log_df.index, "mean_a": A.mean(axis=1), "mean_b": B.mean(axis=1),
            "lfc": lfc, "all3_pos": (diff > 0.5).all(axis=1), "all3_neg": (diff < -0.5).all(axis=1),
            "p_paired": p_rel,
        }).set_index("gene")
        # Define clean empirical UP/DN signatures (expressed >=3 log2CPM, consistent in 3/3 donors, |lfc| >= 1.5, top 100)
        up = de[(de["all3_pos"]) & (de["lfc"] >= 1.5) & (de["mean_a"] >= 3.0)].sort_values("lfc", ascending=False)
        dn = de[(de["all3_neg"]) & (de["lfc"] <= -1.5) & (de["mean_b"] >= 3.0)].sort_values("lfc", ascending=True)
        sigs[f"{name}_UP"] = up.head(100).index.tolist()
        sigs[f"{name}_DN"] = dn.head(100).index.tolist()
        de.to_csv(OUT / f"gse262098_de_{name}.csv.gz", compression="gzip")
        summary_rows.append({
            "contrast": name, "n_up_lfc1.5_3of3": len(up), "n_dn_lfc1.5_3of3": len(dn),
            "top10_up": ",".join(up.head(10).index.tolist()),
            "top10_dn": ",".join(dn.head(10).index.tolist()),
        })
    print("\n=== EMPIRICAL HUMAN BCG-TRAINED IMMUNITY SIGNATURES (GSE262098, n=3 paired human donors) ===")
    print(pd.DataFrame(summary_rows).to_string(index=False))
    return sigs


def score_module(df, genes):
    avail = [g for g in genes if g in df.columns]
    if len(avail) < 3:
        return pd.Series(np.nan, index=df.index), len(avail)
    sub = df[avail].apply(pd.to_numeric, errors="coerce")
    z = (sub - sub.mean()) / sub.std().replace(0, np.nan)
    return z.mean(axis=1), len(avail)


def cell_covariates(df):
    cov = pd.DataFrame(index=df.index)
    for k, gl in CELL_MARKERS.items():
        s, _ = score_module(df, gl)
        cov[k] = s
    return cov


def ols_contrast(y, is_case, cov_df=None):
    mask = y.notna() & is_case.notna()
    if cov_df is not None:
        mask &= cov_df.notna().all(axis=1)
    yv = y[mask].astype(float)
    xv = is_case[mask].astype(float)
    X = sm.add_constant(pd.concat([xv.rename("case"), cov_df[mask]], axis=1)) if cov_df is not None else sm.add_constant(xv.rename("case"))
    fit = sm.OLS(yv, X).fit(cov_type="HC3")
    return float(fit.params["case"]), float(fit.pvalues["case"])


def compute_auroc(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    res = mannwhitneyu(a, b, alternative="two-sided")
    return float(res.statistic / (len(a) * len(b))), float(res.pvalue)


def fast_screen(df, col, pos_g, neg_g, gene_cols):
    sub = df[df[col].isin(pos_g + neg_g)].copy()
    cov = cell_covariates(sub)
    row_ok = cov.notna().all(axis=1)
    sub = sub[row_ok]
    cov = cov[row_ok]
    is_kd = sub[col].isin(pos_g).values.astype(float)
    X = np.column_stack([np.ones(len(sub)), cov.values])
    Q, _ = np.linalg.qr(X)
    y_res = is_kd - Q @ (Q.T @ is_kd)
    y_norm = y_res / np.linalg.norm(y_res)

    M = sub[gene_cols].values.astype(np.float64)
    sd = np.nanstd(M, axis=0)
    ok = np.isfinite(M).all(axis=0) & (sd > 1e-8)
    M = M[:, ok]
    g_ok = [gene_cols[i] for i in range(len(gene_cols)) if ok[i]]
    Mz = (M - M.mean(axis=0)) / M.std(axis=0)

    # Raw Cohen's d & Welch t-test p
    kd_m = Mz[is_kd == 1]; ct_m = Mz[is_kd == 0]
    d_raw = kd_m.mean(axis=0) - ct_m.mean(axis=0)
    se_raw = np.sqrt(kd_m.var(axis=0, ddof=1) / len(kd_m) + ct_m.var(axis=0, ddof=1) / len(ct_m))
    t_raw = d_raw / np.maximum(se_raw, 1e-12)
    p_raw = 2 * t_dist.sf(np.abs(t_raw), len(sub) - 2)

    # Cell-composition adjusted partial r
    Mres = Mz - Q @ (Q.T @ Mz)
    m_norms = np.maximum(np.linalg.norm(Mres, axis=0), 1e-12)
    r_adj = y_norm @ (Mres / m_norms)
    df_deg = len(sub) - X.shape[1] - 1
    t_adj = r_adj * np.sqrt(df_deg / np.maximum(1 - r_adj * r_adj, 1e-12))
    p_adj = 2 * t_dist.sf(np.abs(t_adj), df_deg)

    return pd.DataFrame({
        "gene": g_ok, "d_raw": d_raw, "p_raw": p_raw,
        "r_adj": r_adj, "p_adj": p_adj,
    }).set_index("gene")


def main():
    ens2sym = load_ensg_to_symbol()
    bcg_sigs = build_gse262098_bcg_signatures(ens2sym)

    print("\nLoading GSE73461, GSE68004, GSE63881...", flush=True)
    d73 = matrix(73461)
    d68 = matrix(68004)
    d63 = matrix(63881)
    gse_cor = pd.read_csv(ROOT / "outputs/m6_heart/gse64486_coronary_de_full.csv.gz").set_index("gene")

    # ------------------------------------------------------------------
    # PART A: Project EMPIRICAL GSE262098 Human BCG-Trained Signatures onto KD vs Bacterial/Viral/JIA/HSP + Age + Coronary Wall
    # ------------------------------------------------------------------
    proj_rows = []
    contrasts = [
        ("GSE73461", d73, "category", ["KD"], ["Definite Bacterial"], "KD_vs_DefBacterial"),
        ("GSE73461", d73, "category", ["KD"], ["Definite Viral"], "KD_vs_DefViral"),
        ("GSE73461", d73, "category", ["KD"], ["JIA"], "KD_vs_JIA"),
        ("GSE73461", d73, "category", ["KD"], ["HSP"], "KD_vs_HSP"),
        ("GSE73461", d73, "category", ["KD"], ["Control"], "KD_vs_Healthy"),
        ("GSE68004", d68, "final condition", ["cKD", "inKD"], ["GAS", "GAS/SF"], "KD_vs_GAS"),
        ("GSE68004", d68, "final condition", ["cKD", "inKD"], ["HAdV"], "KD_vs_HAdV"),
        ("GSE68004", d68, "final condition", ["cKD", "inKD"], ["healthy"], "KD_vs_Healthy"),
    ]
    for gse, df, col, pos_g, neg_g, cname in contrasts:
        sub = df[df[col].isin(pos_g + neg_g)].copy()
        is_kd = sub[col].isin(pos_g)
        cov = cell_covariates(sub)
        for sname, gl in bcg_sigs.items():
            sc, nav = score_module(sub, gl)
            auc, pmwu = compute_auroc(sc[is_kd], sc[~is_kd])
            br, pr = ols_contrast(sc, is_kd, None)
            ba, pa = ols_contrast(sc, is_kd, cov)
            proj_rows.append({
                "gse": gse, "contrast": cname, "signature": sname, "n_genes": nav,
                "auroc": round(auc, 3), "beta_raw": round(br, 3), "p_raw": pr,
                "beta_cellAdj": round(ba, 3), "p_cellAdj": pa,
            })
    pdf = pd.DataFrame(proj_rows)
    pdf["q_cellAdj"] = multipletests(pdf["p_cellAdj"], method="fdr_bh")[1]
    pdf.to_csv(OUT / "gse262098_bcg_projection_blood.csv", index=False)

    print("\n=== PART A: EMPIRICAL HUMAN BCG-TRAINED IMMUNITY SIGNATURES IN KD vs BACTERIAL & VIRAL FEVERS ===")
    for cname in ["KD_vs_DefBacterial", "KD_vs_GAS", "KD_vs_DefViral", "KD_vs_HAdV", "KD_vs_Healthy"]:
        sub = pdf[(pdf["contrast"] == cname) & (pdf["signature"].str.endswith("_UP"))]
        print(f"\n  [{cname}] ({sub.iloc[0]['gse']})")
        print(sub[["signature", "n_genes", "auroc", "beta_raw", "p_raw", "beta_cellAdj", "p_cellAdj", "q_cellAdj"]].to_string(index=False))

    # Coronary wall enrichment of GSE262098 empirical BCG signatures!
    print("\n=== PART A2: EMPIRICAL HUMAN BCG-TRAINED SIGNATURES IN KD CORONARY ARTERY WALL (GSE64486) ===")
    cor_univ = set(gse_cor.index)
    cor_up = set(gse_cor[(gse_cor["kd_lfc"] > 1.0) & (gse_cor["kd_p"] < 0.05)].index)
    cor_leuk_up = set(gse_cor[(gse_cor["leuk_beta"] > 0.8) & (gse_cor["leuk_p"] < 0.05)].index)
    cor_bcg_rows = []
    for sname, gl in bcg_sigs.items():
        if not sname.endswith("_UP"): continue
        s_set = set(gl) & cor_univ
        for label, target in [("GSE64486_Raw_UP(lfc>1,p<0.05)", cor_up), ("GSE64486_LeukAdj_UP(b>0.8,p<0.05)", cor_leuk_up)]:
            k = len(s_set & target)
            odds, pv = fisher_exact([[k, len(s_set - target)], [len(target - s_set), len(cor_univ - s_set - target)]], alternative="greater")
            cor_bcg_rows.append({
                "bcg_sig": sname, "coronary_set": label, "sig_n": len(s_set), "cor_n": len(target),
                "overlap": k, "odds_ratio": round(odds, 2), "p_fisher": pv,
                "overlap_genes": ",".join(sorted(s_set & target)[:12]),
            })
    cbdf = pd.DataFrame(cor_bcg_rows)
    cbdf.to_csv(OUT / "gse262098_bcg_coronary_enrichment.csv", index=False)
    print(cbdf.to_string(index=False))

    # ------------------------------------------------------------------
    # PART B: FIXED UNBIASED 20,751-GENE KD > (ALL 4 BACTERIAL & VIRAL FEVERS) SCREEN!
    # ------------------------------------------------------------------
    # Identify true gene columns properly (exclude metadata columns present before gene columns)
    meta73 = {c for c in d73.columns if not pd.api.types.is_numeric_dtype(d73[c])}
    meta68 = {c for c in d68.columns if not pd.api.types.is_numeric_dtype(d68[c])}
    gene_cols = sorted((set(d73.columns) - meta73) & (set(d68.columns) - meta68))
    print(f"\n=== PART B: UNBIASED GENOME-WIDE SCREEN ({len(gene_cols)} shared genes!) ===", flush=True)

    s_73_bac = fast_screen(d73, "category", ["KD"], ["Definite Bacterial"], gene_cols)
    s_73_vir = fast_screen(d73, "category", ["KD"], ["Definite Viral"], gene_cols)
    s_68_gas = fast_screen(d68, "final condition", ["cKD", "inKD"], ["GAS", "GAS/SF"], gene_cols)
    s_68_adv = fast_screen(d68, "final condition", ["cKD", "inKD"], ["HAdV"], gene_cols)

    common = sorted(set(s_73_bac.index) & set(s_73_vir.index) & set(s_68_gas.index) & set(s_68_adv.index))
    gw = pd.DataFrame(index=common)
    for tag, sdf in [("73_Bac", s_73_bac), ("73_Vir", s_73_vir), ("68_GAS", s_68_gas), ("68_HAdV", s_68_adv)]:
        gw[f"d_{tag}"] = sdf.loc[common, "d_raw"]
        gw[f"pr_{tag}"] = sdf.loc[common, "p_raw"]
        gw[f"r_{tag}"] = sdf.loc[common, "r_adj"]
        gw[f"pa_{tag}"] = sdf.loc[common, "p_adj"]

    gw["min_d_raw"] = gw[["d_73_Bac", "d_73_Vir", "d_68_GAS", "d_68_HAdV"]].min(axis=1)
    gw["max_p_raw"] = gw[["pr_73_Bac", "pr_73_Vir", "pr_68_GAS", "pr_68_HAdV"]].max(axis=1)
    gw["min_r_adj"] = gw[["r_73_Bac", "r_73_Vir", "r_68_GAS", "r_68_HAdV"]].min(axis=1)
    gw["max_r_adj"] = gw[["r_73_Bac", "r_73_Vir", "r_68_GAS", "r_68_HAdV"]].max(axis=1)
    gw["max_p_adj"] = gw[["pa_73_Bac", "pa_73_Vir", "pa_68_GAS", "pa_68_HAdV"]].max(axis=1)
    gw["cor_lfc"] = gw.index.map(gse_cor["kd_lfc"])
    gw["cor_p"] = gw.index.map(gse_cor["kd_p"])
    gw["cor_leuk_b"] = gw.index.map(gse_cor["leuk_beta"])
    gw["cor_leuk_p"] = gw.index.map(gse_cor["leuk_p"])
    gw["in_BCG_d6_UP"] = gw.index.isin(bcg_sigs["BCG_d6_vs_RPMI_UP"])
    gw["in_BCG_vs_LPS_UP"] = gw.index.isin(bcg_sigs["BCG_d6_vs_LPS_d6_UP"])

    # Also compute GSE63881 acute age correlation for top genes
    ac63 = d63[d63["phase"] == "Acute"].copy()
    age_col = [c for c in ac63.columns if "age" in c.lower()][0]
    age_mo = pd.to_numeric(ac63[age_col].astype(str).str.extract(r"([0-9.]+)")[0], errors="coerce")

    gw.to_csv(OUT / "genomewide_kd_specific_over_bac_and_vir.csv.gz", compression="gzip")

    raw_up = gw[(gw["min_d_raw"] > 0) & (gw["max_p_raw"] < 0.05)].sort_values("min_d_raw", ascending=False)
    adj_up = gw[(gw["min_r_adj"] > 0) & (gw["max_p_adj"] < 0.05)].sort_values("min_r_adj", ascending=False)
    adj_dn = gw[(gw["max_r_adj"] < 0) & (gw["max_p_adj"] < 0.05)].sort_values("max_r_adj", ascending=True)

    print(f"  Common genes tested: {len(common)}")
    print(f"  RAW KD > ALL 4 (DefBac, DefVir, GAS, HAdV) at max_p<0.05: UP = {len(raw_up)}")
    print(f"  CELL-ADJ KD > ALL 4 (DefBac, DefVir, GAS, HAdV) at max_p<0.05: UP = {len(adj_up)}, DN = {len(adj_dn)}")

    # Add age_rho in GSE63881 to adj_up and raw_up top hits
    for lbl, sub in [("CELL-ADJUSTED KD-SPECIFIC UP (ALL 4 FEVERS p<0.05)", adj_up.head(25)),
                     ("CELL-ADJUSTED KD-SPECIFIC DOWN (ALL 4 FEVERS p<0.05)", adj_dn.head(15)),
                     ("RAW (UNADJUSTED) KD-SPECIFIC UP (TOP 20)", raw_up.head(20))]:
        sub = sub.copy()
        rhos, prhos = [], []
        for g in sub.index:
            if g in ac63.columns:
                v = pd.to_numeric(ac63[g], errors="coerce")
                ok = v.notna() & age_mo.notna()
                r, p = spearmanr(age_mo[ok], v[ok])
                rhos.append(round(float(r), 3)); prhos.append(round(float(p), 4))
            else:
                rhos.append(np.nan); prhos.append(np.nan)
        sub["age_rho_63881"] = rhos
        sub["age_p_63881"] = prhos
        print(f"\n  === {lbl} ===")
        cols_show = ["r_73_Bac", "r_73_Vir", "r_68_GAS", "r_68_HAdV", "max_p_adj", "cor_lfc", "cor_p", "age_rho_63881", "in_BCG_d6_UP", "in_BCG_vs_LPS_UP"]
        if "RAW" in lbl:
            cols_show = ["d_73_Bac", "d_73_Vir", "d_68_GAS", "d_68_HAdV", "max_p_raw", "cor_lfc", "cor_p", "age_rho_63881", "in_BCG_d6_UP", "in_BCG_vs_LPS_UP"]
        print(sub[cols_show].round(4).to_string())

    # Check if BCG_d6_vs_LPS_d6 UP or BCG_d6_vs_RPMI UP enriches in KD-specific raw/adj genes!
    print("\n=== PART C: FISHER OVERLAP (EMPIRICAL BCG SIGNATURES vs UNBIASED KD-SPECIFIC GENES) ===")
    u_set = set(common)
    for kd_lbl, kd_set in [("KD_RAW_UP_ALL4", set(raw_up.index)), ("KD_CELLADJ_UP_ALL4", set(adj_up.index))]:
        for sname in ["BCG_d1_vs_RPMI_UP", "BCG_d6_vs_RPMI_UP", "BCG_d6_vs_LPS_d6_UP", "BCG_d1_vs_LPS_d1_UP"]:
            bs = set(bcg_sigs[sname]) & u_set
            k = len(kd_set & bs)
            odds, pv = fisher_exact([[k, len(bs - kd_set)], [len(kd_set - bs), len(u_set - bs - kd_set)]], alternative="greater")
            print(f"  {kd_lbl:18s} (n={len(kd_set):4d}) ∩ {sname:20s} (n={len(bs):3d}) -> k={k:2d}, OR={odds:5.2f}, p={pv:.4g} | {sorted(kd_set & bs)[:8]}")


if __name__ == "__main__":
    main()
