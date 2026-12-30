#!/usr/bin/env python3
"""
host20_bcg_mechanism.py — Deep Mechanistic Dissection of the BCG-Scar Rosetta Stone:
  1) Direct KD vs Definite Bacterial, KD vs GAS, KD vs Viral, KD vs JIA/HSP contrasts
     (BOTH raw AND myeloid/neutrophil-adjusted) across GSE73461 & GSE68004.
  2) Six prespecified BCG-reactivation / trained-immunity / bystander-TRM / HSP / granuloma axes.
  3) Unbiased genome-wide search for genes concordantly HIGHER in KD than BOTH Bacterial AND Viral
     fevers after cell-composition adjustment across GSE73461 & GSE68004.
  4) Age-trajectory test across 171 acute KD children in GSE63881 (does systemic blood signal track
     the 90% -> 5.6% BCG-scar age decay, or is it flat across age -> proving local scar state?).
  5) Cross-anchoring in GSE64486 KD coronary artery walls (raw + leukocyte-adjusted).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

sys.path.insert(0, str(Path("/Volumes/NVME/kawasaki/src")))
from host04_lib import matrix

ROOT = Path("/Volumes/NVME/kawasaki")
OUT = ROOT / "outputs/host20_bcg_mech"
OUT.mkdir(parents=True, exist_ok=True)

AXES = {
    "1_HeatShock_HSP": ["HSF1", "HSPD1", "HSPE1", "HSPA1A", "HSPA1B", "HSPA6", "HSP90AA1", "HSP90AB1", "HSPB1"],
    "2_BCG_TrainedImmunity": ["NOD2", "RIPK2", "CLEC7A", "TLR2", "TLR4", "MTOR", "HIF1A", "HK2", "PFKFB3", "LDHA", "SLC2A1"],
    "3_Bystander_TRM_IL18_Skin": ["IL18", "IL18R1", "IL18RAP", "IL18BP", "IL15", "IL15RA", "IL12RB1", "CCR4", "CCR10", "SELPLG", "ITGAE", "CD69", "CXCR3"],
    "4_Antimycobact_Th1_Granuloma": ["IFNG", "STAT1", "TBX21", "CXCL9", "CXCL10", "IDO1", "GBP1", "GBP2", "GBP5", "SIGLEC1", "CD163", "MARCO", "MMP8", "MMP9", "SLAMF7"],
    "5_Inflammasome_IL1_Pyroptosis": ["IL1B", "IL1RN", "IL1R1", "IL1R2", "IL1RAP", "NLRP3", "CASP1", "CASP4", "CASP5", "GSDMD", "AIM2", "NLRC4", "PYCARD"],
    "6_Myeloid_TNF_Alarmin_Vasc": ["TNF", "TNFRSF1A", "S100A8", "S100A9", "S100A12", "HMGB1", "OSM", "IL6", "IL6R", "SOCS3", "VEGFA"],
}
CELL_MARKERS = {
    "neut": ["CSF3R", "CXCR2", "FCGR3B", "S100A8", "S100A9"],
    "mono": ["CD14", "VCAN", "CSF1R"],
    "tcell": ["CD3D", "CD3E", "CD2"],
}
KEY_GENES = sorted({g for lst in AXES.values() for g in lst})


def score_module(df, genes):
    avail = [g for g in genes if g in df.columns]
    if not avail:
        return pd.Series(np.nan, index=df.index), 0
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
    if cov_df is not None:
        X = sm.add_constant(pd.concat([xv.rename("case"), cov_df[mask]], axis=1))
    else:
        X = sm.add_constant(xv.rename("case"))
    fit = sm.OLS(yv, X).fit(cov_type="HC3")
    return float(fit.params["case"]), float(fit.pvalues["case"])


def compute_auroc(case_vals, ctrl_vals):
    a = np.asarray(case_vals, dtype=float)
    b = np.asarray(ctrl_vals, dtype=float)
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return np.nan, np.nan
    res = mannwhitneyu(a, b, alternative="two-sided")
    auc = float(res.statistic / (len(a) * len(b)))
    return auc, float(res.pvalue)


def main():
    print("Loading GSE73461, GSE68004, GSE63881 via host04_lib.matrix()...", flush=True)
    d73 = matrix(73461)
    d68 = matrix(68004)
    d63 = matrix(63881)
    print(f"  GSE73461: {d73.shape} | groups: {d73['category'].value_counts().to_dict()}")
    print(f"  GSE68004: {d68.shape} | groups: {d68['final condition'].value_counts().to_dict()}")
    print(f"  GSE63881: {d63.shape} | phases: {d63['phase'].value_counts().to_dict()}")

    # ------------------------------------------------------------------
    # PART 1: Six BCG-reactivation axes directly comparing KD vs Bacterial / Viral / JIA / HSP
    # ------------------------------------------------------------------
    contrasts_spec = [
        ("GSE73461", d73, "category", ["KD"], ["Definite Bacterial"], "KD_vs_DefBacterial"),
        ("GSE73461", d73, "category", ["KD"], ["Definite Viral"], "KD_vs_DefViral"),
        ("GSE73461", d73, "category", ["KD"], ["JIA"], "KD_vs_JIA"),
        ("GSE73461", d73, "category", ["KD"], ["HSP"], "KD_vs_HSP"),
        ("GSE73461", d73, "category", ["KD"], ["Control"], "KD_vs_Healthy"),
        ("GSE68004", d68, "final condition", ["cKD", "inKD"], ["GAS", "GAS/SF"], "KD_vs_GAS"),
        ("GSE68004", d68, "final condition", ["cKD", "inKD"], ["HAdV"], "KD_vs_HAdV"),
        ("GSE68004", d68, "final condition", ["cKD", "inKD"], ["healthy"], "KD_vs_Healthy"),
    ]

    axis_rows = []
    for gse, df, col, pos_g, neg_g, cname in contrasts_spec:
        sub = df[df[col].isin(pos_g + neg_g)].copy()
        is_kd = sub[col].isin(pos_g)
        cov = cell_covariates(sub)
        for ax_name, gl in AXES.items():
            sc, nav = score_module(sub, gl)
            auc, p_mwu = compute_auroc(sc[is_kd], sc[~is_kd])
            b_raw, p_raw = ols_contrast(sc, is_kd, None)
            b_adj, p_adj = ols_contrast(sc, is_kd, cov)
            axis_rows.append({
                "gse": gse, "contrast": cname, "n_kd": int(is_kd.sum()), "n_ctrl": int((~is_kd).sum()),
                "axis": ax_name, "n_genes": nav,
                "auroc": round(auc, 3), "p_mwu": p_mwu,
                "beta_raw": round(b_raw, 3), "p_raw": p_raw,
                "beta_cellAdj": round(b_adj, 3), "p_cellAdj": p_adj,
            })
    ax_df = pd.DataFrame(axis_rows)
    ax_df["q_cellAdj"] = multipletests(ax_df["p_cellAdj"], method="fdr_bh")[1]
    ax_df.to_csv(OUT / "bcg_axes_kd_vs_fevers.csv", index=False)

    print("\n=== PART 1: SIX BCG-REACTIVATION AXES (DIRECT KD vs BACTERIAL / VIRAL / JIA / HSP) ===")
    for cname in ["KD_vs_DefBacterial", "KD_vs_GAS", "KD_vs_DefViral", "KD_vs_HAdV", "KD_vs_JIA", "KD_vs_HSP"]:
        sub = ax_df[ax_df["contrast"] == cname]
        print(f"\n  [{cname}] ({sub.iloc[0]['gse']} n={sub.iloc[0]['n_kd']} vs {sub.iloc[0]['n_ctrl']})")
        print(sub[["axis", "auroc", "beta_raw", "p_raw", "beta_cellAdj", "p_cellAdj", "q_cellAdj"]].to_string(index=False))

    # ------------------------------------------------------------------
    # PART 2: Individual key-gene spotlight directly comparing KD vs Bacterial & Viral (raw & cell-adj)
    # ------------------------------------------------------------------
    gene_rows = []
    for gse, df, col, pos_g, neg_g, cname in [
        ("GSE73461", d73, "category", ["KD"], ["Definite Bacterial"], "KD_vs_DefBacterial"),
        ("GSE73461", d73, "category", ["KD"], ["Definite Viral"], "KD_vs_DefViral"),
        ("GSE68004", d68, "final condition", ["cKD", "inKD"], ["GAS", "GAS/SF"], "KD_vs_GAS"),
        ("GSE68004", d68, "final condition", ["cKD", "inKD"], ["HAdV"], "KD_vs_HAdV"),
    ]:
        sub = df[df[col].isin(pos_g + neg_g)].copy()
        is_kd = sub[col].isin(pos_g)
        cov = cell_covariates(sub)
        for g in KEY_GENES:
            if g not in sub.columns: continue
            y = pd.to_numeric(sub[g], errors="coerce")
            y_z = (y - y.mean()) / (y.std() if y.std() > 0 else 1.0)
            auc, p_mwu = compute_auroc(y_z[is_kd], y_z[~is_kd])
            b_raw, p_raw = ols_contrast(y_z, is_kd, None)
            b_adj, p_adj = ols_contrast(y_z, is_kd, cov)
            gene_rows.append({
                "gse": gse, "contrast": cname, "gene": g,
                "auroc": round(auc, 3), "beta_raw": round(b_raw, 3), "p_raw": p_raw,
                "beta_cellAdj": round(b_adj, 3), "p_cellAdj": p_adj,
            })
    gdf = pd.DataFrame(gene_rows)
    gdf["q_cellAdj"] = multipletests(gdf["p_cellAdj"], method="fdr_bh")[1]
    gdf.to_csv(OUT / "bcg_key_genes_kd_vs_fevers.csv", index=False)

    # Pivot to find key genes CONCORDANTLY UP in KD vs BOTH Bacterial AND Viral across BOTH cohorts!
    piv_b = gdf.pivot(index="gene", columns="contrast", values="beta_cellAdj")
    piv_p = gdf.pivot(index="gene", columns="contrast", values="p_cellAdj")
    piv_r = gdf.pivot(index="gene", columns="contrast", values="beta_raw")
    both_up = piv_b[(piv_b["KD_vs_DefBacterial"] > 0.25) & (piv_b["KD_vs_GAS"] > 0.25) &
                    (piv_b["KD_vs_DefViral"] > 0.25) & (piv_b["KD_vs_HAdV"] > 0.25)]
    print(f"\n=== PART 2: SPOTLIGHT BCG/IMMUNE GENES CONCORDANTLY HIGHER IN KD THAN *ALL FOUR* FEVER CONTROLS (Cell-Adj beta > 0.25) ===")
    if len(both_up):
        out_tbl = pd.concat([both_up.add_prefix("adjB_"), piv_p.loc[both_up.index].round(4).add_prefix("adjP_")], axis=1)
        print(out_tbl.to_string())
    else:
        print("  (none > 0.25 across all 4!) Showing top 15 by minimum cell-adjusted beta across the 4 contrasts:")
        piv_b["min_beta"] = piv_b.min(axis=1)
        top15 = piv_b.sort_values("min_beta", ascending=False).head(15)
        print(top15.to_string())

    # Also show RAW concordantly higher genes across all 4 fever controls
    print("\n  [RAW (unadjusted) top 15 spotlight genes by minimum beta across all 4 fever controls]:")
    piv_r["min_raw"] = piv_r.min(axis=1)
    print(piv_r.sort_values("min_raw", ascending=False).head(15).to_string())

    # ------------------------------------------------------------------
    # PART 3: UNBIASED GENOME-WIDE SEARCH (ALL ~20,000 GENES!) FOR KD > (BACTERIAL & VIRAL) AFTER CELL ADJUSTMENT
    # ------------------------------------------------------------------
    print("\n=== PART 3: UNBIASED GENOME-WIDE KD > (BACTERIAL & VIRAL) SCREEN (CELL-ADJUSTED) ===", flush=True)
    # Use vectorized OLS residualization (fast! <2s for 20,000 genes)
    def fast_cell_adj_screen(df, col, pos_g, neg_g):
        sub = df[df[col].isin(pos_g + neg_g)]
        is_kd = sub[col].isin(pos_g).values.astype(float)
        cov = cell_covariates(sub)
        X = np.column_stack([np.ones(len(sub)), cov.values])
        Q, _ = np.linalg.qr(X)
        # Residualize is_kd
        y_res = is_kd - Q @ (Q.T @ is_kd)
        y_norm = y_res / np.linalg.norm(y_res)
        meta_cols = set(df.columns[:25])
        num_cols = [c for c in sub.columns if c not in meta_cols and pd.api.types.is_numeric_dtype(sub[c])]
        M = sub[num_cols].values.astype(float)
        ok = np.isfinite(M).all(axis=0) & (M.std(axis=0) > 1e-8)
        M = M[:, ok]
        genes = [num_cols[i] for i in range(len(num_cols)) if ok[i]]
        # Standardize genes
        Mz = (M - M.mean(axis=0)) / M.std(axis=0)
        Mres = Mz - Q @ (Q.T @ Mz)
        m_norms = np.maximum(np.linalg.norm(Mres, axis=0), 1e-12)
        r = y_norm @ (Mres / m_norms)
        df_deg = len(sub) - X.shape[1] - 1
        from scipy.stats import t as t_dist
        t_val = r * np.sqrt(df_deg / np.maximum(1 - r * r, 1e-12))
        p_val = 2 * t_dist.sf(np.abs(t_val), df_deg)
        # Also raw Cohen's d
        m_kd = Mz[is_kd == 1].mean(axis=0)
        m_ct = Mz[is_kd == 0].mean(axis=0)
        return pd.DataFrame({"gene": genes, "r_adj": r, "p_adj": p_val, "d_raw": m_kd - m_ct}).set_index("gene")

    s_73_bac = fast_cell_adj_screen(d73, "category", ["KD"], ["Definite Bacterial"])
    s_73_vir = fast_cell_adj_screen(d73, "category", ["KD"], ["Definite Viral"])
    s_68_gas = fast_cell_adj_screen(d68, "final condition", ["cKD", "inKD"], ["GAS", "GAS/SF"])
    s_68_adv = fast_cell_adj_screen(d68, "final condition", ["cKD", "inKD"], ["HAdV"])

    common = sorted(set(s_73_bac.index) & set(s_73_vir.index) & set(s_68_gas.index) & set(s_68_adv.index))
    gw = pd.DataFrame(index=common)
    for tag, sdf in [("73_Bac", s_73_bac), ("73_Vir", s_73_vir), ("68_GAS", s_68_gas), ("68_HAdV", s_68_adv)]:
        gw[f"r_{tag}"] = sdf.loc[common, "r_adj"]
        gw[f"p_{tag}"] = sdf.loc[common, "p_adj"]
        gw[f"d_{tag}"] = sdf.loc[common, "d_raw"]
    gw["min_r_up"] = gw[["r_73_Bac", "r_73_Vir", "r_68_GAS", "r_68_HAdV"]].min(axis=1)
    gw["max_p"] = gw[["p_73_Bac", "p_73_Vir", "p_68_GAS", "p_68_HAdV"]].max(axis=1)
    gw["min_r_dn"] = gw[["r_73_Bac", "r_73_Vir", "r_68_GAS", "r_68_HAdV"]].max(axis=1)

    # Also cross-anchor with GSE64486 coronary wall!
    gse_cor = pd.read_csv(ROOT / "outputs/m6_heart/gse64486_coronary_de_full.csv.gz").set_index("gene")
    gw["cor_lfc"] = gw.index.map(gse_cor["kd_lfc"])
    gw["cor_p"] = gw.index.map(gse_cor["kd_p"])
    gw["cor_leukAdj_beta"] = gw.index.map(gse_cor["leuk_beta"])
    gw["cor_leukAdj_p"] = gw.index.map(gse_cor["leuk_p"])

    gw.to_csv(OUT / "genomewide_kd_specific_over_bac_and_vir.csv.gz", compression="gzip")

    strict_up = gw[(gw["min_r_up"] > 0) & (gw["max_p"] < 0.05)].sort_values("min_r_up", ascending=False)
    strict_dn = gw[(gw["min_r_dn"] < 0) & (gw["max_p"] < 0.05)].sort_values("min_r_dn", ascending=True)
    print(f"  Common genes tested: {len(common)}")
    print(f"  STRICT ALL-4-CONTRAST CELL-ADJ KD > (DefBac & DefVir & GAS & HAdV) at max_p<0.05: UP={len(strict_up)}, DN={len(strict_dn)}")
    print("\n  Top 25 STRICT KD-SPECIFIC UP genes (cell-adjusted higher than ALL 4 Bacterial & Viral controls!):")
    print(strict_up[["r_73_Bac", "r_73_Vir", "r_68_GAS", "r_68_HAdV", "max_p", "cor_lfc", "cor_p", "cor_leukAdj_beta", "cor_leukAdj_p"]].head(25).round(4).to_string())
    print("\n  Top 15 STRICT KD-SPECIFIC DOWN genes (cell-adjusted lower than ALL 4 controls):")
    print(strict_dn[["r_73_Bac", "r_73_Vir", "r_68_GAS", "r_68_HAdV", "max_p", "cor_lfc", "cor_p"]].head(15).round(4).to_string())

    # ------------------------------------------------------------------
    # PART 4: GSE63881 AGE-CURVE TEST (n=171 acute KD with exact age in months!)
    # Does ANY BCG-reactivation or KD-specific axis track the 90% (9-11m) -> 5.6% (>=5y) BCG-scar decay?
    # ------------------------------------------------------------------
    print("\n=== PART 4: GSE63881 ACUTE KD AGE-CURVE TEST (n=171) ===")
    ac63 = d63[d63["phase"] == "Acute"].copy()
    age_col = [c for c in ac63.columns if "age" in c.lower()][0]
    ac63["age_mo"] = pd.to_numeric(ac63[age_col].astype(str).str.extract(r"([0-9.]+)")[0], errors="coerce")
    print(f"  GSE63881 Acute age column='{age_col}', valid n={ac63['age_mo'].notna().sum()}, median={ac63['age_mo'].median():.1f}m, range={ac63['age_mo'].min():.1f}-{ac63['age_mo'].max():.1f}m")
    bins = [0, 6, 18, 36, 60, 300]
    labels = ["0-5m", "6-17m(BCG_peak)", "18-35m", "3-4y", ">=5y(BCG_low)"]
    ac63["age_bin"] = pd.cut(ac63["age_mo"], bins=bins, labels=labels, right=False)
    print("  Age bin counts:", ac63["age_bin"].value_counts().sort_index().to_dict())

    age_rows = []
    # Add top KD-specific module from Part 3 (if >=5 genes)
    test_axes = dict(AXES)
    if len(strict_up) >= 5:
        test_axes["7_Unbiased_KD_over_All4Fevers_UP"] = strict_up.head(25).index.tolist()
    for ax_name, gl in test_axes.items():
        sc, nav = score_module(ac63, gl)
        ok = sc.notna() & ac63["age_mo"].notna()
        rho, p_sp = spearmanr(ac63.loc[ok, "age_mo"], sc[ok])
        # Compare 6-17m (BCG peak ~85-90%) vs >=5y (BCG low ~5.6%)
        g_pk = sc[ac63["age_bin"] == "6-17m(BCG_peak)"]
        g_lo = sc[ac63["age_bin"] == ">=5y(BCG_low)"]
        auc_pk, p_pk = compute_auroc(g_pk, g_lo)
        r = {
            "axis": ax_name, "n_genes": nav,
            "spearman_rho_age": round(float(rho), 3), "p_spearman": round(float(p_sp), 4),
            "mean_0_5m": round(float(sc[ac63["age_bin"] == "0-5m"].mean()), 3),
            "mean_6_17m": round(float(g_pk.mean()), 3),
            "mean_18_35m": round(float(sc[ac63["age_bin"] == "18-35m"].mean()), 3),
            "mean_3_4y": round(float(sc[ac63["age_bin"] == "3-4y"].mean()), 3),
            "mean_ge5y": round(float(g_lo.mean()), 3),
            "auc_6_17m_vs_ge5y": round(float(auc_pk), 3), "p_6_17m_vs_ge5y": round(float(p_pk), 4),
        }
        age_rows.append(r)
    age_df = pd.DataFrame(age_rows)
    age_df.to_csv(OUT / "gse63881_bcg_axes_age_curve.csv", index=False)
    print(age_df.to_string(index=False))

    # ------------------------------------------------------------------
    # PART 5: GSE64486 CORONARY ARTERY WALL CHECK FOR ALL 6 BCG AXES
    # ------------------------------------------------------------------
    print("\n=== PART 5: GSE64486 KD CORONARY ARTERY WALL — BCG/HSP/TRAINED-IMMUNITY GENES ===")
    cor_rows = []
    for ax_name, gl in AXES.items():
        for g in gl:
            if g in gse_cor.index:
                r = gse_cor.loc[g]
                cor_rows.append({
                    "axis": ax_name, "gene": g,
                    "kd_lfc": round(float(r["kd_lfc"]), 3), "kd_p": round(float(r["kd_p"]), 4),
                    "unt_lfc": round(float(r["unt_lfc"]), 3), "unt_p": round(float(r["unt_p"]), 4),
                    "leukAdj_beta": round(float(r["leuk_beta"]), 3), "leukAdj_p": round(float(r["leuk_p"]), 4),
                })
    cdf = pd.DataFrame(cor_rows)
    cdf.to_csv(OUT / "gse64486_coronary_bcg_axes.csv", index=False)
    sig_cor = cdf[(cdf["kd_p"] < 0.05) | (cdf["leukAdj_p"] < 0.05)].sort_values(["axis", "kd_p"])
    print(sig_cor.to_string(index=False))


if __name__ == "__main__":
    main()
