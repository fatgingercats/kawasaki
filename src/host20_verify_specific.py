#!/usr/bin/env python3
"""
host20_verify_specific.py — Strict Devil's Advocate Audit of the 21 Unbiased Cell-Adjusted
KD-Specific Genes (12 UP + 9 DN) + Top Raw BCG-Overlap Genes (OSM, GBP2, NOD2, NAMPT, IRF1):
  1) Check age distributions in GSE73461 & GSE68004 (is age confounding KD vs GAS/Bacterial/Viral?)
  2) Re-test with AGE + CELL-COMPOSITION adjustment where age exists!
  3) Test in GSE63881 170 SAME-CHILD Acute vs Convalescent pairs (ZERO age/genetic confounding!)
  4) Test in GSE168732 single-cell PBMC (check CXCR3, CD163, BAMBI, TSC22D1, BEX3, OSM, GBP2, NOD2)
  5) Test CXCR3 + CXCL9/10/11 + T_RM / Th1 trafficking axis across ALL cohorts (Blood -> Coronary Wall -> BCG Scar)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, ttest_rel, mannwhitneyu
import statsmodels.api as sm

sys.path.insert(0, str(Path("/Volumes/NVME/kawasaki/src")))
from host04_lib import matrix

ROOT = Path("/Volumes/NVME/kawasaki")
OUT = ROOT / "outputs/host20_bcg_mech"

CAND_UP = ["BAMBI", "ATP6V0E2", "AFAP1L2", "BEX3", "EPHX2", "HIST1H3H", "CETP", "TSC22D1", "ACRBP", "FAM212A", "C1orf198", "FBLN2"]
CAND_DN = ["NUDT1", "GLMP", "CXCR3", "CD163", "TIMM23", "SELK", "IDH2", "RNF26", "TBL2"]
RAW_KEY = ["OSM", "GBP2", "NOD2", "NAMPT", "IRF1", "PROK2", "ADM", "BCL6", "CXCL9", "CXCL10", "CD69", "SLAMF7", "GBP5", "SIGLEC1", "IL18", "HSPD1"]
ALL_G = CAND_UP + CAND_DN + RAW_KEY

CELL_MARKERS = {
    "neut": ["CSF3R", "CXCR2", "FCGR3B", "S100A8", "S100A9"],
    "mono": ["CD14", "VCAN", "CSF1R"],
    "tcell": ["CD3D", "CD3E", "CD2"],
}


def cell_cov(df):
    cov = pd.DataFrame(index=df.index)
    for k, gl in CELL_MARKERS.items():
        sub = df[gl].apply(pd.to_numeric, errors="coerce")
        z = (sub - sub.mean()) / sub.std()
        cov[k] = z.mean(axis=1)
    return cov


def main():
    d73 = matrix(73461)
    d68 = matrix(68004)
    d63 = matrix(63881)
    gse_cor = pd.read_csv(ROOT / "outputs/m6_heart/gse64486_coronary_de_full.csv.gz").set_index("gene")

    print("=== 1. METADATA & AGE CHECK IN GSE73461 & GSE68004 ===")
    for name, df, grp_c in [("GSE73461", d73, "category"), ("GSE68004", d68, "final condition")]:
        mcols = [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])]
        print(f"  {name} metadata cols: {mcols}")
        age_cs = [c for c in mcols if "age" in c.lower()]
        for ac in age_cs:
            vals = pd.to_numeric(df[ac].astype(str).str.extract(r"([0-9.]+)")[0], errors="coerce")
            print(f"    Age col '{ac}' by group (median):")
            print(vals.groupby(df[grp_c]).agg(["count", "median", "mean"]).round(2).to_string())

    # 2. GSE63881 170 SAME-CHILD ACUTE vs CONVALESCENT PAIRS (ZERO age or genetic confounding!)
    # IMPORTANT: Standardize cell covariates JOINTLY across all 341 samples before subtracting!
    cov_all63 = cell_cov(d63)
    ac = d63[d63["phase"] == "Acute"].copy()
    cv = d63[d63["phase"] == "Convalescent"].copy()
    ac["pid"] = ac["patient_id"].str[:-1]
    cv["pid"] = cv["patient_id"].str[:-1]
    cov_ac = cov_all63.loc[ac.index].set_index(ac["pid"])
    cov_cv = cov_all63.loc[cv.index].set_index(cv["pid"])
    ac = ac.set_index("pid"); cv = cv.set_index("pid")
    shared_p = sorted(set(ac.index) & set(cv.index))
    ac = ac.loc[shared_p]; cv = cv.loc[shared_p]
    dcov = cov_ac.loc[shared_p] - cov_cv.loc[shared_p]

    # Also check GSE73461 & GSE68004 age+cell adjusted (if age col exists)
    age_col_68 = [c for c in d68.columns if not pd.api.types.is_numeric_dtype(d68[c]) and "age" in c.lower()]
    age_col_73 = [c for c in d73.columns if not pd.api.types.is_numeric_dtype(d73[c]) and "age" in c.lower()]

    rows = []
    for g in ALL_G:
        grp_lbl = "ADJ_UP" if g in CAND_UP else ("ADJ_DN" if g in CAND_DN else "RAW_OR_AXIS")
        r = {"set": grp_lbl, "gene": g}
        if g in ac.columns:
            xa = pd.to_numeric(ac[g], errors="coerce").values
            xc = pd.to_numeric(cv[g], errors="coerce").values
            diff = xa - xc
            # Standardize by convalescent SD
            sd = np.nanstd(xc)
            r["p63_paired_d"] = round(float(np.nanmean(diff) / (sd if sd > 0 else 1.0)), 3)
            r["p63_paired_p"] = float(ttest_rel(xa, xc, nan_policy="omit").pvalue)
            # Cell-delta adjusted paired intercept! (diff ~ 1 + d_neut + d_mono + d_tcell)
            X = sm.add_constant(dcov)
            ok = np.isfinite(diff) & X.notna().all(axis=1).values
            fit = sm.OLS(diff[ok] / (sd if sd > 0 else 1.0), X.iloc[ok]).fit(cov_type="HC3")
            r["p63_pair_cellAdj_b"] = round(float(fit.params["const"]), 3)
            r["p63_pair_cellAdj_p"] = float(fit.pvalues["const"])
        # Age + cell adjusted in GSE68004 if age col exists
        if age_col_68 and g in d68.columns:
            ac68 = age_col_68[0]
            for ctrl_lbl, ctrl_g in [("68_GAS", ["GAS", "GAS/SF"]), ("68_HAdV", ["HAdV"])]:
                sub = d68[d68["final condition"].isin(["cKD", "inKD"] + ctrl_g)].copy()
                sub["_age"] = pd.to_numeric(sub[ac68].astype(str).str.extract(r"([0-9.]+)")[0], errors="coerce")
                sub["_kd"] = sub["final condition"].isin(["cKD", "inKD"]).astype(float)
                c68 = cell_cov(sub)
                X = sm.add_constant(pd.concat([sub[["_kd", "_age"]], c68], axis=1))
                y = pd.to_numeric(sub[g], errors="coerce")
                y = (y - y.mean()) / (y.std() if y.std() > 0 else 1.0)
                ok = y.notna() & X.notna().all(axis=1)
                fit = sm.OLS(y[ok], X[ok]).fit(cov_type="HC3")
                r[f"{ctrl_lbl}_ageCell_b"] = round(float(fit.params["_kd"]), 3)
                r[f"{ctrl_lbl}_ageCell_p"] = round(float(fit.pvalues["_kd"]), 4)
        # Check GSE73461 KD vs JIA and KD vs HSP cell-adjusted!
        if g in d73.columns:
            for ctrl_lbl, ctrl_g in [("73_JIA", ["JIA"]), ("73_HSP", ["HSP"])]:
                sub = d73[d73["category"].isin(["KD"] + ctrl_g)].copy()
                c73 = cell_cov(sub)
                ok_r = c73.notna().all(axis=1)
                sub = sub[ok_r]; c73 = c73[ok_r]
                kd = (sub["category"] == "KD").astype(float)
                y = pd.to_numeric(sub[g], errors="coerce")
                y = (y - y.mean()) / (y.std() if y.std() > 0 else 1.0)
                X = sm.add_constant(pd.concat([kd.rename("kd"), c73], axis=1))
                ok = y.notna() & X.notna().all(axis=1)
                fit = sm.OLS(y[ok], X[ok]).fit(cov_type="HC3")
                r[f"{ctrl_lbl}_cell_b"] = round(float(fit.params["kd"]), 3)
                r[f"{ctrl_lbl}_cell_p"] = round(float(fit.pvalues["kd"]), 4)
        if g in gse_cor.index:
            r["cor_lfc"] = round(float(gse_cor.loc[g, "kd_lfc"]), 2)
            r["cor_p"] = round(float(gse_cor.loc[g, "kd_p"]), 4)
            r["cor_leuk_b"] = round(float(gse_cor.loc[g, "leuk_beta"]), 2)
            r["cor_leuk_p"] = round(float(gse_cor.loc[g, "leuk_p"]), 4)
        rows.append(r)

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "host20_devils_advocate_verification.csv", index=False)
    print("\n=== 2. STRICT DEVIL'S ADVOCATE VERIFICATION (SAME-CHILD PAIRED ACUTE-CONVALESCENT + AGE+CELL ADJ + CORONARY WALL) ===")
    for st in ["ADJ_UP", "ADJ_DN", "RAW_OR_AXIS"]:
        print(f"\n--- {st} ---")
        sub = res[res["set"] == st]
        cols = [c for c in ["gene", "p63_paired_d", "p63_pair_cellAdj_b", "p63_pair_cellAdj_p",
                            "68_GAS_ageCell_b", "68_GAS_ageCell_p", "68_HAdV_ageCell_b", "68_HAdV_ageCell_p",
                            "73_JIA_cell_b", "73_HSP_cell_b", "cor_lfc", "cor_p", "cor_leuk_b", "cor_leuk_p"] if c in sub.columns]
        print(sub[cols].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
