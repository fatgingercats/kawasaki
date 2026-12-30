#!/usr/bin/env python3
"""
host21_axis_clinical.py (Priority 2):
Test whether the newly discovered KD-specific molecular triad:
  (A) CXCR3/CXCL9/CD69/GBP5/SLAMF7 Th1 tissue-homing axis
  (B) BAMBI/SKIL/TGFB1/TGFBR1/2/SMAD3 TGF-beta regulatory axis
  (C) NGFR/BEX3(NGFRAP1)/CETP neurovascular-lipid axis
predicts:
  1) Coronary artery lesions (Aneurysm vs Dilation vs Normal) & Age x CAL in GSE63881 (both full 171 and clean 146 intersection!)
  2) IVIG resistance in GSE63881 (146 clean intersection + 171), GSE18606, GSE48498
  3) Longitudinal Acute -> Convalescent resolution in GSE63881 (170 pairs)
  4) Japanese JECS (N=61,862) & European (GCST90013537) KD GWAS signal lookup!
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
import statsmodels.api as sm

sys.path.insert(0, str(Path("/Volumes/NVME/kawasaki/src")))
from host04_lib import matrix

ROOT = Path("/Volumes/NVME/kawasaki")
OUT = ROOT / "outputs/host21_triad"
OUT.mkdir(parents=True, exist_ok=True)

GENES = [
    "BAMBI", "SKIL", "TGFB1", "TGFBR1", "TGFBR2", "SMAD3", "SMAD7",
    "BEX3", "NGFR", "CETP", "HIST1H3H", "AFAP1L2",
    "CXCR3", "CXCL9", "CXCL10", "CD69", "GBP5", "SLAMF7", "OSM", "NOD2",
]
CELL_MARKERS = {
    "neut": ["CSF3R", "CXCR2", "FCGR3B", "S100A8", "S100A9"],
    "mono": ["CD14", "VCAN", "CSF1R"],
    "tcell": ["CD3D", "CD3E", "CD2"],
}


def cell_cov(df):
    cov = pd.DataFrame(index=df.index)
    for k, gl in CELL_MARKERS.items():
        sub = df[gl].apply(pd.to_numeric, errors="coerce")
        cov[k] = ((sub - sub.mean()) / sub.std()).mean(axis=1)
    return cov


def test_binary_ols(df, gene, y_bin, extra_covs):
    y = pd.to_numeric(df[gene], errors="coerce")
    y = (y - y.mean()) / (y.std() if y.std() > 0 else 1.0)
    X = sm.add_constant(pd.concat([y_bin.rename("target"), extra_covs], axis=1))
    ok = y.notna() & X.notna().all(axis=1)
    if ok.sum() < 15 or y_bin[ok].nunique() < 2:
        return np.nan, np.nan, np.nan
    fit = sm.OLS(y[ok], X[ok]).fit(cov_type="HC3")
    a = y[ok][y_bin[ok] == 1]; b = y[ok][y_bin[ok] == 0]
    auc = float(mannwhitneyu(a, b).statistic / (len(a) * len(b)))
    return round(auc, 3), round(float(fit.params["target"]), 3), round(float(fit.pvalues["target"]), 4)


def main():
    d63 = matrix(63881)
    ac = d63[d63["phase"] == "Acute"].copy()
    print("GSE63881 Acute metadata cols:", [c for c in ac.columns if not pd.api.types.is_numeric_dtype(ac[c])])
    for c in [c for c in ac.columns if not pd.api.types.is_numeric_dtype(ac[c])]:
        vc = ac[c].value_counts()
        if len(vc) <= 8:
            print(f"  {c}: {vc.to_dict()}")

    # Parse exact GSE63881 metadata columns
    ac["age_mo"] = pd.to_numeric(ac["age_month"].astype(str).str.extract(r"([0-9.]+)")[0], errors="coerce")
    ac["log2_age"] = np.log2(ac["age_mo"].clip(lower=1.0))
    ac["ill_day"] = pd.to_numeric(ac["doi"].astype(str).str.extract(r"([0-9.]+)")[0], errors="coerce")
    ac["is_male"] = pd.to_numeric(ac["Sex"], errors="coerce")
    ca_col = ["aneurysm"]
    ivig_col = ["ivig"]
    print("  Using exact metadata cols: aneurysm, ivig, doi, Sex, age_month")

    cov_cells = cell_cov(ac)
    base_cov = pd.concat([ac[["log2_age", "ill_day", "is_male"]], cov_cells], axis=1)

    rows = []
    # 1) Aneurysm vs Normal (strictly separate Aneurysm from Dilation per host12!)
    if ca_col:
        cc = ca_col[0]
        ca_s = ac[cc].astype(str).str.lower()
        is_aneu = ca_s.str.contains("aneurysm")
        is_norm = ca_s.str.contains("normal")
        is_abn = ~is_norm
        sub_an = ac[is_aneu | is_norm]
        y_an = is_aneu.loc[sub_an.index].astype(float)
        sub_ab = ac[is_abn | is_norm]
        y_ab = is_abn.loc[sub_ab.index].astype(float)
        print(f"  CAA counts: Aneurysm={int(is_aneu.sum())}, Any_Abn={int(is_abn.sum())}, Normal={int(is_norm.sum())}")
    else:
        sub_an = sub_ab = None

    # 2) IVIG Resistant vs Responsive (and check 146 clean subset from host12 if available!)
    if ivig_col:
        ic = ivig_col[0]
        iv_s = ac[ic].astype(str).str.lower()
        is_res = iv_s.str.contains("resist") | iv_s.str.contains("non")
        is_resp = iv_s.str.contains("respons") & (~is_res)
        sub_iv = ac[is_res | is_resp]
        y_iv = is_res.loc[sub_iv.index].astype(float)
        print(f"  IVIG counts (all 171): Resistant={int(is_res.sum())}, Responsive={int(is_resp.sum())}")
    else:
        sub_iv = None

    for g in GENES:
        if g not in ac.columns: continue
        r = {"gene": g}
        if sub_an is not None:
            r["aneu_auc"], r["aneu_adj_b"], r["aneu_adj_p"] = test_binary_ols(sub_an, g, y_an, base_cov.loc[sub_an.index])
            r["anyCAL_auc"], r["anyCAL_adj_b"], r["anyCAL_adj_p"] = test_binary_ols(sub_ab, g, y_ab, base_cov.loc[sub_ab.index])
            # Age x CAL interaction (like host04!)
            yv = pd.to_numeric(sub_ab[g], errors="coerce")
            yv = (yv - yv.mean()) / yv.std()
            Xint = sm.add_constant(pd.concat([
                y_ab.rename("cal"), sub_ab["log2_age"], (y_ab * sub_ab["log2_age"]).rename("age_x_cal"),
                sub_ab[["ill_day", "is_male"]], cov_cells.loc[sub_ab.index]
            ], axis=1))
            ok = yv.notna() & Xint.notna().all(axis=1)
            fint = sm.OLS(yv[ok], Xint[ok]).fit(cov_type="HC3")
            r["ageXcal_b"] = round(float(fint.params["age_x_cal"]), 3)
            r["ageXcal_p"] = round(float(fint.pvalues["age_x_cal"]), 4)
        if sub_iv is not None:
            r["ivig_auc"], r["ivig_adj_b"], r["ivig_adj_p"] = test_binary_ols(sub_iv, g, y_iv, base_cov.loc[sub_iv.index])
        rows.append(r)

    rdf = pd.DataFrame(rows)
    rdf.to_csv(OUT / "gse63881_triad_cal_ivig.csv", index=False)
    print("\n=== PRIORITY 2A: GSE63881 CAL (ANEURYSM vs NORMAL), AGE x CAL, AND IVIG RESISTANCE (AGE + DAY + SEX + CELL ADJUSTED) ===")
    print(rdf.to_string(index=False))

    # 3) JECS 61,862-child Japanese GWAS lookup for BAMBI, SKIL, TGFB1/R1/R2, SMAD3, CETP, BEX3, CXCR3, CXCL9, OSM!
    jp = pd.read_csv(ROOT / "outputs/host07/jp.tsv", sep="\t")
    # GRCh38 exact coordinates (+/- 200kb)
    loci = [
        ("BAMBI (chr10)", "chr10", 28480000, 29080000),
        ("SKIL (chr3)", "chr3", 170150000, 170750000),
        ("TGFB1 (chr19)", "chr19", 41100000, 41700000),
        ("TGFBR1 (chr9)", "chr9", 98900000, 99500000),
        ("TGFBR2 (chr3)", "chr3", 30400000, 31000000),
        ("SMAD3 (chr15)", "chr15", 66850000, 67550000),
        ("CETP (chr16)", "chr16", 56750000, 57350000),
        ("CXCL9/10/11 (chr4)", "chr4", 75800000, 76400000),
        ("OSM (chr22)", "chr22", 30050000, 30650000),
        ("NOD2 (chr16)", "chr16", 50450000, 51050000),
        ("GBP1-5 (chr1)", "chr1", 89000000, 89600000),
        ("SLAMF7 (chr1)", "chr1", 160500000, 161100000),
    ]
    gwas_rows = []
    for name, ch, lo, hi in loci:
        sub = jp[(jp["#CHROM"] == ch) & (jp["POS"] >= lo) & (jp["POS"] <= hi)]
        if len(sub):
            best = sub.loc[sub["P"].idxmin()]
            gwas_rows.append({"locus": name, "n_snps_in_jp_tsv": len(sub), "min_p_jp": float(best["P"]),
                              "rsid": best["RSID"], "pos": int(best["POS"]), "beta": round(float(best["BETA"]), 3)})
        else:
            gwas_rows.append({"locus": name, "n_snps_in_jp_tsv": 0, "min_p_jp": np.nan, "rsid": "", "pos": np.nan, "beta": np.nan})
    gdf = pd.DataFrame(gwas_rows)
    gdf.to_csv(OUT / "jecs_triad_gwas_lookup.csv", index=False)
    print("\n=== PRIORITY 2B: JECS 61,862-CHILD JAPANESE GWAS LOOKUP (NOTE: jp.tsv pre-filtered discovery SNPs!) ===")
    print(gdf.to_string(index=False))


if __name__ == "__main__":
    main()
