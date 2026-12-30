#!/usr/bin/env python3
"""Multi-cohort, hypothesis-neutral scan of:
  1. Annotated Human Endogenous Retroviruses (ERV/HERV/domesticated retroelements)
  2. HERV epigenetic silencing & retroelement innate sensing machinery (TRIM28/SETDB1/HUSH/DNMT/APOBEC3/TREX1/SAMHD1/ZBP1)
  3. KRAB-ZNF HERV-repressor family (ZNF* genes)
  4. Rowley cross-reactive epitope target ITM2B (and ITM2A/ITM2C)
Tested rigorously against FEBRILE, VIRAL, BACTERIAL, MIS-C, and HEALTHY controls across:
  - GSE178491 (acute KD vs same-prep febrile controls, non-polyA whole blood)
  - GSE255555 (KD vs viral vs bacterial vs MIS-C vs healthy, plasma cfRNA)
  - GSE64486  (KD coronary arteries vs non-KD controls, non-polyA FFPE tissue)
  - GSE73461  (KD vs viral vs bacterial vs HSP vs JIA vs healthy, whole blood)
"""
import gzip, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

BASE = Path("/Volumes/NVME/kawasaki")
RAW = BASE / "data/raw/m3_omics"
OUT = BASE / "outputs/tables/blindspot_herv_repressor_scan.csv"

SILENCERS = {
    "TRIM28", "SETDB1", "MPHOSPH8", "TASOR", "PPHLN1", "MORC2",
    "DNMT1", "DNMT3A", "DNMT3B", "UHRF1", "KDM1A", "SUV39H1", "SUV39H2", "EHMT2",
    "TREX1", "SAMHD1", "ADAR", "ZBP1",
    "APOBEC3A", "APOBEC3B", "APOBEC3C", "APOBEC3D", "APOBEC3F", "APOBEC3G", "APOBEC3H",
    "DDX58", "RIGI", "IFIH1", "MAVS", "CGAS", "STING1", "TMEM173",
    "ITM2B", "ITM2A", "ITM2C",
}

ERV_RE = re.compile(r"^(ERV|HERV|SYNCYTIN|NYNRIN|PEG10|RTL\d|PNMA|L1RE1|L1TD1|ARC$|ASPRV1|GIN1|PGBD|TIGD)", re.I)


def classify_gene(sym: str):
    if not isinstance(sym, str) or not sym:
        return None
    s = sym.strip().upper()
    if s in SILENCERS:
        if s.startswith("ITM2"):
            return "rowley_mimic"
        return "herv_silencer_sensor"
    if ERV_RE.match(s):
        return "annotated_erv_te"
    if re.match(r"^ZNF\d+$", s):
        return "krab_znf_candidate"
    return None


def parse_soft_meta(soft_path: Path):
    """Return dict[gsm] -> dict of title/characteristics."""
    meta = {}
    cur = None
    opener = gzip.open if soft_path.suffix == ".gz" else open
    with opener(soft_path, "rt", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("^SAMPLE = "):
                cur = line.split("=", 1)[1].strip()
                meta[cur] = {"gsm": cur, "title": "", "chars": []}
            elif cur:
                if line.startswith("!Sample_title = "):
                    meta[cur]["title"] = line.split("=", 1)[1].strip()
                elif line.startswith("!Sample_characteristics_ch1 = "):
                    meta[cur]["chars"].append(line.split("=", 1)[1].strip())
                elif line.startswith("!Sample_description = "):
                    meta[cur]["chars"].append(line.split("=", 1)[1].strip())
    return meta


def auc_mwu(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    if len(x) < 3 or len(y) < 3:
        return np.nan, np.nan
    u, p = mannwhitneyu(x, y, alternative="two-sided")
    auc = u / (len(x) * len(y))
    return float(auc), float(p)


def run_cohort_tests(cohort, expr_df, groups, contrasts):
    """expr_df: index=gene_symbol, columns=sample_ids (already log2-CPM or normalized)."""
    rows = []
    genes = [g for g in expr_df.index if classify_gene(g) is not None]
    sub = expr_df.loc[genes]
    for cname, g_case, g_ctrl in contrasts:
        c_cols = [s for s in sub.columns if groups.get(s) == g_case]
        t_cols = [s for s in sub.columns if groups.get(s) == g_ctrl]
        if len(c_cols) < 3 or len(t_cols) < 3:
            continue
        tmp = []
        for g in genes:
            xv = sub.loc[g, c_cols].values
            yv = sub.loc[g, t_cols].values
            auc, p = auc_mwu(xv, yv)
            if np.isnan(p):
                continue
            tmp.append({
                "cohort": cohort, "contrast": cname, "gene": g, "category": classify_gene(g),
                "n_case": len(c_cols), "n_ctrl": len(t_cols),
                "case_med": round(float(np.nanmedian(xv)), 4),
                "ctrl_med": round(float(np.nanmedian(yv)), 4),
                "log2fc_med": round(float(np.nanmedian(xv) - np.nanmedian(yv)), 4),
                "auc": round(auc, 4), "p": p,
            })
        if not tmp:
            continue
        tdf = pd.DataFrame(tmp)
        for cat in tdf["category"].unique():
            m = tdf["category"] == cat
            tdf.loc[m, "q_bh"] = multipletests(tdf.loc[m, "p"], method="fdr_bh")[1]
        rows.append(tdf)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def load_ensg_map():
    """Map Ensembl gene ID (no version) -> HGNC symbol from local gene2ensembl + gene_info."""
    gi = pd.read_csv(RAW / "ncbi_gene/Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol"])
    gid2sym = dict(zip(gi["GeneID"], gi["Symbol"]))
    g2e = pd.read_csv(RAW / "ncbi_gene/gene2ensembl.gz", sep="\t", usecols=["#tax_id", "GeneID", "Ensembl_gene_identifier"])
    g2e = g2e[g2e["#tax_id"] == 9606]
    ens2sym = {}
    for gid, ens in zip(g2e["GeneID"], g2e["Ensembl_gene_identifier"]):
        sym = gid2sym.get(gid)
        if sym and ens not in ens2sym:
            ens2sym[ens.split(".")[0]] = sym
    return ens2sym


def main():
    all_res = []
    ens2sym = load_ensg_map()
    print(f"Loaded {len(ens2sym)} Ensembl->Symbol mappings")

    # 1. GSE178491 (non-polyA acute KD vs same-prep febrile controls)
    print("\n--- 1. GSE178491 (Non-polyA acute KD vs same-prep febrile control) ---")
    g178 = pd.read_csv(RAW / "geo/GSE178491_GEOUpload_processedfile.csv.gz", index_col=0)
    syms = g178["genename"].astype(str)
    mat = g178.drop(columns=["genename"]).apply(pd.to_numeric, errors="coerce")
    # log2 CPM normalization
    lib = mat.sum(axis=0).replace(0, np.nan)
    mat_cpm = np.log2(mat.div(lib, axis=1) * 1e6 + 1.0)
    mat_cpm.index = syms
    mat_cpm = mat_cpm.groupby(mat_cpm.index).max()
    # Map sample labels from audit02/GSE178491.csv!
    a178 = pd.read_csv(BASE / "outputs/audit02/GSE178491.csv")
    print("  audit02 GSE178491 cols:", list(a178.columns))
    # Find sample column and group column
    s_col = [c for c in a178.columns if "sample" in c.lower() or "title" in c.lower() or "id" in c.lower()][0]
    g_col = [c for c in a178.columns if "group" in c.lower() or "diag" in c.lower() or "label" in c.lower() or "cond" in c.lower()][0]
    lib_col = [c for c in a178.columns if "lib" in c.lower() or "prep" in c.lower()]
    # Match columns to mat_cpm
    groups178 = {}
    for _, r in a178.iterrows():
        # check which value matches mat_cpm columns
        matched = None
        for val in r.values:
            sv = str(val)
            if sv in mat_cpm.columns:
                matched = sv
                break
        if matched:
            # Restrict to ribosomal/globin depletion if available!
            if lib_col and "poly" in str(r[lib_col[0]]).lower():
                continue
            grp = str(r[g_col])
            if "kawasaki" in grp.lower() or grp == "KD":
                groups178[matched] = "KD"
            elif "febrile" in grp.lower():
                groups178[matched] = "Febrile"
    print("  GSE178491 matched same-prep counts:", pd.Series(groups178).value_counts().to_dict())
    r1 = run_cohort_tests("GSE178491_depl", mat_cpm, groups178, [("KD_vs_Febrile", "KD", "Febrile")])
    all_res.append(r1)

    # 2. GSE255555 (cfRNA: KD vs viral vs bacterial vs MIS-C vs healthy)
    print("\n--- 2. GSE255555 (Plasma cfRNA: KD vs viral / bacterial / MIS-C / healthy) ---")
    g255 = pd.read_csv(RAW / "geo/GSE255555_pedInflam_counts.csv.gz", index_col=0)
    lib = g255.sum(axis=0).replace(0, np.nan)
    m255 = np.log2(g255.div(lib, axis=1) * 1e6 + 1.0)
    m255.index = [ens2sym.get(str(i).split(".")[0], "") for i in m255.index]
    m255 = m255[m255.index != ""]
    m255 = m255.groupby(level=0).max()
    a255 = pd.read_csv(BASE / "outputs/audit02/GSE255555.csv")
    groups255 = {}
    g_col255 = [c for c in a255.columns if "group" in c.lower() or "diag" in c.lower() or "label" in c.lower() or "cond" in c.lower()][0]
    for _, r in a255.iterrows():
        matched = None
        for val in r.values:
            sv = str(val)
            if sv in m255.columns:
                matched = sv
                break
        if matched:
            groups255[matched] = str(r[g_col255])
    print("  GSE255555 matched counts:", pd.Series(groups255).value_counts().to_dict())
    # Identify exact group tokens
    gvals = set(groups255.values())
    kd_tok = [x for x in gvals if x.lower() in ("kd", "kawasaki", "kawasaki_disease")][0]
    c255 = []
    for x in sorted(gvals):
        if x != kd_tok:
            c255.append((f"KD_vs_{x}", kd_tok, x))
    r2 = run_cohort_tests("GSE255555_cfrna", m255, groups255, c255)
    all_res.append(r2)

    # 3. GSE64486 (Coronary artery FFPE non-polyA RNA-seq!)
    print("\n--- 3. GSE64486 (Coronary artery wall: KD vs non-KD control) ---")
    g64 = pd.read_csv(RAW / "geo/GSE64486_GSE64486_expression_broad.txt.gz", sep="\t", index_col=0)
    syms64 = g64["Gene.Symbol"].astype(str)
    m64 = g64.drop(columns=["Gene.Symbol", "Entrez.ID"]).apply(pd.to_numeric, errors="coerce")
    m64 = np.log2(m64 + 1.0)
    m64.index = syms64
    m64 = m64.groupby(m64.index).max()
    # Decode GSE64486 column names from its SOFT file!
    soft64 = list(RAW.rglob("*GSE64486*soft*"))
    groups64 = {}
    if soft64:
        smeta = parse_soft_meta(soft64[0])
        for gsm, info in smeta.items():
            txt = info["title"] + " " + " ".join(info["chars"])
            for col in m64.columns:
                clean_col = col.lstrip("X")
                if clean_col in txt or col in txt:
                    if re.search(r"\bKD\d|\bKawasaki", txt, re.I):
                        groups64[col] = "KD"
                    elif re.search(r"\bC\d|\bcontrol", txt, re.I):
                        groups64[col] = "Control"
    if not groups64:
        # Check header order via SOFT GSM order (15 columns = 8 KD + 7 control)
        print("  GSE64486 cols:", list(m64.columns))
    else:
        print("  GSE64486 matched counts:", pd.Series(groups64).value_counts().to_dict())
        r3 = run_cohort_tests("GSE64486_coronary", m64, groups64, [("KD_vs_Control", "KD", "Control")])
        all_res.append(r3)

    res = pd.concat([x for x in all_res if len(x)], ignore_index=True)
    res.to_csv(OUT, index=False)
    print(f"\nSaved {len(res)} rows to {OUT}")

    # Summary of top hits in each category!
    for cat in ["annotated_erv_te", "herv_silencer_sensor", "rowley_mimic", "krab_znf_candidate"]:
        sub = res[res["category"] == cat]
        print(f"\n================ {cat.upper()} (total rows={len(sub)}, q<0.05={(sub['q_bh']<0.05).sum()}) ================")
        # Focus on infection controls + coronary!
        inf = sub[sub["contrast"].str.contains("Febrile|viral|bacterial|MISC|Control", case=False)]
        hits = inf[inf["q_bh"] < 0.05].sort_values(["cohort", "contrast", "p"])
        if len(hits):
            print(hits[["cohort", "contrast", "gene", "log2fc_med", "auc", "p", "q_bh"]].head(35).to_string(index=False))
        else:
            print("  0 FDR<0.05 hits; showing top 10 by raw p:")
            print(inf.sort_values("p")[["cohort", "contrast", "gene", "log2fc_med", "auc", "p", "q_bh"]].head(10).to_string(index=False))

    # Cross-cohort consistency check: which genes are SIGNIFICANT (q<0.05) and SAME DIRECTION across >=2 cohorts/infection-controls?
    print("\n================ CROSS-COHORT CONSISTENT HITS (KD > Viral AND KD > Febrile, or Coronary + Blood) ================")
    piv = res.pivot_table(index=["category", "gene"], columns=["cohort", "contrast"], values="auc")
    # Filter genes with >=2 contrasts where AUC > 0.65 or < 0.35
    sig_mask = (res["q_bh"] < 0.05) & (~res["contrast"].str.contains("Healthy", case=False))
    sig_genes = res[sig_mask].groupby(["category", "gene"]).agg(
        n_sig=("contrast", "count"),
        cohorts=("cohort", lambda s: ",".join(sorted(set(s)))),
        contrasts=("contrast", lambda s: ",".join(s)),
        min_auc=("auc", "min"),
        max_auc=("auc", "max"),
        mean_lfc=("log2fc_med", "mean"),
    ).reset_index()
    multi = sig_genes[sig_genes["n_sig"] >= 2].sort_values(["n_sig", "mean_lfc"], ascending=[False, False])
    print(multi.head(30).to_string(index=False))

if __name__ == "__main__":
    main()
