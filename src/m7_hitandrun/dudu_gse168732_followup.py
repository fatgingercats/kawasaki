#!/usr/bin/env python3
"""Quick 20-second deep follow-up on already-extracted GSE168732 BCR/TCR tables on Dudu:
1. Strip *allele suffixes (e.g. IGHV3-74*01 -> IGHV3-74, TRBV11-2*01 -> TRBV11-2) so P1-P3 and P4-P6 match cleanly!
2. Inspect the MASSIVELY EXPANDED Post-IVIG Plasmablasts (7,146 PB cells, 91-97% expanded in P4/P5/P6_after!)
   as well as ALL KD (pre+post) PB convergence (Exact + Fuzzy >=80% AA identity, same IGHV + length, + paired H+L)!
3. Re-test Rowley IGHV3-74 and ALL IGHV/TRBV genes after allele stripping (Pre vs Post vs HC)!
4. Extract real TSV from already-downloaded vdjdb-2026-11-06.zip and match ALL KD (pre & post) expanded TCRs!
5. Check J-gene germline artifact for GSYN in CD8+ T cells!
"""
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon
from statsmodels.stats.multitest import multipletests

BASE = Path("/home/dmin/kawasaki/m7_hitandrun/gse168732")
OUT = BASE / "out"

bcr = pd.read_csv(OUT / "gse168732_all_bcr.csv.gz")
tcr = pd.read_csv(OUT / "gse168732_all_tcr.csv.gz")

for col in ["v_heavy", "j_heavy", "c_gene", "v_light", "j_light"]:
    bcr[col] = bcr[col].fillna("").astype(str).str.split("*").str[0]
for col in ["v_beta", "j_beta", "v_alpha", "j_alpha"]:
    tcr[col] = tcr[col].fillna("").astype(str).str.split("*").str[0]

pb = bcr[bcr["cell_type"].isin(["PB", "PB_prolif"])].copy()
pb_exp = pb.copy()
# Compute clone size within each sample
cs = pb_exp.groupby(["sample", "v_heavy", "cdr3_heavy"]).size().rename("clone_size")
pb_exp = pb_exp.merge(cs, on=["sample", "v_heavy", "cdr3_heavy"])

print("================ 1. ALLELE-STRIPPED PURE PLASMABLAST IGHV & ISOTYPE (PRE vs POST vs HC) ================")
def donor_usage(df, col):
    tab = df.groupby(["sample", "donor", "group", col]).size().unstack(fill_value=0)
    freq = tab.div(tab.sum(axis=1), axis=0) * 100.0
    freq = freq.reset_index()
    pre = freq[freq["group"]=="KD_pre"].set_index("donor")
    post = freq[freq["group"]=="KD_post"].set_index("donor")
    hc = freq[freq["group"]=="HC"].set_index("donor")
    cd = sorted(set(pre.index) & set(post.index))
    rows = []
    for g in [c for c in freq.columns if c not in ("sample","donor","group") and c not in ("","None","nan")]:
        vp, vq, vh = pre.loc[cd, g].values, post.loc[cd, g].values, hc[g].values
        if max(vp.mean(), vq.mean(), vh.mean()) < 0.5: continue
        try: _, pp = wilcoxon(vp, vq)
        except Exception: pp = 1.0
        _, ph_pre = mannwhitneyu(vp, vh, alternative="two-sided")
        _, ph_post = mannwhitneyu(vq, vh, alternative="two-sided")
        rows.append((g, round(vp.mean(),2), round(vq.mean(),2), round(vh.mean(),2), round(pp,4), round(ph_pre,4), round(ph_post,4)))
    res = pd.DataFrame(rows, columns=["gene","pre_pct","post_pct","hc_pct","p_pre_post","p_pre_hc","p_post_hc"])
    if len(res):
        res["q_pre_post"] = multipletests(res["p_pre_post"], method="fdr_bh")[1]
        res["q_pre_hc"] = multipletests(res["p_pre_hc"], method="fdr_bh")[1]
        res["q_post_hc"] = multipletests(res["p_post_hc"], method="fdr_bh")[1]
    return res

u_pb_v = donor_usage(pb, "v_heavy").sort_values("p_post_hc")
u_pb_c = donor_usage(pb, "c_gene").sort_values("p_pre_post")
u_trbv = donor_usage(tcr, "v_beta").sort_values("p_pre_hc")
u_pb_v.to_csv(OUT / "clean_pb_ighv_usage.csv", index=False)
u_trbv.to_csv(OUT / "clean_all_trbv_usage.csv", index=False)

print("  [PB ISOTYPE Pre vs Post vs HC]:\n", u_pb_c.to_string(index=False))
print("\n  [PB IGHV Top 10 by Post vs HC + Rowley IGHV3-74]:")
print(u_pb_v.head(10).to_string(index=False))
print("\n  [SPOTLIGHT: Rowley IGHV3-74 (allele-stripped!) across PB Pre, PB Post, and HC]:")
print(u_pb_v[u_pb_v["gene"] == "IGHV3-74"].to_string(index=False))
for s, g in pb.groupby(["sample", "group"]):
    n374 = (g["v_heavy"] == "IGHV3-74").sum()
    n374_u = g[g["v_heavy"] == "IGHV3-74"]["cdr3_heavy"].nunique()
    print(f"    {s[0]:10s} ({s[1]:7s}): IGHV3-74 = {n374:3d}/{len(g):4d} ({n374/max(len(g),1)*100:5.2f}%, {n374_u} unique clones)")

print("\n================ 2. ALLELE-STRIPPED SUPERANTIGEN TRBV TEST (PRE vs POST vs HC) ================")
print(f"  Total TRBV tested={len(u_trbv)}, q_pre_hc<0.05={(u_trbv['q_pre_hc']<0.05).sum()}, q_pre_post<0.05={(u_trbv['q_pre_post']<0.05).sum()}")
print(u_trbv.head(10).to_string(index=False))
print("  [MIS-C TRBV11-2 & Superantigen TRBVs]:")
print(u_trbv[u_trbv["gene"].isin(["TRBV11-2", "TRBV2", "TRBV19", "TRBV20-1", "TRBV5-1", "TRBV7-9", "TRBV28", "TRBV12-3"])].to_string(index=False))

print("\n================ 3. CONVERGENCE IN MASSIVELY EXPANDED KD_POST & ALL_KD PLASMABLASTS (7,146 + 1,210 PB!) ================")
def hamming(a, b): return sum(x != y for x, y in zip(a, b))

def run_conv(df_in, grp_list, vcol, ccol, max_mm=2, min_id=0.80, tag=""):
    sub = df_in[df_in["group"].isin(grp_list)]
    hc_set = set(df_in[df_in["group"]=="HC"][ccol])
    cl = sub.groupby(["donor", vcol, ccol]).size().reset_index(name="n_cells")
    cl["clen"] = cl[ccol].str.len()
    exact = []
    for (v, c), g in cl.groupby([vcol, ccol]):
        if g["donor"].nunique() >= 2:
            exact.append((v, c, g["donor"].nunique(), ",".join(sorted(g["donor"].unique())), int(g["n_cells"].sum()), c in hc_set))
    fuzzy = []
    for (v, l), g in cl.groupby([vcol, "clen"]):
        if g["donor"].nunique() < 2 or l < 7: continue
        recs = g.to_dict("records")
        par = list(range(len(recs)))
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for i in range(len(recs)):
            for j in range(i+1, len(recs)):
                if recs[i]["donor"] == recs[j]["donor"]: continue
                mm = hamming(recs[i][ccol], recs[j][ccol])
                if mm <= max_mm and (1.0 - mm/l) >= min_id:
                    ri, rj = find(i), find(j)
                    if ri != rj: par[ri] = rj
        bks = defaultdict(list)
        for i in range(len(recs)): bks[find(i)].append(recs[i])
        for b in bks.values():
            dons = sorted(set(x["donor"] for x in b))
            if len(dons) >= 2:
                cs_u = sorted(set(x[ccol] for x in b))
                in_hc = any(any(len(h)==l and hamming(c,h)<=1 for h in hc_set) for c in cs_u)
                fuzzy.append((v, l, len(dons), ",".join(dons), sum(x["n_cells"] for x in b), len(cs_u), ";".join(cs_u[:5]), in_hc))
    print(f"  [{tag}] Exact (>=2/6 KD donors)={len(exact)}, Fuzzy (<= {max_mm}mm, >={int(min_id*100)}%, >=2/6 donors)={len(fuzzy)}")
    if exact:
        print("    EXACT:", pd.DataFrame(exact, columns=["v","cdr3","n_don","donors","cells","in_HC"]).sort_values(["n_don","cells"], ascending=False).head(10).to_string(index=False))
    if fuzzy:
        fdf = pd.DataFrame(fuzzy, columns=["v","len","n_don","donors","cells","n_cdr3","examples","in_HC"]).sort_values(["n_don","cells"], ascending=False)
        fdf.to_csv(OUT / f"clean_fuzzy_{tag}.csv", index=False)
        print("    FUZZY top 12:\n", fdf.head(12).to_string(index=False))

run_conv(pb, ["KD_post"], "v_heavy", "cdr3_heavy", 2, 0.80, "PB_KD_post")
run_conv(pb, ["KD_pre", "KD_post"], "v_heavy", "cdr3_heavy", 2, 0.80, "PB_ALL_KD")
run_conv(pb_exp[pb_exp["clone_size"] >= 2], ["KD_pre", "KD_post"], "v_heavy", "cdr3_heavy", 2, 0.80, "PB_EXPANDED_KD")

# Also check if GSYN in CD8_act is just TRBJ2-1 germline!
cd8_act = tcr[(tcr["cell_type"]=="CD8_act") & (tcr["group"]=="KD_pre")]
gsyn_cl = cd8_act[cd8_act["cdr3_beta"].str.contains("GSYN", na=False)]
print("\n  [Audit of GSYN 4-mer in CD8_act KD_pre (checking J-gene germline!)]:")
print(gsyn_cl[["donor", "v_beta", "j_beta", "cdr3_beta"]].drop_duplicates().to_string(index=False))

print("\n================ 4. VDJdb KNOWN-VIRUS TCR MATCHING (FROM DOWNLOADED ZIP!) ================")
zips = sorted(BASE.glob("vdjdb*.zip"))
vdj_df = None
for zp in zips:
    try:
        with zipfile.ZipFile(zp) as zf:
            names = zf.namelist()
            for nm in names:
                if nm.endswith("vdjdb.slim.txt") or nm.endswith("/vdjdb.txt") or nm == "vdjdb.txt":
                    with zf.open(nm) as f:
                        vdj_df = pd.read_csv(f, sep="\t", low_memory=False)
                    print(f"  Loaded {zp.name}::{nm} ({len(vdj_df):,} rows, cols={list(vdj_df.columns)[:10]})")
                    break
        if vdj_df is not None:
            break
    except Exception as e:
        print(f"  zip {zp.name}: {e}")

if vdj_df is not None:
    if "species" in vdj_df.columns:
        vdj_df = vdj_df[vdj_df["species"].astype(str).str.contains("HomoSapiens", case=False, na=False)]
    if "gene" in vdj_df.columns:
        vdj_df = vdj_df[vdj_df["gene"] == "TRB"]
    if "vdjdb.score" in vdj_df.columns:
        vdj_df = vdj_df[pd.to_numeric(vdj_df["vdjdb.score"], errors="coerce").fillna(0) >= 1]
    sp_col = "antigen.species" if "antigen.species" in vdj_df.columns else "epitope.species"
    ep_col = "antigen.epitope" if "antigen.epitope" in vdj_df.columns else "epitope"
    print(f"  Filtered VDJdb human validated TRB (score>=1): {len(vdj_df):,} rows, {vdj_df[sp_col].nunique()} antigen species")
    c2sp = defaultdict(set)
    for c, sp in zip(vdj_df["cdr3"].astype(str), vdj_df[sp_col].astype(str)):
        c2sp[c].add(sp)

    cl = tcr.groupby(["sample", "donor", "group", "v_beta", "cdr3_beta"]).agg(
        n_cells=("barcode", "count"),
        n_cd8_act=("cell_type", lambda s: int((s=="CD8_act").sum()))
    ).reset_index()
    hits = []
    for _, r in cl.iterrows():
        for sp in c2sp.get(str(r["cdr3_beta"]), ()):
            hits.append((r["sample"], r["donor"], r["group"], r["v_beta"], r["cdr3_beta"], r["n_cells"], r["n_cd8_act"], sp))
    hdf = pd.DataFrame(hits, columns=["sample","donor","group","v_beta","cdr3_beta","n_cells","n_cd8_act","antigen_species"])
    hdf.to_csv(OUT / "clean_vdjdb_matches.csv", index=False)

    tot = tcr.groupby(["sample", "donor", "group"]).size()
    rows = []
    for sp in hdf["antigen_species"].value_counts().head(20).index:
        sub = hdf[hdf["antigen_species"] == sp]
        per_s = sub.groupby(["sample", "donor", "group"])["n_cells"].sum().reindex(tot.index, fill_value=0)
        rate = (per_s / tot * 1000.0).reset_index(name="per1k")
        vp = rate[rate["group"]=="KD_pre"].set_index("donor")["per1k"]
        vq = rate[rate["group"]=="KD_post"].set_index("donor")["per1k"]
        vh = rate[rate["group"]=="HC"]["per1k"]
        cd = sorted(set(vp.index) & set(vq.index))
        try: _, pp = wilcoxon(vp.loc[cd], vq.loc[cd])
        except Exception: pp = 1.0
        _, ph = mannwhitneyu(vp.values, vh.values, alternative="two-sided")
        exp_kd = int(sub[(sub["group"].isin(["KD_pre","KD_post"])) & (sub["n_cells"]>=2)]["n_cells"].sum())
        exp_hc = int(sub[(sub["group"]=="HC") & (sub["n_cells"]>=2)]["n_cells"].sum())
        rows.append((sp, round(vp.mean(),2), round(vq.mean(),2), round(vh.mean(),2), exp_kd, exp_hc, round(pp,4), round(ph,4)))
    sdf = pd.DataFrame(rows, columns=["antigen_species","kd_pre_per1k","kd_post_per1k","hc_per1k","kd_exp_cells","hc_exp_cells","p_pre_post","p_pre_hc"]).sort_values("p_pre_hc")
    if len(sdf): sdf["q_pre_hc"] = multipletests(sdf["p_pre_hc"], method="fdr_bh")[1]
    sdf.to_csv(OUT / "clean_vdjdb_species_enrichment.csv", index=False)
    print(sdf.to_string(index=False))
