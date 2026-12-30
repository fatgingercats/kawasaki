#!/usr/bin/env python3
import zipfile, pandas as pd
from collections import defaultdict
from pathlib import Path
from scipy.stats import mannwhitneyu, wilcoxon
from statsmodels.stats.multitest import multipletests

BASE = Path("/home/dmin/kawasaki/m7_hitandrun/gse168732")
OUT = BASE / "out"
for zp in sorted(BASE.glob("vdjdb*.zip")):
    with zipfile.ZipFile(zp) as zf:
        print(zp.name, "->", [n for n in zf.namelist() if not n.endswith("/")][:8])

with zipfile.ZipFile(BASE / "vdjdb-legacy-2026-11-06.zip") as zf:
    cands = [n for n in zf.namelist() if n.endswith("vdjdb.txt.gz")]
    with zf.open(cands[0]) as f:
        target_df = pd.read_csv(f, sep="\t", compression="gzip", low_memory=False)
    print("Loaded:", cands[0], len(target_df), list(target_df.columns)[:12])

vdb = target_df
vdb = vdb[vdb["species"].astype(str).str.contains("HomoSapiens", na=False)]
vdb = vdb[vdb["gene"] == "TRB"]
if "vdjdb.score" in vdb.columns:
    vdb = vdb[pd.to_numeric(vdb["vdjdb.score"], errors="coerce").fillna(0) >= 1]
sp_col = "antigen.species" if "antigen.species" in vdb.columns else "epitope.species"
print(f"Human validated TRB (score>=1): {len(vdb):,} rows across {vdb[sp_col].nunique()} antigen species")

c2sp = defaultdict(set)
for c, sp in zip(vdb["cdr3"].astype(str), vdb[sp_col].astype(str)):
    c2sp[c].add(sp)

tcr = pd.read_csv(OUT / "gse168732_all_tcr.csv.gz")
cl = tcr.groupby(["sample", "donor", "group", "v_beta", "cdr3_beta"]).agg(
    n_cells=("barcode", "count"),
    n_cd8_act=("cell_type", lambda s: int((s == "CD8_act").sum()))
).reset_index()
hits = [(r["sample"], r["donor"], r["group"], r["v_beta"], r["cdr3_beta"], r["n_cells"], r["n_cd8_act"], sp)
        for _, r in cl.iterrows() for sp in c2sp.get(str(r["cdr3_beta"]), ())]
hdf = pd.DataFrame(hits, columns=["sample", "donor", "group", "v_beta", "cdr3_beta", "n_cells", "n_cd8_act", "antigen_species"])
hdf.to_csv(OUT / "clean_vdjdb_matches.csv", index=False)
print(f"Matched {len(hdf):,} TCR clone-pathogen pairs across {hdf['antigen_species'].nunique()} species!")

tot = tcr.groupby(["sample", "donor", "group"]).size()
rows = []
for sp in hdf["antigen_species"].value_counts().head(20).index:
    sub = hdf[hdf["antigen_species"] == sp]
    per_s = sub.groupby(["sample", "donor", "group"])["n_cells"].sum().reindex(tot.index, fill_value=0)
    rate = (per_s / tot * 1000.0).reset_index(name="per1k")
    vp = rate[rate["group"] == "KD_pre"].set_index("donor")["per1k"]
    vq = rate[rate["group"] == "KD_post"].set_index("donor")["per1k"]
    vh = rate[rate["group"] == "HC"]["per1k"]
    cd = sorted(set(vp.index) & set(vq.index))
    try: _, pp = wilcoxon(vp.loc[cd], vq.loc[cd])
    except Exception: pp = 1.0
    _, ph = mannwhitneyu(vp.values, vh.values, alternative="two-sided")
    exp_kd = int(sub[(sub["group"].isin(["KD_pre", "KD_post"])) & (sub["n_cells"] >= 2)]["n_cells"].sum())
    exp_hc = int(sub[(sub["group"] == "HC") & (sub["n_cells"] >= 2)]["n_cells"].sum())
    rows.append((sp, round(vp.mean(), 2), round(vq.mean(), 2), round(vh.mean(), 2), exp_kd, exp_hc, round(pp, 4), round(ph, 4)))
sdf = pd.DataFrame(rows, columns=["antigen_species", "kd_pre_per1k", "kd_post_per1k", "hc_per1k", "kd_exp_cells", "hc_exp_cells", "p_pre_post", "p_pre_hc"]).sort_values("p_pre_hc")
if len(sdf): sdf["q_pre_hc"] = multipletests(sdf["p_pre_hc"], method="fdr_bh")[1]
sdf.to_csv(OUT / "clean_vdjdb_species_enrichment.csv", index=False)
print(sdf.to_string(index=False))
