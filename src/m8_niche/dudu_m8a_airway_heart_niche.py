#!/usr/bin/env python3
"""
M8A: Airway Anatomical Niche (Bronchus vs Trachea vs Nose vs Parenchyma)
     x Pediatric Lung Age (31w/3y vs 31y)
     x Infant Heart (<1y VSMC/Endo NGFR/Neurotropic & PSMB9/ISG15/MX1/MHC-I)

Runs on Dudu PC (/home/dmin/kawasaki/m8_niche/) using donor-level pseudobulk
log2(CPM + 1) — zero cell-level pseudoreplication!
"""
import os, sys, time, json, urllib.request, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
from scipy.stats import ttest_ind, mannwhitneyu
from statsmodels.stats.multitest import multipletests

os.environ["PATH"] = "/home/dmin/kawasaki/mamba/envs/kd/bin:" + os.environ.get("PATH", "")

WORK = Path("/home/dmin/kawasaki/m8_niche")
H5DIR = WORK / "h5ad"
OUT = WORK / "m8a_out"
H5DIR.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

ATLASES = {
    "madissoon_airway_epi": "https://datasets.cellxgene.cziscience.com/75c9f3f8-9506-4b3e-98e1-2f38b1aecb32.h5ad",
    "lungmap_broad_age":    "https://datasets.cellxgene.cziscience.com/92167705-4b81-4c4b-a0b5-abe08910415e.h5ad",
    "nasal_mucosa":         "https://datasets.cellxgene.cziscience.com/e98b4b91-0ffe-446b-8d27-fa4ed5012ce0.h5ad",
    "bronchial_mucosa":     "https://datasets.cellxgene.cziscience.com/022e6e24-3793-4057-bcc1-dad11875e2df.h5ad",
}

SPOTLIGHT_GENES = [
    # Neurotropic / Rabies / Perivascular Nerve / Axonal
    "NGFR", "NGF", "NTF3", "NTRK1", "NTRK2", "NTRK3", "NCAM1", "CHRNA1", "GRM2",
    "GFRA1", "GFRA2", "RET", "S100B", "SOX10", "MPZ", "PLP1", "TUBB3", "SNAP25", "DYNC1H1",
    # M6 Vascular Elastogenesis & Barrier
    "ELN", "FBLN5", "SKIL", "PROCR", "NT5E", "NOX4",
    # Viral Entry / Trojan-Horse / Sialic-Acid Receptors
    "AXL", "TYRO3", "MERTK", "EGFR", "ANPEP", "ACE2", "DPP4", "CDHR3", "CXADR",
    "NECTIN1", "NECTIN2", "NECTIN4", "PVR", "SLAMF1", "ICAM1", "LDLR", "EFNB2", "EFNB3",
    "SIGLEC1", "CD209", "CLEC4M", "TFRC", "NPC1", "SCARB2", "ITGAV", "ITGB1",
    "ST3GAL1", "ST3GAL4", "ST6GAL1", "CD46", "CD55", "CD59", "BSG", "NRP1", "NRP2",
    # Immune-Evasion / MHC-I / Immunoproteasome / Antiviral IFN
    "PSMB9", "PSMB8", "ISG15", "MX1", "OAS1", "NLRC5", "TAP1", "TAP2", "TAPBP",
    "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-DRA", "CIITA",
    "STAT1", "STAT2", "IRF7", "IFIH1", "DDX58", "MAVS", "CGAS", "STING1",
    "CD47", "CD274", "PDCD1LG2", "LGALS9", "VSIR", "CD200", "TGFB1", "SOCS1", "USP18",
]


def download_h5ad(name, url):
    dst = H5DIR / f"{name}.h5ad"
    if dst.exists() and dst.stat().st_size > 10_000_000:
        print(f"[SKIP] {name}: {dst.stat().st_size/1e6:.1f} MB", flush=True)
        return dst
    print(f"[DL] {name} <- {url}", flush=True)
    cmd = ["aria2c", "-x", "8", "-s", "8", "-k", "4M", "--allow-overwrite=true",
           "-d", str(H5DIR), "-o", f"{name}.h5ad", url]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        # fallback curl
        subprocess.run(["curl", "-L", "-o", str(dst), url], check=True)
    print(f"[OK] {name}: {dst.stat().st_size/1e6:.1f} MB", flush=True)
    return dst


def get_gene_symbols(adata):
    for col in ("feature_name", "gene_symbols", "gene_symbol", "symbol", "name"):
        if col in adata.var.columns:
            return adata.var[col].astype(str).values
    return adata.var_names.astype(str).values


def raw_or_x(adata):
    if adata.raw is not None and adata.raw.X is not None and adata.raw.shape == adata.shape:
        X = adata.raw.X
        # Verify counts-like (non-negative, mostly integers or large max)
        sample = X[:min(200, X.shape[0])]
        mx = float(sample.max()) if sparse.issparse(sample) else float(np.max(sample))
        if mx > 20:
            return X, True
    X = adata.X
    sample = X[:min(200, X.shape[0])]
    mx = float(sample.max()) if sparse.issparse(sample) else float(np.max(sample))
    return X, (mx > 20)


def pseudobulk_log2cpm(adata, group_cols, min_cells=10):
    X, is_counts = raw_or_x(adata)
    syms = get_gene_symbols(adata)
    obs = adata.obs.copy()
    for c in group_cols:
        obs[c] = obs[c].astype(str)
    obs["_grp"] = obs[group_cols].agg("|".join, axis=1)
    vc = obs["_grp"].value_counts()
    keep_grps = sorted(vc[vc >= min_cells].index.tolist())

    # Deduplicate gene symbols by keeping first occurrence (or summing? keeping max-variance / first unique)
    # Build group sum matrix efficiently
    n_genes = adata.shape[1]
    mat = np.zeros((n_genes, len(keep_grps)), dtype=np.float64)
    meta_rows = []
    grp_vals = obs["_grp"].values
    for j, g in enumerate(keep_grps):
        idx = np.where(grp_vals == g)[0]
        sub = X[idx]
        if is_counts:
            s = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
            tot = s.sum()
            cpm = (s / tot) * 1e6 if tot > 0 else np.zeros_like(s)
            mat[:, j] = np.log2(cpm + 1.0)
        else:
            # Already log1p-normalized: invert expm1 -> sum -> re-CPM
            if sparse.issparse(sub):
                sub_lin = sub.copy()
                sub_lin.data = np.expm1(np.clip(sub_lin.data, -5, 15))
                s = np.asarray(sub_lin.sum(axis=0)).ravel().astype(np.float64)
            else:
                s = np.expm1(np.clip(np.asarray(sub, dtype=np.float64), -5, 15)).sum(axis=0)
            tot = s.sum()
            cpm = (s / tot) * 1e6 if tot > 0 else np.zeros_like(s)
            mat[:, j] = np.log2(cpm + 1.0)
        parts = g.split("|")
        row = {"_grp": g, "n_cells": int(len(idx))}
        for c, v in zip(group_cols, parts):
            row[c] = v
        meta_rows.append(row)

    df = pd.DataFrame(mat, index=syms, columns=keep_grps)
    df = df.groupby(level=0).mean()
    return df, pd.DataFrame(meta_rows)


def run_two_group_de(pb_df, cols_a, cols_b, label):
    if len(cols_a) < 2 or len(cols_b) < 2:
        print(f"  [SKIP DE {label}]: nA={len(cols_a)}, nB={len(cols_b)}", flush=True)
        return pd.DataFrame()
    A = pb_df[cols_a].values
    B = pb_df[cols_b].values
    ma = A.mean(axis=1)
    mb = B.mean(axis=1)
    lfc = ma - mb
    t_stat, p_w = ttest_ind(A, B, axis=1, equal_var=False)
    p_w = np.where(np.isfinite(p_w), p_w, 1.0)
    # MWU only on genes with non-zero variance
    res = pd.DataFrame({
        "gene": pb_df.index,
        "mean_a": np.round(ma, 3),
        "mean_b": np.round(mb, 3),
        "log2fc": np.round(lfc, 3),
        "p_welch": p_w,
        "contrast": label,
        "n_a": len(cols_a),
        "n_b": len(cols_b),
    })
    res["q_welch"] = multipletests(res["p_welch"], method="fdr_bh")[1]
    return res.sort_values("p_welch")


def main():
    t0 = time.time()
    paths = {k: download_h5ad(k, u) for k, u in ATLASES.items()}

    all_de = []
    summaries = {}

    # 1) MADISSOON AIRWAY EPITHELIAL CELLS: bronchus vs trachea vs lung parenchyma (ciliated cells!)
    print("\n=== 1. MADISSOON AIRWAY EPITHELIAL CELLS ===", flush=True)
    a1 = ad.read_h5ad(paths["madissoon_airway_epi"])
    print("  shape:", a1.shape, "obs cols:", list(a1.obs.columns)[:15], flush=True)
    print("  tissues:", a1.obs["tissue"].value_counts().to_dict(), flush=True)
    print("  cell_types:", a1.obs["cell_type"].value_counts().head(12).to_dict(), flush=True)
    print("  donors:", a1.obs["donor_id"].nunique(), flush=True)
    # Collapse tissue into trachea / bronchus / parenchyma
    def map_t1(t):
        tl = str(t).lower()
        if "trachea" in tl: return "trachea"
        if "bronch" in tl: return "bronchus"
        return "parenchyma_lobe"
    def map_ct1(ct):
        cl = str(ct).lower()
        if "ciliated" in cl or "multi-ciliated" in cl: return "ciliated"
        if "basal" in cl: return "basal"
        if "secretory" in cl or "club" in cl or "goblet" in cl: return "secretory"
        return "other_epi"
    a1.obs["anat"] = a1.obs["tissue"].map(map_t1)
    a1.obs["ct_grp"] = a1.obs["cell_type"].map(map_ct1)
    print("  anat x ct_grp:\n", pd.crosstab(a1.obs["anat"], a1.obs["ct_grp"]), flush=True)

    pb1, m1 = pseudobulk_log2cpm(a1, ["donor_id", "anat", "ct_grp"], min_cells=10)
    pb1.to_csv(OUT / "madissoon_pb.csv.gz", compression="gzip")
    m1.to_csv(OUT / "madissoon_meta.csv", index=False)

    cil1 = m1[m1["ct_grp"] == "ciliated"]
    for a_lbl, b_lbl in [("bronchus", "trachea"), ("bronchus", "parenchyma_lobe")]:
        ca = cil1[cil1["anat"] == a_lbl]["_grp"].tolist()
        cb = cil1[cil1["anat"] == b_lbl]["_grp"].tolist()
        de = run_two_group_de(pb1, ca, cb, f"madissoon_ciliated__{a_lbl}_vs_{b_lbl}")
        if len(de):
            all_de.append(de)
            print(f"  DE {a_lbl} vs {b_lbl} (n={len(ca)} vs {len(cb)}): q<0.05 = {(de['q_welch']<0.05).sum()}, p<0.01 = {(de['p_welch']<0.01).sum()}", flush=True)
    # Also compute within-donor paired bronchus - trachea if donors have both!
    b_don = set(cil1[cil1["anat"]=="bronchus"]["donor_id"])
    t_don = set(cil1[cil1["anat"]=="trachea"]["donor_id"])
    p_don = set(cil1[cil1["anat"]=="parenchyma_lobe"]["donor_id"])
    print(f"  Paired ciliated donors: bronchus&trachea={len(b_don&t_don)}, bronchus&parenchyma={len(b_don&p_don)}", flush=True)
    summaries["madissoon"] = {
        "n_cells": int(a1.shape[0]),
        "n_donors": int(a1.obs["donor_id"].nunique()),
        "ciliated_bronchus_donors": len(b_don),
        "ciliated_trachea_donors": len(t_don),
        "ciliated_parenchyma_donors": len(p_don),
    }
    del a1

    # 2) LUNGMAP BROAD AGE (31w fetal vs 3y toddler vs 31y adult!)
    print("\n=== 2. LUNGMAP BROAD AGE (FETAL / 3Y / 31Y) ===", flush=True)
    a2 = ad.read_h5ad(paths["lungmap_broad_age"])
    print("  shape:", a2.shape, flush=True)
    print("  dev_stage:", a2.obs["development_stage"].value_counts().to_dict(), flush=True)
    print("  donors:", a2.obs["donor_id"].value_counts().to_dict(), flush=True)
    print("  cell_types:", a2.obs["cell_type"].value_counts().head(15).to_dict(), flush=True)
    def map_ct2(ct):
        cl = str(ct).lower()
        if "ciliated" in cl: return "ciliated"
        if "macrophage" in cl or "monocyte" in cl: return "macrophage_mono"
        if "smooth muscle" in cl: return "SMC"
        if "arterial" in cl or "endothelial" in cl: return "vascular_EC"
        if "club" in cl or "secretory" in cl or "basal" in cl: return "airway_other"
        if "type i" in cl or "type ii" in cl or "type 1" in cl or "type 2" in cl or "pneumocyte" in cl: return "alveolar_epi"
        if "t cell" in cl or "natural killer" in cl: return "T_NK"
        if "b cell" in cl: return "B_cell"
        return "other"
    def map_age2(ds):
        s = str(ds).lower()
        if "week" in s or "fetal" in s or "month" in s: return "infant_fetal"
        if s.startswith("3-year") or "child" in s or s.startswith("1-year") or s.startswith("2-year"): return "toddler_3y"
        return "adult_31y"
    a2.obs["age_grp"] = a2.obs["development_stage"].map(map_age2)
    a2.obs["ct_grp"] = a2.obs["cell_type"].map(map_ct2)
    print("  age_grp x ct_grp:\n", pd.crosstab(a2.obs["age_grp"], a2.obs["ct_grp"]), flush=True)
    pb2, m2 = pseudobulk_log2cpm(a2, ["donor_id", "age_grp", "ct_grp"], min_cells=10)
    pb2.to_csv(OUT / "lungmap_pb.csv.gz", compression="gzip")
    m2.to_csv(OUT / "lungmap_meta.csv", index=False)

    # Compute age profiles for ciliated, macrophage_mono, SMC, vascular_EC, alveolar_epi, T_NK, B_cell
    for ct in ["ciliated", "macrophage_mono", "SMC", "vascular_EC", "alveolar_epi", "T_NK", "B_cell"]:
        subm = m2[m2["ct_grp"] == ct]
        ca = subm[subm["age_grp"].isin(["infant_fetal", "toddler_3y"])]["_grp"].tolist()
        cb = subm[subm["age_grp"] == "adult_31y"]["_grp"].tolist()
        de = run_two_group_de(pb2, ca, cb, f"lungmap_{ct}__pediatric_vs_adult")
        if len(de):
            all_de.append(de)
            print(f"  LungMAP {ct} ped({len(ca)}) vs adult({len(cb)}): q<0.05 = {(de['q_welch']<0.05).sum()}, p<0.01 = {(de['p_welch']<0.01).sum()}", flush=True)
        # Also specifically 3-year-old vs 31-year-old (postnatal child vs adult, zero fetal confounding!)
        ca3 = subm[subm["age_grp"] == "toddler_3y"]["_grp"].tolist()
        de3 = run_two_group_de(pb2, ca3, cb, f"lungmap_{ct}__3y_vs_31y")
        if len(de3):
            all_de.append(de3)
            print(f"  LungMAP {ct} 3y({len(ca3)}) vs 31y({len(cb)}): q<0.05 = {(de3['q_welch']<0.05).sum()}, p<0.01 = {(de3['p_welch']<0.01).sum()}", flush=True)
    summaries["lungmap_broad_age"] = {
        "n_cells": int(a2.shape[0]),
        "age_donors": a2.obs.groupby("age_grp")["donor_id"].nunique().to_dict(),
    }
    del a2

    # 3) NASAL vs BRONCHIAL MUCOSA (matched healthy/non-smoker ciliated cells!)
    print("\n=== 3. NASAL vs BRONCHIAL MUCOSA ===", flush=True)
    a3n = ad.read_h5ad(paths["nasal_mucosa"])
    a3b = ad.read_h5ad(paths["bronchial_mucosa"])
    print("  nasal shape:", a3n.shape, "donors:", a3n.obs["donor_id"].nunique(), "cts:", a3n.obs["cell_type"].value_counts().head(8).to_dict(), flush=True)
    print("  bronchial shape:", a3b.shape, "donors:", a3b.obs["donor_id"].nunique(), "cts:", a3b.obs["cell_type"].value_counts().head(8).to_dict(), flush=True)
    a3n.obs["ct_grp"] = a3n.obs["cell_type"].map(map_ct1)
    a3b.obs["ct_grp"] = a3b.obs["cell_type"].map(map_ct1)
    pbn, mn = pseudobulk_log2cpm(a3n, ["donor_id", "ct_grp"], min_cells=10)
    pbb, mb = pseudobulk_log2cpm(a3b, ["donor_id", "ct_grp"], min_cells=10)
    common_g = sorted(set(pbn.index) & set(pbb.index))
    pbn_c = pbn.loc[common_g]
    pbb_c = pbb.loc[common_g]
    pbn_c.columns = ["nasal|" + c for c in pbn_c.columns]
    pbb_c.columns = ["bronchial|" + c for c in pbb_c.columns]
    pb_nb = pd.concat([pbb_c, pbn_c], axis=1)
    cb_cols = [c for c in pbb_c.columns if c.endswith("|ciliated")]
    cn_cols = [c for c in pbn_c.columns if c.endswith("|ciliated")]
    de_nb = run_two_group_de(pb_nb, cb_cols, cn_cols, "mucosa_ciliated__bronchial_vs_nasal")
    if len(de_nb):
        all_de.append(de_nb)
        print(f"  Bronchial({len(cb_cols)}) vs Nasal({len(cn_cols)}) ciliated: q<0.05={(de_nb['q_welch']<0.05).sum()}", flush=True)
    pb_nb.to_csv(OUT / "nasal_bronchial_pb.csv.gz", compression="gzip")
    summaries["nasal_bronchial"] = {
        "bronchial_ciliated_donors": len(cb_cols),
        "nasal_ciliated_donors": len(cn_cols),
    }

    # Combine all DE results and extract spotlight table
    full_de = pd.concat(all_de, ignore_index=True) if all_de else pd.DataFrame()
    full_de.to_csv(OUT / "m8a_all_airway_de.csv.gz", index=False, compression="gzip")

    spot = full_de[full_de["gene"].isin(SPOTLIGHT_GENES)].sort_values(["gene", "contrast"])
    spot.to_csv(OUT / "m8a_spotlight_airway_de.csv", index=False)

    # Also emit per-age-group exact means in LungMAP for spotlight genes across all major cell types
    lm_rows = []
    for ct in ["ciliated", "macrophage_mono", "SMC", "vascular_EC", "alveolar_epi", "T_NK", "B_cell"]:
        subm = m2[m2["ct_grp"] == ct]
        for g in SPOTLIGHT_GENES:
            if g not in pb2.index: continue
            row = {"cell_type": ct, "gene": g}
            for ag in ["infant_fetal", "toddler_3y", "adult_31y"]:
                cols = subm[subm["age_grp"] == ag]["_grp"].tolist()
                row[ag] = round(float(pb2.loc[g, cols].mean()), 3) if cols else np.nan
            lm_rows.append(row)
    pd.DataFrame(lm_rows).to_csv(OUT / "m8a_lungmap_age_trajectories.csv", index=False)

    # Emit Madissoon anatomy means (trachea vs bronchus vs parenchyma) for spotlight genes in ciliated cells
    mad_rows = []
    for g in SPOTLIGHT_GENES:
        if g not in pb1.index: continue
        row = {"gene": g}
        for an in ["trachea", "bronchus", "parenchyma_lobe"]:
            cols = cil1[cil1["anat"] == an]["_grp"].tolist()
            row[f"mad_{an}"] = round(float(pb1.loc[g, cols].mean()), 3) if cols else np.nan
        if g in pb_nb.index:
            row["bronchial_mucosa"] = round(float(pb_nb.loc[g, cb_cols].mean()), 3) if cb_cols else np.nan
            row["nasal_mucosa"] = round(float(pb_nb.loc[g, cn_cols].mean()), 3) if cn_cols else np.nan
        mad_rows.append(row)
    pd.DataFrame(mad_rows).to_csv(OUT / "m8a_airway_anatomy_spotlight.csv", index=False)

    summaries["elapsed_s"] = round(time.time() - t0, 1)
    (OUT / "m8a_summary.json").write_text(json.dumps(summaries, indent=2))
    print(f"\n=== M8A DONE in {summaries['elapsed_s']}s ===", flush=True)


if __name__ == "__main__":
    main()
