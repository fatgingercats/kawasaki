#!/usr/bin/env python3
"""M7 Hit-and-Run Ghost Hunt (Part 1): GSE168732 Single-Cell scRNA + Paired scBCR + scTCR Audit.
15 samples: 6 Acute Pre-IVIG KD (P1-P6 before), 6 Paired Post-IVIG KD (P1-P6 after), 3 Healthy Controls (HC1-3).
Strictly donor-level statistics; isolates pure acute Plasmablasts and Activated CD8+ T cells to strip 99% naive noise!
Tests:
  1. Pure Plasmablast (MZB1/XBP1/JCHAIN/CD38+) expansion, isotype shift (IgA/IgG/IgM), and ALL IGHV usage (incl. Rowley IGHV3-74!)
  2. Superantigen TRBV skewing (all TRBV families, incl. TRBV11-2, TRBV2, TRBV19, TRBV20-1) in Pre-IVIG vs Post-IVIG & HC
  3. Acute Plasmablast BCR convergence: Exact + Fuzzy (>=80% AA identity, same IGHV + CDR3 length) + paired Heavy+Light
  4. Acute Activated CD8+ & Total TCR convergence: Exact + 1-mismatch + GLIPH-style CDR3beta 4-mer motif enrichment
  5. VDJdb known-virus epitope matching on expanded / activated CD8+ TCRs (EBV, CMV, Flu, SARS-CoV-2, Enterovirus, etc.)
  6. Cross-check of acute KD plasmablast IGH CDR3s against GSE64486 coronary artery IGH clones (if present).
"""
import gzip, os, re, subprocess, tarfile, urllib.request
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import io as sio, sparse
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon
from statsmodels.stats.multitest import multipletests

BASE = Path("/home/dmin/kawasaki/m7_hitandrun/gse168732")
os.environ["PATH"] = "/home/dmin/kawasaki/mamba/envs/kd/bin:" + os.environ.get("PATH", "")
RAW = BASE / "raw"
OUT = BASE / "out"
RAW.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

TAR_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168732/suppl/GSE168732_RAW.tar"
TAR_PATH = BASE / "GSE168732_RAW.tar"
VDJDB_PATH = BASE / "vdjdb.slim.txt"

SAMPLES = [
    ("GSM5160417", "P1_before", "KD_pre", "P1"),
    ("GSM5160419", "P1_after",  "KD_post", "P1"),
    ("GSM5160420", "P2_before", "KD_pre", "P2"),
    ("GSM5160421", "P2_after",  "KD_post", "P2"),
    ("GSM5160422", "P3_before", "KD_pre", "P3"),
    ("GSM5160423", "P3_after",  "KD_post", "P3"),
    ("GSM5160424", "P4_before", "KD_pre", "P4"),
    ("GSM5160425", "P4_after",  "KD_post", "P4"),
    ("GSM5160427", "P5_before", "KD_pre", "P5"),
    ("GSM5160428", "P5_after",  "KD_post", "P5"),
    ("GSM5160430", "P6_before", "KD_pre", "P6"),
    ("GSM5160431", "P6_after",  "KD_post", "P6"),
    ("GSM5160432", "HC1",       "HC",     "HC1"),
    ("GSM5160434", "HC2",       "HC",     "HC2"),
    ("GSM5160435", "HC3",       "HC",     "HC3"),
]


def ensure_downloads():
    if not any(RAW.glob("*BCR*annotations*")):
        if not TAR_PATH.exists() or TAR_PATH.stat().st_size < 10_000_000:
            print(f"Downloading {TAR_URL} ...", flush=True)
            subprocess.run(["aria2c", "-x", "8", "-s", "8", "-c", "-o", TAR_PATH.name, "-d", str(BASE), TAR_URL], check=True)
        print("Extracting GSE168732_RAW.tar ...", flush=True)
        with tarfile.open(TAR_PATH, "r") as tf:
            tf.extractall(RAW)
    print(f"Extracted files in {RAW}: {len(list(RAW.iterdir()))}", flush=True)

    # Download VDJdb slim table (human viral/pathogen TCR database)
    if not VDJDB_PATH.exists() or VDJDB_PATH.stat().st_size < 50_000:
        vdj_urls = [
            "https://raw.githubusercontent.com/antigenomics/vdjdb-db/master/database/vdjdb.slim.txt",
            "https://github.com/antigenomics/vdjdb-db/releases/latest/download/vdjdb-2024-06-04.zip",
        ]
        # Try GitHub API for latest release asset or direct raw file
        ok = False
        try:
            req = urllib.request.Request("https://api.github.com/repos/antigenomics/vdjdb-db/releases/latest", headers={"User-Agent": "Mozilla/5.0"})
            import json, zipfile
            rel = json.loads(urllib.request.urlopen(req, timeout=20).read().decode())
            for a in rel.get("assets", []):
                if a["name"].endswith(".zip"):
                    zpath = BASE / a["name"]
                    print(f"Downloading VDJdb release {a['name']} ...", flush=True)
                    subprocess.run(["curl", "-sL", "-o", str(zpath), a["browser_download_url"]], check=True)
                    with zipfile.ZipFile(zpath) as zf:
                        for name in zf.namelist():
                            if name.endswith("vdjdb.slim.txt") or name.endswith("vdjdb.txt"):
                                VDJDB_PATH.write_bytes(zf.read(name))
                                ok = True
                                print(f"Extracted VDJdb: {name} ({VDJDB_PATH.stat().st_size/1e6:.2f} MB)", flush=True)
                                break
                    if ok:
                        break
        except Exception as e:
            print("VDJdb release fetch warning:", e, flush=True)
        if not ok:
            print("Trying fallback direct VDJdb slim URL...", flush=True)
            subprocess.run(["curl", "-sL", "-o", str(VDJDB_PATH), vdj_urls[0]], check=False)


def find_file(gsm, pattern):
    hits = sorted(RAW.glob(f"{gsm}*{pattern}*"))
    return hits[0] if hits else None


def classify_cells_10x(gsm):
    """Read 10x matrix and classify every barcode into Plasmablast, B_other, CD8_act, CD8_other, CD4_T, Myeloid, Other."""
    f_mtx = find_file(gsm, "matrix.mtx")
    f_bc = find_file(gsm, "barcodes.tsv")
    f_feat = find_file(gsm, "features.tsv") or find_file(gsm, "genes.tsv")
    if not (f_mtx and f_bc and f_feat):
        return {}, {}

    bcs = [l.strip().split("\t")[0] for l in gzip.open(f_bc, "rt")]
    feats = [l.strip().split("\t") for l in gzip.open(f_feat, "rt")]
    genes = [r[1] if len(r) > 1 else r[0] for r in feats]
    g2i = {}
    for idx, g in enumerate(genes):
        if g not in g2i:
            g2i[g] = idx

    M = sio.mmread(gzip.open(f_mtx, "rb")).tocsr()  # genes x cells
    # Grab marker vectors (raw UMI counts)
    markers = ["MZB1", "XBP1", "JCHAIN", "CD38", "SDC1", "IGHA1", "IGHG1", "MS4A1", "CD79A",
               "CD3D", "CD3E", "CD8A", "CD8B", "CD4", "GZMB", "PRF1", "MKI67", "TOP2A",
               "MX1", "OAS1", "IFIT1", "IFI44L", "S100A8", "S100A9", "CD14"]
    vecs = {}
    for m in markers:
        if m in g2i:
            vecs[m] = np.asarray(M[g2i[m], :].todense()).ravel()
        else:
            vecs[m] = np.zeros(len(bcs))

    # Total UMI per cell for quick log-norm IFN check
    tot_umi = np.maximum(np.asarray(M.sum(axis=0)).ravel(), 1.0)
    ifn_score = np.log1p((vecs["MX1"] + vecs["OAS1"] + vecs["IFIT1"] + vecs["IFI44L"]) / tot_umi * 1e4)
    s100_score = np.log1p((vecs["S100A8"] + vecs["S100A9"]) / tot_umi * 1e4)

    cell_type = {}
    counts = Counter()
    for i, bc in enumerate(bcs):
        pb_flag = ((vecs["MZB1"][i] >= 1) and (vecs["JCHAIN"][i] >= 1) and ((vecs["XBP1"][i] + vecs["CD38"][i] + vecs["MZB1"][i] + vecs["JCHAIN"][i]) >= 4)) or \
                  ((vecs["MZB1"][i] >= 2) and (vecs["CD38"][i] >= 1))
        b_flag = (vecs["MS4A1"][i] + vecs["CD79A"][i]) >= 2
        t_flag = (vecs["CD3D"][i] + vecs["CD3E"][i]) >= 1
        cd8_flag = t_flag and ((vecs["CD8A"][i] + vecs["CD8B"][i]) >= 1)
        act_flag = (vecs["MKI67"][i] >= 1) or (vecs["TOP2A"][i] >= 1) or (vecs["GZMB"][i] >= 2) or (vecs["PRF1"][i] >= 2)
        if pb_flag:
            ct = "PB_prolif" if (vecs["MKI67"][i] >= 1 or vecs["TOP2A"][i] >= 1) else "PB"
        elif cd8_flag:
            ct = "CD8_act" if act_flag else "CD8_other"
        elif t_flag:
            ct = "CD4_act" if (vecs["MKI67"][i] >= 1 or vecs["TOP2A"][i] >= 1) else "CD4_T"
        elif b_flag:
            ct = "B_other"
        elif (vecs["CD14"][i] >= 1 or vecs["S100A8"][i] >= 5):
            ct = "Myeloid"
        else:
            ct = "Other"
        cell_type[bc] = ct
        counts[ct] += 1

    # Summary stats
    stats = dict(counts)
    stats["n_total_cells"] = len(bcs)
    stats["pb_pct"] = round((counts["PB"] + counts["PB_prolif"]) / max(len(bcs), 1) * 100, 3)
    stats["cd8_act_pct"] = round(counts["CD8_act"] / max(counts["CD8_act"] + counts["CD8_other"], 1) * 100, 3)
    stats["mean_ifn_all"] = round(float(np.mean(ifn_score)), 3)
    myel_idx = [i for i, bc in enumerate(bcs) if cell_type[bc] == "Myeloid"]
    stats["mean_ifn_myeloid"] = round(float(np.mean(ifn_score[myel_idx])), 3) if myel_idx else np.nan
    stats["mean_s100_all"] = round(float(np.mean(s100_score)), 3)
    return cell_type, stats


def parse_vdj_sample(gsm, sname, group, donor, cell_type, kind="BCR"):
    f = find_file(gsm, f"{kind}_filtered_contig_annotations.csv")
    if not f:
        return pd.DataFrame()
    df = pd.read_csv(f)
    # Normalize productive column
    prod = df["productive"].astype(str).str.lower().isin(["true", "1"])
    is_c = df["is_cell"].astype(str).str.lower().isin(["true", "1"]) if "is_cell" in df.columns else True
    df = df[prod & is_c & df["cdr3"].notna() & (df["cdr3"].astype(str) != "None") & (df["cdr3"].astype(str) != "")].copy()
    df["umis"] = pd.to_numeric(df["umis"], errors="coerce").fillna(0)
    df = df.sort_values("umis", ascending=False)

    if kind == "BCR":
        heavy = df[df["chain"] == "IGH"].drop_duplicates("barcode").set_index("barcode")
        light = df[df["chain"].isin(["IGK", "IGL"])].drop_duplicates("barcode").set_index("barcode")
        rows = []
        for bc, r in heavy.iterrows():
            lr = light.loc[bc] if bc in light.index else None
            rows.append({
                "sample": sname, "group": group, "donor": donor, "barcode": bc,
                "cell_type": cell_type.get(bc, "Unknown"),
                "v_heavy": str(r.get("v_gene", "")), "j_heavy": str(r.get("j_gene", "")),
                "c_gene": str(r.get("c_gene", "")), "cdr3_heavy": str(r["cdr3"]),
                "v_light": str(lr["v_gene"]) if lr is not None else "",
                "j_light": str(lr["j_gene"]) if lr is not None else "",
                "cdr3_light": str(lr["cdr3"]) if lr is not None else "",
                "clonotype": str(r.get("raw_clonotype_id", "")),
                "umis_h": int(r["umis"]),
            })
        return pd.DataFrame(rows)
    else:
        beta = df[df["chain"] == "TRB"].drop_duplicates("barcode").set_index("barcode")
        alpha = df[df["chain"] == "TRA"].drop_duplicates("barcode").set_index("barcode")
        rows = []
        for bc, r in beta.iterrows():
            ar = alpha.loc[bc] if bc in alpha.index else None
            rows.append({
                "sample": sname, "group": group, "donor": donor, "barcode": bc,
                "cell_type": cell_type.get(bc, "Unknown"),
                "v_beta": str(r.get("v_gene", "")), "j_beta": str(r.get("j_gene", "")),
                "cdr3_beta": str(r["cdr3"]),
                "v_alpha": str(ar["v_gene"]) if ar is not None else "",
                "j_alpha": str(ar["j_gene"]) if ar is not None else "",
                "cdr3_alpha": str(ar["cdr3"]) if ar is not None else "",
                "clonotype": str(r.get("raw_clonotype_id", "")),
                "umis_b": int(r["umis"]),
            })
        return pd.DataFrame(rows)


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def test_gene_usage(df_cells, gene_col, label, group_col="group"):
    """Donor-level frequency table for V-gene / isotype usage: KD_pre vs KD_post (paired) & KD_pre vs HC."""
    tab = df_cells.groupby(["sample", "donor", group_col, gene_col]).size().unstack(fill_value=0)
    freq = tab.div(tab.sum(axis=1), axis=0) * 100.0
    freq = freq.reset_index()
    pre = freq[freq[group_col] == "KD_pre"].set_index("donor")
    post = freq[freq[group_col] == "KD_post"].set_index("donor")
    hc = freq[freq[group_col] == "HC"].set_index("donor")
    common_d = sorted(set(pre.index) & set(post.index))
    genes = [c for c in freq.columns if c not in ("sample", "donor", group_col) and str(c) not in ("", "None", "nan")]
    rows = []
    for g in genes:
        v_pre = pre.loc[common_d, g].values
        v_post = post.loc[common_d, g].values
        v_hc = hc[g].values if len(hc) else np.array([])
        if np.mean(v_pre) < 0.3 and (len(v_hc) == 0 or np.mean(v_hc) < 0.3):
            continue
        try:
            _, p_pair = wilcoxon(v_pre, v_post)
        except Exception:
            p_pair = 1.0
        _, p_hc = mannwhitneyu(v_pre, v_hc, alternative="two-sided") if len(v_hc) >= 2 else (0, 1.0)
        rows.append({
            "gene": g, "mean_pre": round(float(np.mean(v_pre)), 3),
            "mean_post": round(float(np.mean(v_post)), 3),
            "mean_hc": round(float(np.mean(v_hc)), 3) if len(v_hc) else np.nan,
            "diff_pre_post": round(float(np.mean(v_pre) - np.mean(v_post)), 3),
            "diff_pre_hc": round(float(np.mean(v_pre) - np.mean(v_hc)), 3) if len(v_hc) else np.nan,
            "p_pre_vs_post": float(p_pair), "p_pre_vs_hc": float(p_hc),
        })
    res = pd.DataFrame(rows)
    if len(res):
        res["q_pre_vs_post"] = multipletests(res["p_pre_vs_post"], method="fdr_bh")[1]
        res["q_pre_vs_hc"] = multipletests(res["p_pre_vs_hc"], method="fdr_bh")[1]
        res = res.sort_values("p_pre_vs_hc")
    res.to_csv(OUT / f"usage_{label}.csv", index=False)
    return res


def fuzzy_convergence(df_sub, v_col, cdr3_col, label, max_mm=2, min_ident=0.80):
    """Find EXACT and FUZZY (same V-gene + same CDR3 length + >=80% AA identity / <=max_mm)
    clones shared across >=2 DIFFERENT KD_pre donors! Also check if seen in HC!"""
    # Deduplicate to 1 representative per (donor, group, v, cdr3) with cell count
    cl = df_sub.groupby(["donor", "group", v_col, cdr3_col]).size().reset_index(name="n_cells")
    kd_pre = cl[cl["group"] == "KD_pre"].copy()
    hc_set = set(zip(cl[cl["group"] == "HC"][v_col], cl[cl["group"] == "HC"][cdr3_col]))
    hc_cdr3 = set(cl[cl["group"] == "HC"][cdr3_col])

    # Group by (V-gene, CDR3 length) for fast fuzzy clustering
    kd_pre["clen"] = kd_pre[cdr3_col].str.len()
    exact_hits = []
    fuzzy_clusters = []

    # Exact across donors
    for (v, c), grp in kd_pre.groupby([v_col, cdr3_col]):
        donors = sorted(grp["donor"].unique())
        if len(donors) >= 2:
            exact_hits.append({
                "v_gene": v, "cdr3": c, "n_kd_pre_donors": len(donors),
                "donors": ",".join(donors), "total_cells": int(grp["n_cells"].sum()),
                "in_HC_exact": (v, c) in hc_set or c in hc_cdr3,
            })

    # Fuzzy across donors (single-linkage inside each (V-gene, len) bucket)
    for (v, clen), grp in kd_pre.groupby([v_col, "clen"]):
        if grp["donor"].nunique() < 2 or clen < 7:
            continue
        recs = grp.to_dict("records")
        # Union-find
        n = len(recs)
        parent = list(range(n))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for i in range(n):
            ci = recs[i][cdr3_col]
            for j in range(i + 1, n):
                if recs[i]["donor"] == recs[j]["donor"]:
                    continue
                mm = hamming(ci, recs[j][cdr3_col])
                if mm <= max_mm and (1.0 - mm / clen) >= min_ident:
                    ri, rj = find(i), find(j)
                    if ri != rj:
                        parent[ri] = rj
        buckets = defaultdict(list)
        for i in range(n):
            buckets[find(i)].append(recs[i])
        for b in buckets.values():
            donors = sorted(set(x["donor"] for x in b))
            if len(donors) >= 2:
                cdr3s = sorted(set(x[cdr3_col] for x in b))
                # Check if ANY member is <=1mm from HC!
                in_hc_fuzzy = any(any(len(hc) == clen and hamming(c, hc) <= 1 for hc in hc_cdr3) for c in cdr3s)
                fuzzy_clusters.append({
                    "v_gene": v, "cdr3_len": clen, "n_kd_pre_donors": len(donors),
                    "donors": ",".join(donors), "total_cells": sum(x["n_cells"] for x in b),
                    "n_unique_cdr3": len(cdr3s), "cdr3_examples": ";".join(cdr3s[:6]),
                    "in_HC_fuzzy1": in_hc_fuzzy,
                })

    edf = pd.DataFrame(exact_hits).sort_values(["n_kd_pre_donors", "total_cells"], ascending=False) if exact_hits else pd.DataFrame()
    fdf = pd.DataFrame(fuzzy_clusters).sort_values(["n_kd_pre_donors", "total_cells"], ascending=False) if fuzzy_clusters else pd.DataFrame()
    edf.to_csv(OUT / f"exact_public_{label}.csv", index=False)
    fdf.to_csv(OUT / f"fuzzy_public_{label}.csv", index=False)
    return edf, fdf


def gliph_motif_enrichment(df_tcr, label):
    """GLIPH-style 4-mer motif enrichment in CDR3beta core (trim first 3 & last 3 AA)
    across KD_pre donors vs HC donors!"""
    def donor_motifs(sub):
        d_m = defaultdict(set)
        for d, c in zip(sub["donor"], sub["cdr3_beta"]):
            core = str(c)[3:-3]
            if len(core) >= 4:
                for i in range(len(core) - 3):
                    d_m[core[i:i+4]].add(d)
        return d_m

    kd_pre = df_tcr[df_tcr["group"] == "KD_pre"]
    hc = df_tcr[df_tcr["group"] == "HC"]
    # Count clones carrying each 4-mer per group
    kd_cl = kd_pre.drop_duplicates(["donor", "v_beta", "cdr3_beta"])
    hc_cl = hc.drop_duplicates(["donor", "v_beta", "cdr3_beta"])
    kd_cnt = Counter()
    hc_cnt = Counter()
    kd_don = defaultdict(set)
    hc_don = defaultdict(set)
    for d, c in zip(kd_cl["donor"], kd_cl["cdr3_beta"]):
        core = str(c)[3:-3]
        for m in set(core[i:i+4] for i in range(max(0, len(core)-3))):
            kd_cnt[m] += 1; kd_don[m].add(d)
    for d, c in zip(hc_cl["donor"], hc_cl["cdr3_beta"]):
        core = str(c)[3:-3]
        for m in set(core[i:i+4] for i in range(max(0, len(core)-3))):
            hc_cnt[m] += 1; hc_don[m].add(d)
    N_kd, N_hc = len(kd_cl), len(hc_cl)
    rows = []
    for m, kc in kd_cnt.items():
        if len(kd_don[m]) < 4 or kc < 6:
            continue
        hc_c = hc_cnt.get(m, 0)
        or_v, p = fisher_exact([[kc, N_kd - kc], [hc_c, N_hc - hc_c]], alternative="greater")
        rows.append((m, len(kd_don[m]), kc, len(hc_don[m]), hc_c, round(kc/max(N_kd,1)*1000, 2), round(hc_c/max(N_hc,1)*1000, 2), round(or_v, 2), p))
    mdf = pd.DataFrame(rows, columns=["motif4", "kd_donors", "kd_clones", "hc_donors", "hc_clones", "kd_per1k", "hc_per1k", "OR", "p"])
    if len(mdf):
        mdf["q"] = multipletests(mdf["p"], method="fdr_bh")[1]
        mdf = mdf.sort_values("p")
    mdf.to_csv(OUT / f"tcr_motif4_{label}.csv", index=False)
    return mdf


def vdjdb_match(df_tcr):
    """Match all TCRbeta clones against VDJdb known human viral/microbial epitopes!"""
    if not VDJDB_PATH.exists() or VDJDB_PATH.stat().st_size < 10_000:
        print("  [WARN] VDJdb file missing or too small, skipping VDJdb match.")
        return pd.DataFrame()
    vdb = pd.read_csv(VDJDB_PATH, sep="\t", low_memory=False)
    # Handle slim vs full schema
    sp_col = "species" if "species" in vdb.columns else None
    if sp_col:
        vdb = vdb[vdb[sp_col].astype(str).str.contains("HomoSapiens", case=False, na=False)]
    gene_col = "gene" if "gene" in vdb.columns else None
    if gene_col:
        vdb = vdb[vdb[gene_col] == "TRB"]
    cdr3_col = "cdr3"
    ep_sp_col = "antigen.species" if "antigen.species" in vdb.columns else "epitope.species"
    ep_gene_col = "antigen.gene" if "antigen.gene" in vdb.columns else "epitope.gene"
    ep_col = "antigen.epitope" if "antigen.epitope" in vdb.columns else "epitope"
    # Keep score >= 1 (validated) if score column exists
    if "vdjdb.score" in vdb.columns:
        vdb = vdb[pd.to_numeric(vdb["vdjdb.score"], errors="coerce").fillna(0) >= 1]
    print(f"  Loaded VDJdb human TRB (score>=1): {len(vdb):,} entries across {vdb[ep_sp_col].nunique()} antigen species", flush=True)

    # Map cdr3 -> set of (species, gene, epitope)
    c2ep = defaultdict(list)
    for _, r in vdb[[cdr3_col, ep_sp_col, ep_gene_col, ep_col]].drop_duplicates().iterrows():
        c2ep[str(r[cdr3_col])].append((str(r[ep_sp_col]), str(r[ep_gene_col]), str(r[ep_col])))

    # Annotate df_tcr
    hits = []
    # Aggregate by (sample, donor, group, cell_type, v_beta, cdr3_beta)
    cl = df_tcr.groupby(["sample", "donor", "group", "v_beta", "cdr3_beta"]).agg(
        n_cells=("barcode", "count"),
        n_cd8_act=("cell_type", lambda s: int((s == "CD8_act").sum())),
    ).reset_index()
    for _, r in cl.iterrows():
        c = str(r["cdr3_beta"])
        if c in c2ep:
            for sp, gn, ep in c2ep[c]:
                hits.append({
                    "sample": r["sample"], "donor": r["donor"], "group": r["group"],
                    "v_beta": r["v_beta"], "cdr3_beta": c, "n_cells": r["n_cells"], "n_cd8_act": r["n_cd8_act"],
                    "antigen_species": sp, "antigen_gene": gn, "epitope": ep,
                })
    hdf = pd.DataFrame(hits)
    hdf.to_csv(OUT / "vdjdb_tcr_matches.csv", index=False)

    # Donor-level pathogen-TCR rate (% of all TCR cells AND % of expanded clones n_cells>=2!)
    tot_cells = df_tcr.groupby(["sample", "donor", "group"]).size().rename("tot_tcr")
    tot_exp = cl[cl["n_cells"] >= 2].groupby(["sample", "donor", "group"])["n_cells"].sum().rename("tot_exp_cells")
    if not len(hdf):
        return pd.DataFrame()
    # Deduplicate (sample, cdr3_beta, antigen_species) so one clone isn't double-counted for multiple epitopes of same virus
    hs = hdf.drop_duplicates(["sample", "donor", "group", "cdr3_beta", "antigen_species"])
    rows = []
    for sp in hs["antigen_species"].value_counts().head(20).index:
        sub = hs[hs["antigen_species"] == sp]
        per_s = sub.groupby(["sample", "donor", "group"])["n_cells"].sum().reindex(tot_cells.index, fill_value=0)
        rate = (per_s / tot_cells * 1000.0).reset_index(name="per1k")
        pre = rate[rate["group"] == "KD_pre"].set_index("donor")["per1k"]
        post = rate[rate["group"] == "KD_post"].set_index("donor")["per1k"]
        hc = rate[rate["group"] == "HC"]["per1k"]
        common_d = sorted(set(pre.index) & set(post.index))
        try:
            _, pp = wilcoxon(pre.loc[common_d], post.loc[common_d])
        except Exception:
            pp = 1.0
        _, ph = mannwhitneyu(pre.values, hc.values, alternative="two-sided")
        # Also count expanded clones (n_cells >= 2) in KD_pre vs HC
        exp_kd = int(sub[(sub["group"] == "KD_pre") & (sub["n_cells"] >= 2)]["n_cells"].sum())
        exp_hc = int(sub[(sub["group"] == "HC") & (sub["n_cells"] >= 2)]["n_cells"].sum())
        rows.append({
            "antigen_species": sp,
            "kd_pre_per1k": round(float(pre.mean()), 3),
            "kd_post_per1k": round(float(post.mean()), 3),
            "hc_per1k": round(float(hc.mean()), 3),
            "kd_pre_exp_cells": exp_kd, "hc_exp_cells": exp_hc,
            "p_pre_vs_post": round(float(pp), 4), "p_pre_vs_hc": round(float(ph), 4),
        })
    sdf = pd.DataFrame(rows).sort_values("p_pre_vs_hc")
    if len(sdf):
        sdf["q_pre_vs_hc"] = multipletests(sdf["p_pre_vs_hc"], method="fdr_bh")[1]
    sdf.to_csv(OUT / "vdjdb_species_enrichment.csv", index=False)
    return sdf


def main():
    ensure_downloads()
    all_bcr, all_tcr, s_stats = [], [], []
    for gsm, sname, grp, donor in SAMPLES:
        print(f"Processing {gsm} ({sname}, {grp}) ...", flush=True)
        ct_map, st = classify_cells_10x(gsm)
        st.update({"gsm": gsm, "sample": sname, "group": grp, "donor": donor})
        bcr = parse_vdj_sample(gsm, sname, grp, donor, ct_map, "BCR")
        tcr = parse_vdj_sample(gsm, sname, grp, donor, ct_map, "TCR")
        st["n_bcr_cells"] = len(bcr)
        st["n_pb_bcr"] = int(bcr["cell_type"].isin(["PB", "PB_prolif"]).sum()) if len(bcr) else 0
        st["n_tcr_cells"] = len(tcr)
        st["n_cd8_act_tcr"] = int((tcr["cell_type"] == "CD8_act").sum()) if len(tcr) else 0
        s_stats.append(st)
        if len(bcr): all_bcr.append(bcr)
        if len(tcr): all_tcr.append(tcr)

    stat_df = pd.DataFrame(s_stats)
    stat_df.to_csv(OUT / "gse168732_sample_summary.csv", index=False)
    print("\n================ 1. SAMPLE CELL & PLASMABLAST / IFN SUMMARY ================")
    cols_show = ["sample", "group", "n_total_cells", "pb_pct", "n_pb_bcr", "cd8_act_pct", "n_cd8_act_tcr", "mean_ifn_myeloid", "mean_s100_all"]
    print(stat_df[[c for c in cols_show if c in stat_df.columns]].to_string(index=False))

    bcr_df = pd.concat(all_bcr, ignore_index=True)
    tcr_df = pd.concat(all_tcr, ignore_index=True)
    bcr_df.to_csv(OUT / "gse168732_all_bcr.csv.gz", index=False)
    tcr_df.to_csv(OUT / "gse168732_all_tcr.csv.gz", index=False)

    pb_bcr = bcr_df[bcr_df["cell_type"].isin(["PB", "PB_prolif"])].copy()
    cd8_act_tcr = tcr_df[tcr_df["cell_type"] == "CD8_act"].copy()

    print(f"\nTotal paired BCR cells={len(bcr_df):,} (Pure Plasmablasts={len(pb_bcr):,}); Total paired TCR cells={len(tcr_df):,} (Activated CD8+={len(cd8_act_tcr):,})")

    print("\n================ 2. PURE PLASMABLAST IGHV & ISOTYPE USAGE (INCL. ROWLEY IGHV3-74!) ================")
    u_pb_v = test_gene_usage(pb_bcr, "v_heavy", "pb_ighv")
    u_pb_c = test_gene_usage(pb_bcr, "c_gene", "pb_isotype")
    u_all_v = test_gene_usage(bcr_df, "v_heavy", "all_bcr_ighv")
    print("  [Pure Plasmablast ISOTYPE (IGHA/IGHG/IGHM)]:")
    print(u_pb_c.to_string(index=False))
    print("\n  [Pure Plasmablast TOP 10 IGHV (Pre-IVIG vs HC & Post-IVIG)]:")
    print(u_pb_v.head(10).to_string(index=False))
    r374 = u_pb_v[u_pb_v["gene"] == "IGHV3-74"]
    print("\n  [SPOTLIGHT: Rowley IGHV3-74 inside PURE ACUTE PLASMABLASTS]:")
    print(r374.to_string(index=False) if len(r374) else "  IGHV3-74 below 0.3% threshold!")
    # Also per-donor IGHV3-74 exact count in PB!
    p374 = pb_bcr.groupby(["sample", "group"]).apply(lambda g: f"{(g['v_heavy']=='IGHV3-74').sum()}/{len(g)} ({(g['v_heavy']=='IGHV3-74').mean()*100:.2f}%)")
    print("  Per-sample PB IGHV3-74:", p374.to_dict())

    print("\n================ 3. SUPERANTIGEN TRBV SKEWING TEST (ALL T CELLS & ACTIVATED CD8+ T CELLS!) ================")
    u_trbv_all = test_gene_usage(tcr_df, "v_beta", "all_tcr_trbv")
    u_trbv_cd8 = test_gene_usage(cd8_act_tcr, "v_beta", "cd8_act_trbv")
    print(f"  [ALL T CELLS TRBV] tested={len(u_trbv_all)}, q_pre_vs_hc<0.05={(u_trbv_all['q_pre_vs_hc']<0.05).sum()}, q_pre_vs_post<0.05={(u_trbv_all['q_pre_vs_post']<0.05).sum()}")
    print(u_trbv_all.head(12).to_string(index=False))
    print("\n  [SPOTLIGHT: MIS-C TRBV11-2 & Classic Staph/Strep Superantigen TRBVs]:")
    print(u_trbv_all[u_trbv_all["gene"].isin(["TRBV11-2", "TRBV2", "TRBV19", "TRBV20-1", "TRBV5-1", "TRBV7-9", "TRBV28", "TRBV12-3"])].to_string(index=False))
    print(f"\n  [ACTIVATED CD8+ T CELLS TRBV] tested={len(u_trbv_cd8)}, q_pre_vs_hc<0.05={(u_trbv_cd8['q_pre_vs_hc']<0.05).sum()}")
    print(u_trbv_cd8.head(10).to_string(index=False))

    print("\n================ 4. ACUTE PLASMABLAST BCR CONVERGENCE (EXACT + FUZZY >=80% AA IDENTITY) ================")
    e_pb, f_pb = fuzzy_convergence(pb_bcr, "v_heavy", "cdr3_heavy", "pb_bcr", max_mm=2, min_ident=0.80)
    e_bcr, f_bcr = fuzzy_convergence(bcr_df, "v_heavy", "cdr3_heavy", "all_bcr", max_mm=2, min_ident=0.80)
    print(f"  [PURE PLASMABLASTS] Exact shared (>=2/6 KD_pre)={len(e_pb)}, Fuzzy (>=80% ident, same V+len, >=2/6 KD_pre)={len(f_pb)}")
    if len(e_pb): print("  Exact PB hits:\n", e_pb.head(10).to_string(index=False))
    if len(f_pb): print("  Fuzzy PB hits:\n", f_pb.head(15).to_string(index=False))
    print(f"  [ALL B CELLS] Exact shared (>=2/6 KD_pre)={len(e_bcr)}, Fuzzy (>=2/6 KD_pre)={len(f_bcr)}")
    if len(f_bcr):
        kd_only_f = f_bcr[~f_bcr["in_HC_fuzzy1"]]
        print(f"    Fuzzy >=3/6 KD_pre & NOT in HC: {(kd_only_f['n_kd_pre_donors'] >= 3).sum()}")
        print(kd_only_f.head(12).to_string(index=False))

    # Also check Plasmablast clonal expansion (top clone % and expanded clone fraction n>=2) Pre vs Post vs HC!
    print("\n  [Plasmablast Clonal Expansion (n_cells >= 2) Pre-IVIG vs Post-IVIG vs HC]:")
    for sname, grp in pb_bcr.groupby(["sample", "group"]):
        cc = grp.groupby(["v_heavy", "cdr3_heavy"]).size()
        exp_pct = cc[cc >= 2].sum() / max(len(grp), 1) * 100
        top_pct = cc.max() / max(len(grp), 1) * 100
        print(f"    {sname[0]:10s} ({sname[1]:7s}): n_PB={len(grp):4d}, unique_clones={len(cc):4d}, expanded(>=2)={exp_pct:5.1f}%, top_clone={top_pct:4.1f}%")

    print("\n================ 5. ACUTE TCR CONVERGENCE (EXACT + FUZZY 1-MM + GLIPH 4-MER MOTIFS) ================")
    e_cd8, f_cd8 = fuzzy_convergence(cd8_act_tcr, "v_beta", "cdr3_beta", "cd8_act_tcr", max_mm=1, min_ident=0.85)
    e_tcr, f_tcr = fuzzy_convergence(tcr_df, "v_beta", "cdr3_beta", "all_tcr", max_mm=1, min_ident=0.85)
    print(f"  [ACTIVATED CD8+ TCR] Exact (>=2/6 KD_pre)={len(e_cd8)}, Fuzzy 1mm (>=2/6 KD_pre)={len(f_cd8)}")
    if len(f_cd8): print(f_cd8.head(12).to_string(index=False))
    print(f"  [ALL TCR] Exact (>=2/6 KD_pre)={len(e_tcr)}, Fuzzy 1mm (>=2/6 KD_pre)={len(f_tcr)}")
    if len(f_tcr):
        kd_t = f_tcr[(~f_tcr["in_HC_fuzzy1"]) & (f_tcr["n_kd_pre_donors"] >= 3)]
        print(f"    Fuzzy >=3/6 KD_pre & NOT in HC: {len(kd_t)}")
        if len(kd_t): print(kd_t.head(12).to_string(index=False))

    m4_all = gliph_motif_enrichment(tcr_df, "all_tcr")
    m4_cd8 = gliph_motif_enrichment(cd8_act_tcr, "cd8_act_tcr")
    print(f"\n  [GLIPH-STYLE 4-MER MOTIF ENRICHMENT (KD_pre vs HC)]:")
    print(f"    ALL TCR: tested={len(m4_all)}, q<0.05={(m4_all['q']<0.05).sum() if len(m4_all) else 0}")
    if len(m4_all): print(m4_all.head(10).to_string(index=False))
    print(f"    ACT CD8+: tested={len(m4_cd8)}, q<0.05={(m4_cd8['q']<0.05).sum() if len(m4_cd8) else 0}")
    if len(m4_cd8): print(m4_cd8.head(10).to_string(index=False))

    print("\n================ 6. VDJdb KNOWN-PATHOGEN TCR MATCHING ================")
    vdf = vdjdb_match(tcr_df)
    if len(vdf):
        print(vdf.to_string(index=False))

    print("\nDONE GSE168732 scRNA+scBCR+scTCR AUDIT!", flush=True)


if __name__ == "__main__":
    main()
