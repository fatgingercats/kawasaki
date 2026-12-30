#!/usr/bin/env python3
"""Hypothesis-neutral forensic analysis of GSE64486 coronary artery tissues (8 KD vs 7 controls).
Outputs:
  - outputs/tables/m5_coronary_pathogen_scan.csv
  - outputs/tables/m5_coronary_novel_virus.csv
  - outputs/tables/m5_coronary_bcr_tcr_summary.csv
  - outputs/tables/m5_coronary_public_clones.csv
"""
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.multitest import multipletests

BASE = Path("/Volumes/NVME/kawasaki")
W2 = BASE / "data/processed/m5_pilot/aws_extracted_w2/out"
COR_DIR = W2 / "GSE64486"
NV_DIR = W2 / "novel_virus/GSE64486"
OUT_TAB = BASE / "outputs/tables"
OUT_TAB.mkdir(parents=True, exist_ok=True)


def parse_kraken(path: Path):
    """Return dict[(rank, taxid)] -> (name, domain, clade_reads)."""
    res = {}
    current_domain = "Unknown"
    domain_indent = -1
    for line in path.read_text().splitlines():
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        clade = int(parts[1])
        rank = parts[3].strip()
        taxid = parts[4].strip()
        raw = parts[5]
        ind = len(raw) - len(raw.lstrip(" "))
        name = raw.strip()
        if rank == "D" or taxid in ("2", "2157", "2759", "10239"):
            current_domain = name
            domain_indent = ind
        elif ind <= domain_indent and rank in ("R", "U"):
            current_domain = "Unknown"
        if rank in ("G", "S") and clade > 0:
            res[(rank, taxid)] = (name, current_domain, clade)
    return res


def levenshtein_le1(a: str, b: str) -> bool:
    if a == b:
        return True
    la, lb = len(a), len(b)
    if abs(la - lb) > 1:
        return False
    if la == lb:
        diff = 0
        for ca, cb in zip(a, b):
            if ca != cb:
                diff += 1
                if diff > 1:
                    return False
        return diff == 1
    if la > lb:
        a, b = b, a
    i = j = diff = 0
    while i < len(a) and j < len(b):
        if a[i] == b[j]:
            i += 1
            j += 1
        else:
            diff += 1
            if diff > 1:
                return False
            j += 1
    return True


def main():
    # 1. Load metadata for all 15 runs
    samples = []
    for d in sorted(COR_DIR.glob("SRR*")):
        done_f = d / "done.json"
        if not done_f.exists():
            continue
        m = json.loads(done_f.read_text())
        m["is_kd"] = m["group"].startswith("KD")
        m["dir"] = d
        samples.append(m)
    sdf = pd.DataFrame(samples).sort_values(["group", "run_accession"])
    print("=== 1. SAMPLE OVERVIEW (GSE64486 CORONARY ARTERIES) ===")
    print(sdf[["run_accession", "group", "sample_title", "raw_reads", "qc_reads", "human_mapping_rate", "nonhuman_pairs"]].to_string(index=False))

    kd_runs = sdf[sdf["is_kd"]]["run_accession"].tolist()
    kd_untx = sdf[sdf["group"] == "KD_untreated"]["run_accession"].tolist()
    ct_runs = sdf[~sdf["is_kd"]]["run_accession"].tolist()
    qc_map = dict(zip(sdf["run_accession"], sdf["qc_reads"]))

    # 2. Known pathogen scan (Kraken2 PlusPF-8)
    print("\n=== 2. KNOWN PATHOGEN SCAN (KRAKEN2 PLUSPF-8) ===")
    taxa_info = {}
    rpm_mat = defaultdict(dict)
    raw_mat = defaultdict(dict)
    for _, row in sdf.iterrows():
        run = row["run_accession"]
        kr = parse_kraken(row["dir"] / "kraken.report")
        denom = max(row["qc_reads"] / 2.0, 1.0)
        for key, (name, dom, clade) in kr.items():
            taxa_info[key] = (name, dom)
            rpm_mat[key][run] = clade / denom * 1e6
            raw_mat[key][run] = clade

    path_rows = []
    for (rank, taxid), (name, dom) in taxa_info.items():
        if name == "Homo sapiens" or taxid == "9606":
            continue
        kd_v = [rpm_mat[(rank, taxid)].get(r, 0.0) for r in kd_runs]
        ct_v = [rpm_mat[(rank, taxid)].get(r, 0.0) for r in ct_runs]
        un_v = [rpm_mat[(rank, taxid)].get(r, 0.0) for r in kd_untx]
        kd_pos = sum(raw_mat[(rank, taxid)].get(r, 0) >= 5 for r in kd_runs)
        ct_pos = sum(raw_mat[(rank, taxid)].get(r, 0) >= 5 for r in ct_runs)
        un_pos = sum(raw_mat[(rank, taxid)].get(r, 0) >= 5 for r in kd_untx)
        if kd_pos + ct_pos < 2:
            continue
        _, p_all = mannwhitneyu(kd_v, ct_v, alternative="two-sided")
        _, p_un = mannwhitneyu(un_v, ct_v, alternative="two-sided")
        _, p_fish = fisher_exact([[kd_pos, len(kd_runs) - kd_pos], [ct_pos, len(ct_runs) - ct_pos]])
        path_rows.append({
            "rank": "species" if rank == "S" else "genus",
            "taxid": taxid,
            "name": name,
            "domain": dom,
            "kd_pos": kd_pos,
            "kd_untx_pos": un_pos,
            "ctrl_pos": ct_pos,
            "kd_med_rpm": round(float(np.median(kd_v)), 4),
            "kd_untx_med_rpm": round(float(np.median(un_v)), 4),
            "ctrl_med_rpm": round(float(np.median(ct_v)), 4),
            "kd_max_reads": max(raw_mat[(rank, taxid)].get(r, 0) for r in kd_runs),
            "ctrl_max_reads": max(raw_mat[(rank, taxid)].get(r, 0) for r in ct_runs),
            "p_mwu_all": p_all,
            "p_mwu_untx": p_un,
            "p_fisher": p_fish,
            "kd_enriched": float(np.median(kd_v)) > float(np.median(ct_v)) or kd_pos > ct_pos,
        })
    pdf = pd.DataFrame(path_rows)
    for rk in ("species", "genus"):
        mask = pdf["rank"] == rk
        if mask.sum():
            pdf.loc[mask, "q_bh_all"] = multipletests(pdf.loc[mask, "p_mwu_all"], method="fdr_bh")[1]
            pdf.loc[mask, "q_bh_untx"] = multipletests(pdf.loc[mask, "p_mwu_untx"], method="fdr_bh")[1]
    pdf = pdf.sort_values(["rank", "p_mwu_all"])
    pdf.to_csv(OUT_TAB / "m5_coronary_pathogen_scan.csv", index=False)

    sp = pdf[pdf["rank"] == "species"]
    gn = pdf[pdf["rank"] == "genus"]
    print(f"Tested species (>=2 samples with >=5 reads): {len(sp)}, FDR<0.05 (all KD vs ctrl): {(sp['q_bh_all']<0.05).sum()}, min q={sp['q_bh_all'].min():.4f}")
    print(f"Tested genera  (>=2 samples with >=5 reads): {len(gn)}, FDR<0.05 (all KD vs ctrl): {(gn['q_bh_all']<0.05).sum()}, min q={gn['q_bh_all'].min():.4f}")
    print("\nTop 15 species by Mann-Whitney p (all KD vs ctrl):")
    print(sp[["name", "domain", "kd_pos", "kd_untx_pos", "ctrl_pos", "kd_med_rpm", "ctrl_med_rpm", "p_mwu_all", "q_bh_all"]].head(15).to_string(index=False))

    print("\nALL Viral species (taxid under Viruses, >=5 reads in >=1 sample):")
    v_rows = []
    for (rank, taxid), (name, dom) in taxa_info.items():
        if rank == "S" and dom == "Viruses":
            kd_pos = sum(raw_mat[(rank, taxid)].get(r, 0) >= 5 for r in kd_runs)
            ct_pos = sum(raw_mat[(rank, taxid)].get(r, 0) >= 5 for r in ct_runs)
            if kd_pos + ct_pos >= 1:
                v_rows.append({
                    "species": name,
                    "kd_pos": f"{kd_pos}/8",
                    "untx_pos": f"{sum(raw_mat[(rank, taxid)].get(r, 0) >= 5 for r in kd_untx)}/4",
                    "ctrl_pos": f"{ct_pos}/7",
                    "kd_max_reads": max(raw_mat[(rank, taxid)].get(r, 0) for r in kd_runs),
                    "ctrl_max_reads": max(raw_mat[(rank, taxid)].get(r, 0) for r in ct_runs),
                })
    vdf = pd.DataFrame(v_rows)
    if len(vdf):
        print(vdf.sort_values(["kd_max_reads", "ctrl_max_reads"], ascending=False).head(30).to_string(index=False))
    else:
        print("0 viral species with >=5 reads!")

    # 3. Novel / Divergent Virus scan (MEGAHIT + DIAMOND blastx)
    print("\n=== 3. DIVERGENT / NOVEL VIRUS SCAN (MEGAHIT + DIAMOND BLASTX) ===")
    hits = pd.read_csv(NV_DIR / "diamond_viral_hits.tsv", sep="\t", header=None,
                       names=["contig", "sseqid", "pident", "length", "evalue", "bitscore", "qlen", "stitle"])
    top_hits = hits.sort_values("bitscore", ascending=False).drop_duplicates("contig")
    counts = pd.read_csv(NV_DIR / "viral_contig_sample_counts.csv")
    # Build pivot: contig x run_accession -> rpm
    piv = counts.pivot_table(index="contig_id", columns="run_accession", values="rpm", fill_value=0.0)
    for r in kd_runs + ct_runs:
        if r not in piv.columns:
            piv[r] = 0.0

    nv_rows = []
    kd_arr = piv[kd_runs]
    un_arr = piv[kd_untx]
    ct_arr = piv[ct_runs]
    top_map = top_hits.set_index("contig").to_dict("index")
    for cid in piv.index:
        info = top_map.get(cid)
        if not info:
            continue
        kv = kd_arr.loc[cid].values
        uv = un_arr.loc[cid].values
        cv = ct_arr.loc[cid].values
        kpos = int((kv > 0).sum())
        upos = int((uv > 0).sum())
        cpos = int((cv > 0).sum())
        if kpos + cpos < 2:
            continue
        _, p_all = mannwhitneyu(kv, cv, alternative="two-sided")
        _, p_un = mannwhitneyu(uv, cv, alternative="two-sided")
        st = str(info["stitle"])
        is_phage = any(w in st.lower() for w in ["phage", "caudovir", "myovir", "siphovir", "podovir", "bacteriophage", "escherichia", "pseudomonas", "bacillus", "staphylococcus", "salmonella", "klebsiella", "acinetobacter", "ralstonia", "burkholderia", "mycobacteriophage", "prophage"])
        is_rdrp = any(w in st.lower() for w in ["rna-dependent rna polymerase", "rdrp", "rna polymerase", "replicase", "polyprotein"])
        nv_rows.append({
            "contig": cid, "qlen": int(info["qlen"]), "pident": float(info["pident"]),
            "evalue": float(info["evalue"]), "bitscore": float(info["bitscore"]),
            "kd_pos": kpos, "untx_pos": upos, "ctrl_pos": cpos,
            "kd_med_rpm": round(float(np.median(kv)), 4),
            "ctrl_med_rpm": round(float(np.median(cv)), 4),
            "kd_max_rpm": round(float(np.max(kv)), 4),
            "ctrl_max_rpm": round(float(np.max(cv)), 4),
            "p_all": p_all, "p_untx": p_un,
            "kd_enriched": (float(np.median(kv)) > float(np.median(cv))) or (kpos > cpos and float(np.max(kv)) > float(np.max(cv))),
            "is_phage": is_phage, "is_rdrp_like": is_rdrp,
            "top_hit": st[:90],
        })
    nvdf = pd.DataFrame(nv_rows)
    if len(nvdf):
        nvdf["q_all"] = multipletests(nvdf["p_all"], method="fdr_bh")[1]
        nvdf["q_untx"] = multipletests(nvdf["p_untx"], method="fdr_bh")[1]
        nvdf = nvdf.sort_values("p_all")
        nvdf.to_csv(OUT_TAB / "m5_coronary_novel_virus.csv", index=False)
        print(f"Total viral-hit contigs (>=2 samples): {len(nvdf)} | FDR<0.05 (all): {(nvdf['q_all']<0.05).sum()} | min q={nvdf['q_all'].min():.4f}")
        print(f"Non-phage contigs: {(~nvdf['is_phage']).sum()} | RdRp-like contigs: {nvdf['is_rdrp_like'].sum()}")
        print("\nTop 15 NON-PHAGE viral-hit contigs (KD-enriched, sorted by p_all):")
        sub_np = nvdf[(~nvdf["is_phage"]) & (nvdf["kd_enriched"])].head(15)
        print(sub_np[["contig", "qlen", "pident", "kd_pos", "untx_pos", "ctrl_pos", "kd_med_rpm", "ctrl_med_rpm", "p_all", "q_all", "top_hit"]].to_string(index=False))
        print("\nALL RdRp / polyprotein / replicase-like NON-PHAGE contigs (top 20 by kd_pos):")
        sub_rd = nvdf[(~nvdf["is_phage"]) & (nvdf["is_rdrp_like"])].sort_values(["kd_pos", "p_all"], ascending=[False, True]).head(20)
        if len(sub_rd):
            print(sub_rd[["contig", "qlen", "pident", "kd_pos", "untx_pos", "ctrl_pos", "kd_med_rpm", "ctrl_med_rpm", "p_all", "q_all", "top_hit"]].to_string(index=False))
        else:
            print("0 non-phage RdRp-like contigs!")

    # 4. Lesion-infiltrating BCR & TCR Repertoire (TRUST4 across all 15 coronary arteries)
    print("\n=== 4. CORONARY LESION BCR & TCR REPERTOIRE (TRUST4, ALL 15 SAMPLES) ===")
    bcr_rows = []
    igh_clones_by_sample = {}
    trb_clones_by_sample = {}
    igh_v_by_group = {"KD": Counter(), "control": Counter()}

    for _, row in sdf.iterrows():
        run = row["run_accession"]
        grp = row["group"]
        rep_f = row["dir"] / f"bcr/{run}_report.tsv"
        if not rep_f.exists():
            continue
        df_r = pd.read_csv(rep_f, sep="\t")
        # Identify chains from V/C/J columns
        def get_chain(r):
            for col in ("V", "C", "J"):
                val = str(r.get(col, ""))
                for ch in ("IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"):
                    if val.startswith(ch):
                        return ch
            return "OTHER"
        df_r["chain"] = df_r.apply(get_chain, axis=1)
        # Filter productive CDR3aa (no out_of_frame, no *, no _)
        prod = df_r[~df_r["CDR3aa"].astype(str).str.contains(r"out_of_frame|\*|_|partial", na=True)]

        rec = {"run_accession": run, "group": grp, "is_kd": row["is_kd"], "qc_reads": row["qc_reads"]}
        for ch in ("IGH", "IGK", "IGL", "TRA", "TRB"):
            sub = prod[prod["chain"] == ch]
            rec[f"{ch}_clones"] = len(sub)
            rec[f"{ch}_reads"] = int(sub["#count"].sum()) if len(sub) else 0
            rec[f"{ch}_rpm"] = round(rec[f"{ch}_reads"] / max(row["qc_reads"], 1) * 1e6, 3)

        igh = prod[prod["chain"] == "IGH"]
        tot_igh_reads = max(igh["#count"].sum(), 1)
        for iso in ("IGHA", "IGHG", "IGHM", "IGHD", "IGHE"):
            c_reads = int(igh[igh["C"].astype(str).str.startswith(iso)]["#count"].sum())
            rec[f"{iso}_reads"] = c_reads
            rec[f"{iso}_pct"] = round(c_reads / tot_igh_reads * 100, 1) if len(igh) else 0.0
        rec["IGH_top_clone_pct"] = round(float(igh["#count"].max() / tot_igh_reads * 100), 2) if len(igh) else 0.0

        # Store unique productive CDR3aa for public clonotype analysis
        igh_clones_by_sample[run] = set(igh["CDR3aa"].astype(str).tolist())
        trb = prod[prod["chain"] == "TRB"]
        trb_clones_by_sample[run] = set(trb["CDR3aa"].astype(str).tolist())

        gkey = "KD" if row["is_kd"] else "control"
        for v in igh["V"].astype(str):
            if v and v != ".":
                igh_v_by_group[gkey][v.split("*")[0]] += 1

        bcr_rows.append(rec)

    bdf = pd.DataFrame(bcr_rows).sort_values(["group", "IGH_reads"], ascending=[True, False])
    bdf.to_csv(OUT_TAB / "m5_coronary_bcr_tcr_summary.csv", index=False)
    cols_show = ["run_accession", "group", "IGH_clones", "IGH_reads", "IGK_reads", "IGL_reads", "TRB_clones", "TRB_reads", "IGHA_pct", "IGHG_pct", "IGHM_pct", "IGH_top_clone_pct"]
    print(bdf[cols_show].to_string(index=False))

    print("\n--- KD (n=8) vs Control (n=7) Coronary Immune Infiltration Mann-Whitney Tests ---")
    for metric in ["IGH_clones", "IGH_reads", "IGH_rpm", "IGK_reads", "IGL_reads", "TRB_clones", "TRB_reads", "IGHA_reads", "IGHG_reads", "IGHM_reads"]:
        kv = bdf[bdf["is_kd"]][metric].values
        cv = bdf[~bdf["is_kd"]][metric].values
        _, p = mannwhitneyu(kv, cv, alternative="two-sided")
        print(f"  {metric:14s}: KD median={np.median(kv):8.1f} (range {np.min(kv):.0f}-{np.max(kv):.0f}) vs Ctrl median={np.median(cv):6.1f} (range {np.min(cv):.0f}-{np.max(cv):.0f}) | p={p:.5f}")

    # Public clonotypes (exact & mismatch-1) across 8 KD coronary arteries
    print("\n--- Public Clonotypes in KD Coronary Arteries (Exact & Levenshtein<=1) ---")
    pub_rows = []
    for chain_name, cdict in [("IGH", igh_clones_by_sample), ("TRB", trb_clones_by_sample)]:
        # Exact sharing
        exact_cnt = defaultdict(list)
        for r in kd_runs:
            for seq in cdict.get(r, set()):
                exact_cnt[seq].append(r)
        ctrl_all = set().union(*(cdict.get(r, set()) for r in ct_runs))
        exact_shared = {k: v for k, v in exact_cnt.items() if len(v) >= 2}
        print(f"  {chain_name} Exact shared (>=2/8 KD): {len(exact_shared)} clones")
        for seq, runs in sorted(exact_shared.items(), key=lambda x: -len(x[1]))[:10]:
            in_ctrl = seq in ctrl_all
            print(f"    EXACT {chain_name}: {seq} in {len(runs)}/8 KD ({runs}) | in_ctrl={in_ctrl}")
            pub_rows.append({"chain": chain_name, "match_type": "exact", "cdr3aa": seq, "n_kd": len(runs), "kd_runs": ",".join(runs), "in_ctrl": in_ctrl})

        # Mismatch-1 sharing across KD coronary arteries
        all_kd_seqs = sorted(exact_cnt.keys())
        mm1_clusters = []
        for i, s1 in enumerate(all_kd_seqs):
            matched_runs = set(exact_cnt[s1])
            neighbors = [s1]
            for s2 in all_kd_seqs:
                if s1 != s2 and levenshtein_le1(s1, s2):
                    matched_runs.update(exact_cnt[s2])
                    neighbors.append(s2)
            if len(matched_runs) >= 2 and len(neighbors) > 1:
                mm1_clusters.append((len(matched_runs), s1, sorted(matched_runs), sorted(set(neighbors))))
        mm1_clusters.sort(key=lambda x: (-x[0], x[1]))
        print(f"  {chain_name} Mismatch-1 shared clusters (>=2/8 KD, >=2 distinct seqs): {len(mm1_clusters)}")
        seen_sets = set()
        shown = 0
        for n_k, seed, runs, nbrs in mm1_clusters:
            key = tuple(nbrs)
            if key in seen_sets:
                continue
            seen_sets.add(key)
            if shown < 10:
                print(f"    MM1 {chain_name}: seed={seed} ({n_k}/8 KD: {runs}) neighbors={nbrs[:5]}")
                pub_rows.append({"chain": chain_name, "match_type": "mm1", "cdr3aa": seed, "n_kd": n_k, "kd_runs": ",".join(runs), "in_ctrl": any(x in ctrl_all for x in nbrs)})
                shown += 1

    pd.DataFrame(pub_rows).to_csv(OUT_TAB / "m5_coronary_public_clones.csv", index=False)
    print("\nTop 10 IGH V-genes in KD coronary lesions:")
    for v, cnt in igh_v_by_group["KD"].most_common(10):
        print(f"  {v:15s}: {cnt} clones (ctrl={igh_v_by_group['control'][v]})")


if __name__ == "__main__":
    main()
