#!/usr/bin/env python3
"""Direct locus-specific HERV + LINE-1 + polymorphic HERV-K113/K115 quantification via
S3 range-request streaming (500k spots = 1M reads/sample) + minimap2 against all 27,750
Telescope retro.hg38.v1 loci + HERV-K113/K115.

Cohorts tested (both non-polyA!):
  1. GSE178491: 10 acute KD vs 10 same-prep febrile controls (directly fixes PMC12403589's missing febrile control!)
  2. GSE64486:  8 KD coronary arteries (4 untreated + 4 treated) vs 7 non-KD controls
Outputs:
  - data/processed/blindspots/herv_counts/<cohort>/<SRR>.tsv
  - outputs/tables/blindspot_herv_locus_gse178491.csv
  - outputs/tables/blindspot_herv_locus_gse64486.csv
  - outputs/tables/blindspot_herv_family_summary.csv
"""
import json, subprocess, sys, time
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

BASE = Path("/Volumes/NVME/kawasaki")
HERV_MMI = BASE / "data/ref/blindspots/telescope_herv_hg38.sr.mmi"
HERV_META = BASE / "data/ref/blindspots/telescope_herv_meta.tsv"
FASTQ_DUMP = BASE / ".envs/sratoolkit/bin/fastq-dump"
OUT_DIR = BASE / "data/processed/blindspots/herv_counts"
OUT_TAB = BASE / "outputs/tables"
SPOTS = 500_000  # 500k read pairs = 1M reads per sample (equal depth!)


def load_cohort_lists():
    # 1. GSE178491: pick first 10 completed KD + first 10 completed febrile_control from locked manifest
    m = pd.read_csv(BASE / "outputs/tables/m5_pilot_sample_manifest.csv")
    g = m[(m["cohort"] == "GSE178491") & (m["status"] == "completed")].sort_values("run_accession")
    kd178 = [(r["run_accession"], "KD") for _, r in g[g["group"] == "KD"].head(10).iterrows()]
    ct178 = [(r["run_accession"], "febrile_control") for _, r in g[g["group"] == "febrile_control"].head(10).iterrows()]

    # 2. GSE64486: all 15 coronary artery runs from aws_manifest.json
    aws_m = json.loads((BASE / "data/processed/m5_pilot/aws_manifest.json").read_text())
    cor = [(x["run_accession"], x["group"]) for x in aws_m["gse64486_coronary"]]
    return {"GSE178491": kd178 + ct178, "GSE64486": cor}


def process_run(cohort: str, acc: str, group: str):
    cdir = OUT_DIR / cohort
    cdir.mkdir(parents=True, exist_ok=True)
    done_f = cdir / f"{acc}.json"
    if done_f.exists():
        return json.loads(done_f.read_text())

    t0 = time.time()
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}"
    # Stream 500k spots -> fastp (light QC for FFPE/N-tails) -> minimap2 against 27,750 HERV loci -> PAF stdout
    cmd = (
        f"set -o pipefail; "
        f"{FASTQ_DUMP} -X {SPOTS} --split-spot --skip-technical --stdout '{url}' 2>/dev/null "
        f"| fastp --stdin --interleaved_in --stdout --cut_right --cut_right_mean_quality 15 --n_base_limit 15 --length_required 30 --thread 2 --json /dev/null --html /dev/null 2>/dev/null "
        f"| minimap2 -x sr -t 4 --secondary=no '{HERV_MMI}' -"
    )
    proc = subprocess.Popen(["bash", "-lc", cmd], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    uniq_counts = Counter()  # MAPQ >= 10, identity >= 92%, aligned_len >= 45
    all_counts = Counter()   # any primary hit, identity >= 92%, aligned_len >= 45
    total_herv_reads = 0
    total_uniq_reads = 0

    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 12:
            continue
        nmatch = int(parts[9])
        alen = int(parts[10])
        mapq = int(parts[11])
        target = parts[5]
        if alen >= 45 and (nmatch / max(alen, 1)) >= 0.92:
            all_counts[target] += 1
            total_herv_reads += 1
            if mapq >= 10:
                uniq_counts[target] += 1
                total_uniq_reads += 1

    rc = proc.wait()
    elapsed = round(time.time() - t0, 1)
    if rc != 0 and total_herv_reads == 0:
        print(f"  [{cohort}] {acc} ({group}) FAILED rc={rc} ({elapsed}s)", flush=True)
        return None

    # Save per-sample TSV
    tsv_f = cdir / f"{acc}.tsv"
    with tsv_f.open("w") as f:
        f.write("locus\tall_reads\tuniq_reads\n")
        for loc in sorted(all_counts.keys()):
            f.write(f"{loc}\t{all_counts[loc]}\t{uniq_counts.get(loc, 0)}\n")

    rec = {
        "cohort": cohort, "run_accession": acc, "group": group,
        "spots_requested": SPOTS, "total_herv_reads": total_herv_reads,
        "total_uniq_reads": total_uniq_reads, "n_loci_detected": len(all_counts),
        "elapsed_sec": elapsed, "status": "completed",
    }
    done_f.write_text(json.dumps(rec, indent=2))
    print(f"  [{cohort}] {acc} ({group:15s}): all_herv={total_herv_reads:6d}, uniq_mapq10={total_uniq_reads:6d}, loci={len(all_counts):5d} ({elapsed}s)", flush=True)
    return rec


def analyze_cohort(cohort: str, runs: list, meta_df: pd.DataFrame):
    cdir = OUT_DIR / cohort
    loc_meta = meta_df.set_index("locus").to_dict("index")

    kd_runs = [a for a, g in runs if g.startswith("KD")]
    ct_runs = [a for a, g in runs if not g.startswith("KD")]

    # Build locus matrices (all_reads & uniq_reads normalized per 1M input reads = 2*SPOTS)
    uniq_mat = {}
    all_mat = {}
    fam_mat = {}
    denom = (2.0 * SPOTS) / 1e6  # = 1.0 (so raw count = RPM per 1M reads!)

    valid_kd, valid_ct = [], []
    for acc, g in runs:
        tsv = cdir / f"{acc}.tsv"
        if not tsv.exists():
            continue
        df = pd.read_csv(tsv, sep="\t")
        if g.startswith("KD"): valid_kd.append(acc)
        else: valid_ct.append(acc)
        u_d = dict(zip(df["locus"], df["uniq_reads"] / denom))
        a_d = dict(zip(df["locus"], df["all_reads"] / denom))
        uniq_mat[acc] = u_d
        all_mat[acc] = a_d
        # Family aggregation (all primary hits -> robust for young multi-copy HML2 / HERVK / HERVW / L1!)
        fc = Counter()
        for loc, cnt in zip(df["locus"], df["all_reads"]):
            info = loc_meta.get(loc, {})
            fam = info.get("family", "Other")
            rep = info.get("repName", "Other")
            subfam = loc.split("_")[0]
            fc[f"FAM:{fam}"] += cnt / denom
            fc[f"SUB:{subfam}"] += cnt / denom
        fam_mat[acc] = fc

    print(f"\n================ {cohort} HERV LOCUS ANALYSIS (KD n={len(valid_kd)} vs Ctrl n={len(valid_ct)}) ================")
    # 1. Family-level tests
    all_fams = sorted(set().union(*(d.keys() for d in fam_mat.values())))
    fam_rows = []
    for fk in all_fams:
        kv = [fam_mat[r].get(fk, 0.0) for r in valid_kd]
        cv = [fam_mat[r].get(fk, 0.0) for r in valid_ct]
        if max(kv + cv) < 5.0:
            continue
        u, p = mannwhitneyu(kv, cv, alternative="two-sided")
        auc = u / (len(kv) * len(cv))
        fam_rows.append({
            "cohort": cohort, "family": fk,
            "kd_med_rpm": round(float(np.median(kv)), 2),
            "ctrl_med_rpm": round(float(np.median(cv)), 2),
            "fc_med": round((np.median(kv) + 1) / (np.median(cv) + 1), 3),
            "auc": round(auc, 3), "p": p,
        })
    fdf = pd.DataFrame(fam_rows)
    if len(fdf):
        fdf["q_bh"] = multipletests(fdf["p"], method="fdr_bh")[1]
        fdf = fdf.sort_values("p")
        print(f"Tested families/subfamilies: {len(fdf)}, FDR<0.05: {(fdf['q_bh']<0.05).sum()}")
        print(fdf.head(15).to_string(index=False))

    # 2. Locus-specific tests (uniq MAPQ>=10, >=3 samples with >=3 reads, PLUS always include HML2_1q23.3 / HERVK113 / HERVK115!)
    force_loci = {"HML2_1q23.3", "HERVK113_polymorphic_19p12", "HERVK115_polymorphic_8p23.1"}
    all_loci = sorted(set().union(*(d.keys() for d in uniq_mat.values())) | force_loci)
    loc_rows = []
    for loc in all_loci:
        kv = [uniq_mat[r].get(loc, 0.0) for r in valid_kd]
        cv = [uniq_mat[r].get(loc, 0.0) for r in valid_ct]
        # Also track all_reads for multi-copy HML2/polymorphic loci
        kv_all = [all_mat[r].get(loc, 0.0) for r in valid_kd]
        cv_all = [all_mat[r].get(loc, 0.0) for r in valid_ct]
        n_pos = sum(x >= 3 for x in kv + cv)
        if n_pos < 3 and loc not in force_loci:
            continue
        u, p = mannwhitneyu(kv, cv, alternative="two-sided")
        auc = u / (len(kv) * len(cv))
        info = loc_meta.get(loc, {})
        loc_rows.append({
            "cohort": cohort, "locus": loc,
            "chrom": info.get("chrom", ""), "start": info.get("start", 0),
            "family": info.get("family", ""), "repName": info.get("repName", ""),
            "kd_pos": sum(x > 0 for x in kv), "ctrl_pos": sum(x > 0 for x in cv),
            "kd_med_uniq": round(float(np.median(kv)), 2),
            "ctrl_med_uniq": round(float(np.median(cv)), 2),
            "kd_med_all": round(float(np.median(kv_all)), 2),
            "ctrl_med_all": round(float(np.median(cv_all)), 2),
            "auc": round(auc, 3), "p": p,
        })
    ldf = pd.DataFrame(loc_rows)
    if len(ldf):
        ldf["q_bh"] = multipletests(ldf["p"], method="fdr_bh")[1]
        ldf = ldf.sort_values("p")
        ldf.to_csv(OUT_TAB / f"blindspot_herv_locus_{cohort.lower()}.csv", index=False)
        print(f"\nTested unique HERV loci: {len(ldf)}, FDR<0.05: {(ldf['q_bh']<0.05).sum()} (KD-up: {((ldf['q_bh']<0.05) & (ldf['auc']>0.5)).sum()})")
        print("Top 15 HERV loci (KD-up, AUC>0.5):")
        print(ldf[ldf["auc"] > 0.5][["locus", "chrom", "family", "kd_pos", "ctrl_pos", "kd_med_uniq", "ctrl_med_uniq", "auc", "p", "q_bh"]].head(15).to_string(index=False))
        print("\nSpotlight loci (HML2_1q23.3 = HERV-K18, HERVK113, HERVK115):")
        print(ldf[ldf["locus"].isin(force_loci)][["locus", "kd_med_uniq", "ctrl_med_uniq", "kd_med_all", "ctrl_med_all", "auc", "p", "q_bh"]].to_string(index=False))
    return fdf, ldf


def main():
    meta_df = pd.read_csv(HERV_META, sep="\t")
    cohorts = load_cohort_lists()
    fams = []
    for coh, runs in cohorts.items():
        print(f"\n=== PROCESSING {coh}: {len(runs)} runs ({SPOTS} spots/run) ===", flush=True)
        for acc, grp in runs:
            process_run(coh, acc, grp)
        fdf, _ = analyze_cohort(coh, runs, meta_df)
        if len(fdf):
            fams.append(fdf)
    if fams:
        pd.concat(fams, ignore_index=True).to_csv(OUT_TAB / "blindspot_herv_family_summary.csv", index=False)


if __name__ == "__main__":
    main()
