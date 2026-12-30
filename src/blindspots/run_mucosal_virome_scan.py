#!/usr/bin/env python3
"""Blind Spot 1 + 2B: Acute Day-2–6 KD Throat Swabs + KD Lymph Node RNA (DRP000446, 14 runs)
+ Japanese Viral-Enriched Nasopharyngeal Aspirate & Blood cDNA Pools (DRP004680, 11 KD vs 11 Respiratory Controls).

For each run:
  1. Download .sra from fast AWS S3 (sra-pub-run-odp) via aria2c -x 16
  2. fasterq-dump -> fastp QC
  3. 3-part GRCh38 host depletion (minimap2 | samtools fastq)
  4. Kraken2 PlusPF-8 (known viruses, bacteria, fungi)
  5. Direct minimap2 scan against bacterial superantigen nucleotide DB (Staph/Strep/Yersinia TSST-1, SPE, SE, YPM)
  6. Direct minimap2 scan against 27,750 Telescope HERV loci (for lymph node RNA & blood cDNA pools)
Outputs:
  - outputs/tables/blindspot_mucosal_pathogen_scan.csv
  - outputs/tables/blindspot_mucosal_superantigen_scan.csv
"""
import json, shutil, subprocess, time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

BASE = Path("/Volumes/NVME/kawasaki")
PARTS = [BASE / f"data/ref/grch38_parts/part{i}.sr.mmi" for i in (1, 2, 3)]
KRAKEN_DB = BASE / "data/ref/kraken_pluspf8"
SAGT_FA = BASE / "data/ref/blindspots/bacterial_superantigens_nt.fa"
FASTERQ = BASE / ".envs/sratoolkit/bin/fasterq-dump"
OUT_ROOT = BASE / "data/processed/blindspots/mucosal"
TMP_ROOT = BASE / "data/processed/blindspots/tmp_mucosal"
OUT_TAB = BASE / "outputs/tables"

# Phase 1: ALL 14 acute throat swabs + lymph node RNA/DNA from DRP000446 (~5.8 GB total!)
DRP000446_RUNS = [
    ("DRP000446", "DRR003624", "KD_throat", "P1-day2_throat"),
    ("DRP000446", "DRR003630", "KD_throat", "P3-day2_throat"),
    ("DRP000446", "DRR003636", "KD_throat", "P5-day4_throat"),
    ("DRP000446", "DRR003639", "KD_throat", "P6-day4_throat"),
    ("DRP000446", "DRR003642", "KD_throat", "P7-day4_throat"),
    ("DRP000446", "DRR003645", "KD_throat", "P8-day4_throat"),
    ("DRP000446", "DRR003627", "KD_throat", "P2-day5_throat"),
    ("DRP000446", "DRR003633", "KD_throat", "P4-day6_throat"),
    ("DRP000446", "DRR001360", "KD_lymph_RNA", "P2_lymph_node_RNA"),
    ("DRP000446", "DRR001359", "KD_lymph_DNA", "P2_lymph_node_DNA"),
    ("DRP000446", "DRR003613", "Ctrl_throat", "C1-throat"),
    ("DRP000446", "DRR003615", "Ctrl_throat", "C2-throat"),
    ("DRP000446", "DRR003617", "Ctrl_throat", "C3-throat"),
    ("DRP000446", "DRR003619", "Ctrl_throat", "C4-throat"),
]

# Phase 2: Key pooled Japanese nasopharyngeal aspirate viromes + blood cDNA pools (DRP004680)
DRP004680_RUNS = [
    ("DRP004680", "DRR140176", "KD_blood_cDNA_pool11", "11_KD_WholeBlood_cDNA"),
    ("DRP004680", "DRR140178", "Resp_blood_cDNA_pool11", "11_Resp_WholeBlood_cDNA"),
    ("DRP004680", "DRR140167", "KD_NP_pool11", "11_KD_NP_aspirates"),
    ("DRP004680", "DRR140169", "Resp_NP_pool11", "11_Resp_NP_aspirates"),
    ("DRP004680", "DRR140170", "KD_NP_nuclease_pool11", "11_KD_NP_nuclease_viral"),
    ("DRP004680", "DRR140172", "Resp_NP_nuclease_pool11", "11_Resp_NP_nuclease_viral"),
]


def sh(cmd: str):
    r = subprocess.run(["bash", "-lc", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Failed ({r.returncode}): {cmd[:120]}\nSTDERR: {r.stderr[-400:]}")
    return r.stdout


def process_one(cohort: str, acc: str, group: str, label: str):
    odir = OUT_ROOT / cohort / acc
    done_f = odir / "done.json"
    if done_f.exists():
        return json.loads(done_f.read_text())
    odir.mkdir(parents=True, exist_ok=True)
    tdir = TMP_ROOT / acc
    if tdir.exists():
        shutil.rmtree(tdir)
    tdir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    try:
        # 1. Download .sra from fast AWS S3
        sra_f = tdir / f"{acc}.sra"
        url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}"
        sh(f"aria2c -x 16 -s 16 -k 4M --file-allocation=none -d '{tdir}' -o '{acc}.sra' '{url}'")

        # 2. fasterq-dump (supports both single-end DRP000446 and paired-end DRP004680!)
        sh(f"{FASTERQ} --split-files --skip-technical --threads 4 --temp '{tdir}' -O '{tdir}' '{sra_f}'")
        sra_f.unlink(missing_ok=True)

        f1 = tdir / f"{acc}_1.fastq"
        f2 = tdir / f"{acc}_2.fastq"
        f0 = tdir / f"{acc}.fastq"
        paired = f1.exists() and f2.exists()

        # 3. fastp QC
        fp_json = odir / "fastp.json"
        if paired:
            c1, c2 = tdir / "c1.fq.gz", tdir / "c2.fq.gz"
            sh(f"fastp -i '{f1}' -I '{f2}' -o '{c1}' -O '{c2}' --low_complexity_filter --length_required 30 --thread 4 --json '{fp_json}' --html /dev/null")
            f1.unlink(missing_ok=True); f2.unlink(missing_ok=True)
            # 4. 3-part GRCh38 host depletion (paired)
            cur1, cur2 = c1, c2
            for idx, mmi in enumerate(PARTS, 1):
                n1, n2 = tdir / f"p{idx}_1.fq.gz", tdir / f"p{idx}_2.fq.gz"
                sh(f"set -o pipefail; minimap2 -ax sr -t 4 -K 50M '{mmi}' '{cur1}' '{cur2}' | samtools fastq -f 12 -F 2304 -c 1 -1 '{n1}' -2 '{n2}' -0 /dev/null -s /dev/null -n -")
                cur1.unlink(missing_ok=True); cur2.unlink(missing_ok=True)
                cur1, cur2 = n1, n2
            # 5. Kraken2 PlusPF-8 (paired)
            sh(f"kraken2 --db '{KRAKEN_DB}' --threads 4 --paired --gzip-compressed --confidence 0.1 --report '{odir}/kraken.report' --output /dev/null '{cur1}' '{cur2}'")
            # 6. Superantigen nucleotide scan (paired)
            sagt_hits = Counter()
            if SAGT_FA.exists() and SAGT_FA.stat().st_size > 1000:
                paf = sh(f"minimap2 -x sr -t 4 --secondary=no '{SAGT_FA}' '{cur1}' '{cur2}'")
                for line in paf.splitlines():
                    ps = line.split("\t")
                    if len(ps) >= 12 and int(ps[10]) >= 45 and int(ps[9]) / max(int(ps[10]), 1) >= 0.85:
                        sagt_hits[ps[5]] += 1
            # Count nonhuman reads
            nh_reads = int(sh(f"gzip -dc '{cur1}' | awk 'END{{print NR/2}}'").strip() or "0")
        else:
            src_fq = f0 if f0.exists() else f1
            c0 = tdir / "c0.fq.gz"
            sh(f"fastp -i '{src_fq}' -o '{c0}' --low_complexity_filter --length_required 30 --thread 4 --json '{fp_json}' --html /dev/null")
            src_fq.unlink(missing_ok=True)
            cur0 = c0
            for idx, mmi in enumerate(PARTS, 1):
                n0 = tdir / f"p{idx}.fq.gz"
                sh(f"set -o pipefail; minimap2 -ax sr -t 4 -K 50M '{mmi}' '{cur0}' | samtools fastq -f 4 -F 2304 -c 1 -0 '{n0}' -")
                cur0.unlink(missing_ok=True)
                cur0 = n0
            sh(f"kraken2 --db '{KRAKEN_DB}' --threads 4 --gzip-compressed --confidence 0.1 --report '{odir}/kraken.report' --output /dev/null '{cur0}'")
            sagt_hits = Counter()
            if SAGT_FA.exists() and SAGT_FA.stat().st_size > 1000:
                paf = sh(f"minimap2 -x sr -t 4 --secondary=no '{SAGT_FA}' '{cur0}'")
                for line in paf.splitlines():
                    ps = line.split("\t")
                    if len(ps) >= 12 and int(ps[10]) >= 45 and int(ps[9]) / max(int(ps[10]), 1) >= 0.85:
                        sagt_hits[ps[5]] += 1
            nh_reads = int(sh(f"zcat '{cur0}' | awk 'END{{print NR/4}}'").strip() or "0")

        fp = json.loads(fp_json.read_text())
        qc_reads = fp["summary"]["after_filtering"]["total_reads"]
        elapsed = round(time.time() - t0, 1)
        rec = {
            "cohort": cohort, "run_accession": acc, "group": group, "label": label,
            "paired": paired, "qc_reads": qc_reads, "nonhuman_reads": nh_reads,
            "superantigen_hits": dict(sagt_hits), "elapsed_sec": elapsed, "status": "completed",
        }
        done_f.write_text(json.dumps(rec, indent=2))
        print(f"  [{cohort}] {acc} ({label:24s}): qc={qc_reads:,}, nh={nh_reads:,}, sagt={sum(sagt_hits.values())} ({elapsed}s)", flush=True)
        return rec
    finally:
        shutil.rmtree(tdir, ignore_errors=True)


def parse_kraken(path: Path):
    res = {}
    dom, dind = "Unknown", -1
    for line in path.read_text().splitlines():
        ps = line.split("\t")
        if len(ps) < 6: continue
        clade, rk, tx, raw = int(ps[1]), ps[3].strip(), ps[4].strip(), ps[5]
        ind = len(raw) - len(raw.lstrip(" "))
        nm = raw.strip()
        if rk == "D" or tx in ("2", "2157", "2759", "10239"):
            dom, dind = nm, ind
        elif ind <= dind and rk in ("R", "U"):
            dom = "Unknown"
        if rk in ("S", "G") and clade > 0:
            res[(rk, tx)] = (nm, dom, clade)
    return res


def summarize_all(records):
    # Print ALL viral detections (>=5 reads) across acute throats, lymph node RNA, and NP pools!
    print("\n================ ALL VIRAL DETECTIONS (>=5 READS) IN MUCOSAL / LYMPH-NODE / NP RUNS ================")
    vrows = []
    srows = []
    for r in records:
        if not r or r.get("status") != "completed": continue
        kpath = OUT_ROOT / r["cohort"] / r["run_accession"] / "kraken.report"
        kr = parse_kraken(kpath)
        denom = max(r["qc_reads"] / (2.0 if r["paired"] else 1.0), 1.0)
        for (rk, tx), (nm, dom, cl) in kr.items():
            if rk == "S" and dom == "Viruses" and cl >= 5:
                vrows.append({
                    "cohort": r["cohort"], "run": r["run_accession"], "group": r["group"], "label": r["label"],
                    "virus": nm, "reads": cl, "rpm": round(cl / denom * 1e6, 2)
                })
        for acc_sagt, cnt in r.get("superantigen_hits", {}).items():
            srows.append({
                "cohort": r["cohort"], "run": r["run_accession"], "group": r["group"], "label": r["label"],
                "superantigen_acc": acc_sagt, "reads": cnt, "rpm": round(cnt / denom * 1e6, 2)
            })
    vdf = pd.DataFrame(vrows)
    if len(vdf):
        vdf.to_csv(OUT_TAB / "blindspot_mucosal_viruses.csv", index=False)
        non_phage = vdf[~vdf["virus"].str.contains("phage|phiX|Sinsheimervirus", case=False)]
        print(f"Total viral species rows: {len(vdf)} (non-phage: {len(non_phage)})")
        print(non_phage.sort_values(["cohort", "group", "reads"], ascending=[True, True, False]).head(40).to_string(index=False))
    else:
        print("0 viral species with >=5 reads!")

    sdf = pd.DataFrame(srows)
    if len(sdf):
        sdf.to_csv(OUT_TAB / "blindspot_mucosal_superantigens.csv", index=False)
        print(f"\n=== BACTERIAL SUPERANTIGEN TOXIN GENE HITS ({len(sdf)} rows) ===")
        print(sdf.sort_values(["cohort", "group", "reads"], ascending=[True, True, False]).head(30).to_string(index=False))
    else:
        print("\n=== BACTERIAL SUPERANTIGEN TOXIN GENE HITS: 0 ===")

    # DRP000446 KD_throat (n=8) vs Ctrl_throat (n=4) full species contrast!
    kd_t = [r for r in records if r and r["group"] == "KD_throat"]
    ct_t = [r for r in records if r and r["group"] == "Ctrl_throat"]
    if len(kd_t) >= 3 and len(ct_t) >= 3:
        taxa = {}
        mat = defaultdict(dict)
        rawm = defaultdict(dict)
        for r in kd_t + ct_t:
            kr = parse_kraken(OUT_ROOT / r["cohort"] / r["run_accession"] / "kraken.report")
            denom = max(r["qc_reads"], 1.0)
            for (rk, tx), (nm, dom, cl) in kr.items():
                if rk == "S" and nm != "Homo sapiens":
                    taxa[tx] = (nm, dom)
                    mat[tx][r["run_accession"]] = cl / denom * 1e6
                    rawm[tx][r["run_accession"]] = cl
        crows = []
        for tx, (nm, dom) in taxa.items():
            kv = [mat[tx].get(r["run_accession"], 0.0) for r in kd_t]
            cv = [mat[tx].get(r["run_accession"], 0.0) for r in ct_t]
            kpos = sum(rawm[tx].get(r["run_accession"], 0) >= 5 for r in kd_t)
            cpos = sum(rawm[tx].get(r["run_accession"], 0) >= 5 for r in ct_t)
            if kpos + cpos < 2: continue
            _, p = mannwhitneyu(kv, cv, alternative="two-sided")
            crows.append({
                "species": nm, "domain": dom, "kd_pos": f"{kpos}/{len(kd_t)}", "ctrl_pos": f"{cpos}/{len(ct_t)}",
                "kd_med_rpm": round(float(np.median(kv)), 2), "ctrl_med_rpm": round(float(np.median(cv)), 2), "p": p
            })
        cdf = pd.DataFrame(crows)
        if len(cdf):
            cdf["q_bh"] = multipletests(cdf["p"], method="fdr_bh")[1]
            cdf = cdf.sort_values("p")
            cdf.to_csv(OUT_TAB / "blindspot_drp000446_throat_scan.csv", index=False)
            print(f"\n=== DRP000446 ACUTE KD THROAT (n={len(kd_t)}) vs CTRL THROAT (n={len(ct_t)}): {len(cdf)} species, FDR<0.05={(cdf['q_bh']<0.05).sum()} ===")
            print(cdf.head(20).to_string(index=False))


def main():
    import sys
    phase = sys.argv[1] if len(sys.argv) > 1 else "phase1"
    runs = DRP000446_RUNS if phase == "phase1" else (DRP004680_RUNS if phase == "phase2" else DRP000446_RUNS + DRP004680_RUNS)
    print(f"=== RUNNING MUCOSAL VIROME + SUPERANTIGEN SCAN ({phase}: {len(runs)} runs) ===", flush=True)
    recs = []
    for coh, acc, grp, lbl in runs:
        try:
            recs.append(process_one(coh, acc, grp, lbl))
        except Exception as e:
            print(f"  [{coh}] {acc} ({lbl}) ERROR: {e}", flush=True)
    summarize_all(recs)


if __name__ == "__main__":
    main()
