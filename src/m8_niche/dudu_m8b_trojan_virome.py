#!/usr/bin/env python3
"""
M8B (Staged Zero-Cache-Thrash Edition):
Untouched Deep-Niche / Trojan-Horse Intracellular Pathogen Hunt on Dudu PC (11 GB WSL RAM):
  1) PRJDB9066 (Japan, 17 samples): Acute KD pre-IVIG / post-IVIG / CAL-pre / Healthy
     5'-cap CAGE-seq (captures 5'-capped intracellular viral mRNAs directly in WBC/PBMC)
  2) PRJNA1338940 (2025, 20 samples): 10 Acute KD WBC vs 10 Febrile Control WBC
     (deep paired-end WBC RNA-seq; equal-depth 500k pairs = 1.0M reads/sample)
  3) PRJNA826467 (GSE200743, 6 runs): <24h Pre-IVIG KD vs Febrile Control 10x scRNA-seq
     (biological R2 reads; 1.0M reads/sample — captures 3'-polyA viral mRNAs!)

Why Staged?
  WSL2 has 11 GB RAM; GRCh38 (3x ~3GB .mmi) and Kraken2 (8GB) thrash page cache if
  interleaved per sample. By running:
    Stage A: Parallel ENA download + fastp QC (4 concurrent streams)
    Stage B: Batch host depletion (part1 across all runs -> part2 -> part3; each index loaded ONCE)
    Stage C: Batch Kraken2 across all runs (8GB DB loaded ONCE into RAM/page cache)
    Stage D: Pooled KD MEGAHIT assembly -> DIAMOND Viral+PalmDB & Superantigens + Rowley 6-frame
             -> minimap2 cross-mapping across ALL KD & Control runs + Mann-Whitney U + BH-FDR.
"""
import os, sys, time, json, urllib.request, subprocess
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

os.environ["PATH"] = "/home/dmin/kawasaki/mamba/envs/kd/bin:" + os.environ.get("PATH", "")

WORK = Path("/home/dmin/kawasaki/m8_niche/m8b_virome")
OUT = WORK / "out"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

GRCH38_PARTS = [
    "/home/dmin/kawasaki/ref/grch38_parts/part1.sr.mmi",
    "/home/dmin/kawasaki/ref/grch38_parts/part2.sr.mmi",
    "/home/dmin/kawasaki/ref/grch38_parts/part3.sr.mmi",
]
KRAKEN_DB = "/home/dmin/kawasaki/ref/kraken_pluspf8"
VIRAL_PALMDB_DMND = "/home/dmin/kawasaki/ref/viral_and_palmdb.dmnd"
SUPERANTIGEN_DMND = "/home/dmin/kawasaki/ref/superantigens.dmnd"

THREADS = 16
DL_WORKERS = 4
ROWLEY_MOTIFS = [
    "PMLFQSIV", "MLFQSIV", "PMLFQS", "DRPMLFQ",
    "ALYQDID", "REALYQD", "DREALYQ", "PAVIPDR",
]


def fetch_ena_runs(project):
    cache = WORK / f"ena_{project}.tsv"
    if cache.exists() and cache.stat().st_size > 100:
        txt = cache.read_text(encoding="utf-8", errors="ignore")
    else:
        u = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={project}&result=read_run&fields=run_accession,sample_alias,sample_title,library_layout,read_count,fastq_ftp&format=tsv"
        txt = ""
        for attempt in range(5):
            try:
                req = urllib.request.Request(u, headers={"User-Agent": "KD-M8B/2.0"})
                txt = urllib.request.urlopen(req, timeout=60).read().decode("utf-8", errors="ignore")
                if len(txt.splitlines()) >= 2:
                    cache.write_text(txt, encoding="utf-8")
                    break
            except Exception as e:
                print(f"  [ENA retry {attempt+1}/5] {project}: {e}", flush=True)
                time.sleep(3 * (attempt + 1))
    lines = [l.split("\t") for l in txt.strip().splitlines() if l.strip()]
    hdr = lines[0]
    return [dict(zip(hdr, row)) for row in lines[1:]]


def peek_mean_read_len(ftp_url):
    url = "https://" + ftp_url if not ftp_url.startswith("http") else ftp_url
    cmd = f"curl -sS --max-time 30 '{url}' 2>/dev/null | gzip -dc 2>/dev/null | head -n 400"
    r = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    lines = r.stdout.splitlines()
    lens = [len(lines[i].strip()) for i in range(1, len(lines), 4)]
    return float(np.mean(lens)) if lens else 100.0


def stream_head_fastq(ftp_url, out_fq, n_reads):
    url = "https://" + ftp_url if not ftp_url.startswith("http") else ftp_url
    n_lines = n_reads * 4
    cmd = f"curl -sS --max-time 240 --retry 2 '{url}' 2>/dev/null | gzip -dc 2>/dev/null | head -n {n_lines} > '{out_fq}'"
    subprocess.run(["bash", "-c", cmd], check=False)
    if not out_fq.exists() or out_fq.stat().st_size < 10_000:
        return 0
    return sum(1 for _ in open(out_fq, "rb")) // 4


def stage_a_download_qc(run_spec, max_reads, wsub, min_len=30):
    rid = run_spec["run"]
    rdir = wsub / rid
    rdir.mkdir(parents=True, exist_ok=True)
    unmapped_fq = rdir / "unmapped.fq"
    k2_rep = rdir / "k2.report"
    q1 = rdir / "q1.fq"
    q2 = rdir / "q2.fq"

    if k2_rep.exists() and unmapped_fq.exists() and unmapped_fq.stat().st_size > 100:
        return {"run": rid, "label": run_spec["label"], "group": run_spec["group"],
                "status": "cached", "mode": "cached", "n_qc": -1}
    if unmapped_fq.exists() and unmapped_fq.stat().st_size > 100:
        return {"run": rid, "label": run_spec["label"], "group": run_spec["group"],
                "status": "unmapped_ready", "mode": "cached", "n_qc": -1}
    if q1.exists() and q1.stat().st_size > 10_000:
        n_qc = sum(1 for _ in open(q1, "rb")) // 4
        mode = "pe" if (q2.exists() and q2.stat().st_size > 10_000) else "se"
        return {"run": rid, "label": run_spec["label"], "group": run_spec["group"],
                "status": "qc_ready", "mode": mode, "n_qc": n_qc}

    t0 = time.time()
    urls = [u for u in run_spec["ftp"].split(";") if u.strip()]
    is_paired = run_spec["paired"] and len(urls) >= 2
    if is_paired:
        r1_len = peek_mean_read_len(urls[0])
        is_10x = (r1_len <= 32.0)
        if is_10x:
            r2 = rdir / "r2.fq"
            c2 = stream_head_fastq(urls[1], r2, max_reads)
            if c2 < 50_000:
                if r2.exists(): r2.unlink()
                return {"run": rid, "label": run_spec["label"], "group": run_spec["group"], "status": f"dl_short_{c2}", "mode": "fail", "n_qc": 0}
            subprocess.run(["fastp", "-i", str(r2), "-o", str(q1), "--low_complexity_filter",
                            "--length_required", str(min_len), "-w", "4", "-j", "/dev/null", "-h", "/dev/null"],
                           check=True, capture_output=True)
            r2.unlink()
            n_qc = sum(1 for _ in open(q1, "rb")) // 4
            print(f"  [DL+QC 10x-R2] {rid:12s} ({run_spec['group']:15s}) qc={n_qc:7d} ({time.time()-t0:.1f}s)", flush=True)
            return {"run": rid, "label": run_spec["label"], "group": run_spec["group"], "status": "qc_ready", "mode": "se", "n_qc": n_qc}
        else:
            r1 = rdir / "r1.fq"
            r2 = rdir / "r2.fq"
            c1 = stream_head_fastq(urls[0], r1, max_reads)
            c2 = stream_head_fastq(urls[1], r2, max_reads)
            if c1 < 50_000 or c2 < 50_000:
                for f in (r1, r2):
                    if f.exists(): f.unlink()
                return {"run": rid, "label": run_spec["label"], "group": run_spec["group"], "status": f"dl_short_{c1}_{c2}", "mode": "fail", "n_qc": 0}
            subprocess.run(["fastp", "-i", str(r1), "-I", str(r2), "-o", str(q1), "-O", str(q2),
                            "--low_complexity_filter", "--length_required", str(min_len), "-w", "4",
                            "-j", "/dev/null", "-h", "/dev/null"], check=True, capture_output=True)
            r1.unlink(); r2.unlink()
            n_qc = sum(1 for _ in open(q1, "rb")) // 4
            print(f"  [DL+QC PE]     {rid:12s} ({run_spec['group']:15s}) pairs={n_qc:7d} ({time.time()-t0:.1f}s)", flush=True)
            return {"run": rid, "label": run_spec["label"], "group": run_spec["group"], "status": "qc_ready", "mode": "pe", "n_qc": n_qc}
    else:
        r1 = rdir / "r1.fq"
        c1 = stream_head_fastq(urls[0], r1, max_reads)
        if c1 < 50_000:
            if r1.exists(): r1.unlink()
            return {"run": rid, "label": run_spec["label"], "group": run_spec["group"], "status": f"dl_short_{c1}", "mode": "fail", "n_qc": 0}
        subprocess.run(["fastp", "-i", str(r1), "-o", str(q1), "--low_complexity_filter",
                        "--length_required", str(min_len), "-w", "4", "-j", "/dev/null", "-h", "/dev/null"],
                       check=True, capture_output=True)
        r1.unlink()
        n_qc = sum(1 for _ in open(q1, "rb")) // 4
        print(f"  [DL+QC SE]     {rid:12s} ({run_spec['group']:15s}) qc={n_qc:7d} ({time.time()-t0:.1f}s)", flush=True)
        return {"run": rid, "label": run_spec["label"], "group": run_spec["group"], "status": "qc_ready", "mode": "se", "n_qc": n_qc}


def parse_k2_viruses(rep_path):
    in_vir = False
    vir_indent = None
    species = {}
    for ln in open(rep_path):
        parts = ln.rstrip("\n").split("\t")
        if len(parts) < 6: continue
        clade_reads = int(parts[1])
        rank = parts[3].strip()
        raw_name = parts[5]
        indent = len(raw_name) - len(raw_name.lstrip(" "))
        name = raw_name.strip()
        if name == "Viruses" and rank == "D":
            in_vir = True
            vir_indent = indent
            continue
        if in_vir:
            if indent <= vir_indent and rank in ("D", "R"):
                in_vir = False
                continue
            if rank == "S" and clade_reads > 0:
                species[name] = clade_reads
    return species


def translate_6frame(seq):
    tbl = {
        'ATA':'I','ATC':'I','ATT':'I','ATG':'M','ACA':'T','ACC':'T','ACG':'T','ACT':'T',
        'AAC':'N','AAT':'N','AAA':'K','AAG':'K','AGC':'S','AGT':'S','AGA':'R','AGG':'R',
        'CTA':'L','CTC':'L','CTG':'L','CTT':'L','CCA':'P','CCC':'P','CCG':'P','CCT':'P',
        'CAC':'H','CAT':'H','CAA':'Q','CAG':'Q','CGA':'R','CGC':'R','CGG':'R','CGT':'R',
        'GTA':'V','GTC':'V','GTG':'V','GTT':'V','GCA':'A','GCC':'A','GCG':'A','GCT':'A',
        'GAC':'D','GAT':'D','GAA':'E','GAG':'E','GGA':'G','GGC':'G','GGG':'G','GGT':'G',
        'TCA':'S','TCC':'S','TCG':'S','TCT':'S','TTC':'F','TTT':'F','TTA':'L','TTG':'L',
        'TAC':'Y','TAT':'Y','TAA':'*','TAG':'*','TGC':'C','TGT':'C','TGA':'*','TGG':'W',
    }
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    rc = seq.translate(comp)[::-1]
    out = []
    for s in (seq.upper(), rc.upper()):
        for f in range(3):
            out.append("".join(tbl.get(s[i:i+3], "X") for i in range(f, len(s)-2, 3)))
    return out


def analyze_cohort(cohort_name, runs_spec, max_reads, min_len=30):
    t_coh = time.time()
    print(f"\n================ M8B COHORT: {cohort_name} ({len(runs_spec)} runs) ================", flush=True)
    wsub = WORK / cohort_name
    wsub.mkdir(parents=True, exist_ok=True)

    # ---- STAGE A: Parallel Download + QC ----
    t0 = time.time()
    meta_map = {}
    with ThreadPoolExecutor(max_workers=DL_WORKERS) as ex:
        futs = {ex.submit(stage_a_download_qc, r, max_reads, wsub, min_len): r["run"] for r in runs_spec}
        for f in as_completed(futs):
            res = f.result()
            meta_map[res["run"]] = res
    meta_rows = [meta_map[r["run"]] for r in runs_spec]
    need_deplete = [m for m in meta_rows if m["status"] == "qc_ready"]
    print(f"  [Stage A done in {time.time()-t0:.1f}s] cached={sum(m['status']=='cached' for m in meta_rows)}, need_deplete={len(need_deplete)}", flush=True)

    # ---- STAGE B: Batch Host Depletion (each GRCh38 part loaded ONCE into RAM!) ----
    if need_deplete:
        for p_idx, mmi in enumerate(GRCH38_PARTS, 1):
            tp = time.time()
            for m in need_deplete:
                rdir = wsub / m["run"]
                if p_idx == 1:
                    q1, q2 = rdir / "q1.fq", rdir / "q2.fq"
                    out_p = rdir / "unmap_p1.fq"
                    if m["mode"] == "pe":
                        cmd = f"minimap2 -ax sr -t {THREADS} '{mmi}' '{q1}' '{q2}' 2>/dev/null | samtools fastq -f 12 -@ 4 - > '{out_p}' 2>/dev/null"
                    else:
                        cmd = f"minimap2 -ax sr -t {THREADS} '{mmi}' '{q1}' 2>/dev/null | samtools fastq -f 4 -@ 4 - > '{out_p}' 2>/dev/null"
                    subprocess.run(["bash", "-c", cmd], check=True)
                    if q1.exists(): q1.unlink()
                    if q2.exists(): q2.unlink()
                else:
                    in_p = rdir / f"unmap_p{p_idx-1}.fq"
                    out_p = (rdir / "unmapped.fq") if p_idx == len(GRCH38_PARTS) else (rdir / f"unmap_p{p_idx}.fq")
                    cmd = f"minimap2 -ax sr -t {THREADS} '{mmi}' '{in_p}' 2>/dev/null | samtools fastq -f 4 -@ 4 - > '{out_p}' 2>/dev/null"
                    subprocess.run(["bash", "-c", cmd], check=True)
                    if in_p.exists(): in_p.unlink()
            print(f"  [Stage B part {p_idx}/3 done in {time.time()-tp:.1f}s for {len(need_deplete)} runs]", flush=True)
        for m in need_deplete:
            m["status"] = "unmapped_ready"

    # ---- STAGE C: Batch Kraken2 (8GB DB stays HOT in OS page cache!) ----
    need_k2 = [m for m in meta_rows if m["status"] == "unmapped_ready"]
    if need_k2:
        tk = time.time()
        for m in need_k2:
            rdir = wsub / m["run"]
            ufq = rdir / "unmapped.fq"
            k2_rep = rdir / "k2.report"
            subprocess.run(["kraken2", "--db", KRAKEN_DB, "--threads", str(THREADS), "--confidence", "0.1",
                            "--report", str(k2_rep), "--output", "/dev/null", str(ufq)],
                           check=True, capture_output=True)
            m["n_unmapped"] = sum(1 for _ in open(ufq, "rb")) // 4
            m["status"] = "ok"
        print(f"  [Stage C Kraken2 done in {time.time()-tk:.1f}s for {len(need_k2)} runs]", flush=True)

    # Fill n_unmapped for cached runs
    for m in meta_rows:
        ufq = wsub / m["run"] / "unmapped.fq"
        if "n_unmapped" not in m and ufq.exists():
            m["n_unmapped"] = sum(1 for _ in open(ufq, "rb")) // 4

    mdf = pd.DataFrame(meta_rows)
    mdf.to_csv(OUT / f"{cohort_name}_runs.csv", index=False)

    # ---- STAGE D: Viral Stats + MEGAHIT + DIAMOND + Cross-Mapping ----
    ok_runs = [m for m in meta_rows if m["status"] in ("ok", "cached")]
    sp_mat = defaultdict(dict)
    for r in ok_runs:
        rp = wsub / r["run"] / "k2.report"
        if not rp.exists(): continue
        for sname, cnt in parse_k2_viruses(rp).items():
            sp_mat[sname][r["run"]] = cnt

    kd_runs = [r["run"] for r in ok_runs if r["group"].startswith("KD")]
    ct_runs = [r["run"] for r in ok_runs if not r["group"].startswith("KD")]

    v_rows = []
    for sname, rdict in sp_mat.items():
        kv = [rdict.get(x, 0) for x in kd_runs]
        cv = [rdict.get(x, 0) for x in ct_runs]
        if sum(kv) + sum(cv) < 3: continue
        p = mannwhitneyu(kv, cv, alternative="two-sided").pvalue if (len(kv) >= 2 and len(cv) >= 2) else np.nan
        v_rows.append({
            "species": sname,
            "kd_pos": sum(1 for x in kv if x > 0), "kd_n": len(kv), "kd_sum": sum(kv), "kd_max": max(kv) if kv else 0,
            "ctrl_pos": sum(1 for x in cv if x > 0), "ctrl_n": len(cv), "ctrl_sum": sum(cv), "ctrl_max": max(cv) if cv else 0,
            "p_mwu": p,
        })
    vdf = pd.DataFrame(v_rows)
    if len(vdf):
        valid_p = vdf["p_mwu"].notna()
        vdf["q_mwu"] = np.nan
        if valid_p.sum() > 0:
            vdf.loc[valid_p, "q_mwu"] = multipletests(vdf.loc[valid_p, "p_mwu"], method="fdr_bh")[1]
        vdf = vdf.sort_values(["kd_sum", "p_mwu"], ascending=[False, True])
    vdf.to_csv(OUT / f"{cohort_name}_kraken2_viruses.csv", index=False)
    if sp_mat:
        mat_df = pd.DataFrame(sp_mat).T.fillna(0).astype(int)
        mat_df.index.name = "species"
        mat_df.to_csv(OUT / f"{cohort_name}_kraken2_matrix.csv")
    print(f"  Kraken2 viral species (>=3 reads): {len(vdf)}, top 8:", flush=True)
    if len(vdf):
        print(vdf.head(8).to_string(index=False), flush=True)

    # Pool KD unmapped reads -> MEGAHIT
    pooled_kd = wsub / "pooled_kd_unmapped.fq"
    with open(pooled_kd, "wb") as fout:
        for rid in kd_runs:
            ufq = wsub / rid / "unmapped.fq"
            if ufq.exists():
                with open(ufq, "rb") as fin:
                    fout.write(fin.read())

    asm_dir = wsub / "megahit_kd"
    contigs_fa = asm_dir / "final.contigs.fa"
    if not contigs_fa.exists() and pooled_kd.stat().st_size > 10_000:
        subprocess.run(["rm", "-rf", str(asm_dir)], check=False)
        subprocess.run(["megahit", "-r", str(pooled_kd), "-o", str(asm_dir),
                        "--min-contig-len", "300", "-t", str(THREADS)],
                       capture_output=True, check=False)

    n_contigs = 0
    viral_hits, sag_hits, rowley_hits = [], [], []
    if contigs_fa.exists() and contigs_fa.stat().st_size > 0:
        seqs = {}
        cur = None
        for ln in open(contigs_fa):
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                seqs[cur] = []
            else:
                seqs[cur].append(ln.strip())
        seqs = {k: "".join(v) for k, v in seqs.items()}
        n_contigs = len(seqs)

        for cid, seq in seqs.items():
            for fi, prot in enumerate(translate_6frame(seq)):
                for mot in ROWLEY_MOTIFS:
                    if mot in prot:
                        rowley_hits.append({"contig": cid, "len": len(seq), "frame": fi, "motif": mot})

        for db_name, db_path, target_list in [
            ("viral_palmdb", VIRAL_PALMDB_DMND, viral_hits),
            ("superantigen", SUPERANTIGEN_DMND, sag_hits),
        ]:
            if not Path(db_path).exists():
                continue
            out_tsv = wsub / f"diamond_{db_name}.tsv"
            subprocess.run([
                "diamond", "blastx", "-d", db_path, "-q", str(contigs_fa),
                "-o", str(out_tsv), "--very-sensitive", "-e", "1e-5", "--max-target-seqs", "1",
                "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "stitle",
                "-p", str(THREADS),
            ], capture_output=True, check=False)
            if out_tsv.exists() and out_tsv.stat().st_size > 0:
                for ln in open(out_tsv):
                    p = ln.rstrip("\n").split("\t")
                    if len(p) >= 7:
                        target_list.append({
                            "contig": p[0], "len": len(seqs.get(p[0], "")),
                            "sseqid": p[1], "pident": float(p[2]), "alen": int(p[3]),
                            "evalue": float(p[4]), "bitscore": float(p[5]), "stitle": p[6],
                        })

        if viral_hits:
            hit_cids = sorted({h["contig"] for h in viral_hits})
            hit_fa = wsub / "viral_hit_contigs.fa"
            with open(hit_fa, "w") as fh:
                for cid in hit_cids:
                    if cid in seqs:
                        fh.write(f">{cid}\n{seqs[cid]}\n")
            cmap = {cid: {} for cid in hit_cids}
            for r in ok_runs:
                ufq = wsub / r["run"] / "unmapped.fq"
                if not ufq.exists() or ufq.stat().st_size < 100:
                    continue
                cmd = f"minimap2 -ax sr -t {THREADS} '{hit_fa}' '{ufq}' 2>/dev/null | samtools view -F 2308 - 2>/dev/null | cut -f3 | sort | uniq -c"
                res_m = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
                for ln in res_m.stdout.splitlines():
                    ps = ln.strip().split()
                    if len(ps) == 2 and ps[1] in cmap:
                        cmap[ps[1]][r["run"]] = int(ps[0])
            for h in viral_hits:
                d = cmap.get(h["contig"], {})
                kv = [d.get(x, 0) for x in kd_runs]
                cv = [d.get(x, 0) for x in ct_runs]
                h["kd_pos"] = sum(1 for x in kv if x > 0)
                h["kd_sum"] = sum(kv)
                h["ctrl_pos"] = sum(1 for x in cv if x > 0)
                h["ctrl_sum"] = sum(cv)
                h["p_mwu"] = mannwhitneyu(kv, cv, alternative="two-sided").pvalue if (len(kv) >= 2 and len(cv) >= 2) else np.nan

    pd.DataFrame(viral_hits).to_csv(OUT / f"{cohort_name}_diamond_viral_palmdb.csv", index=False)
    pd.DataFrame(sag_hits).to_csv(OUT / f"{cohort_name}_diamond_superantigen.csv", index=False)
    pd.DataFrame(rowley_hits).to_csv(OUT / f"{cohort_name}_rowley_hits.csv", index=False)
    print(f"  [{cohort_name} DONE in {time.time()-t_coh:.1f}s] Contigs={n_contigs} | Viral/PalmDB={len(viral_hits)} | Superantigen={len(sag_hits)} | Rowley={len(rowley_hits)}", flush=True)
    if viral_hits:
        print("  Viral/PalmDB top:", pd.DataFrame(viral_hits).sort_values("bitscore", ascending=False).head(8).to_string(index=False), flush=True)

    return {
        "cohort": cohort_name,
        "n_kd": len(kd_runs), "n_ctrl": len(ct_runs),
        "n_contigs": n_contigs,
        "n_kraken_viral_sp": len(vdf),
        "n_viral_palmdb_hits": len(viral_hits),
        "n_superantigen_hits": len(sag_hits),
        "n_rowley_hits": len(rowley_hits),
    }


def main():
    t0 = time.time()
    summaries = {}

    # 1) PRJDB9066 — Japanese acute KD 5'-cap CAGE-seq (17 runs; 1.0M reads for remaining, cached 1.5M kept)
    r_cage = fetch_ena_runs("PRJDB9066")
    spec_cage = []
    for r in r_cage:
        t = r["sample_title"].lower()
        grp = "Ctrl_Healthy" if "healthy" in t else ("KD_pre" if "pre" in t else "KD_post")
        spec_cage.append({"run": r["run_accession"], "label": r["sample_title"], "group": grp,
                          "ftp": r["fastq_ftp"], "paired": r["library_layout"] == "PAIRED"})
    summaries["PRJDB9066_CAGE"] = analyze_cohort("PRJDB9066_CAGE", spec_cage, max_reads=1_000_000, min_len=25)

    # 2) PRJNA1338940 — 2025 WBC RNA-seq (10 Acute KD vs 10 Febrile Controls; 500k pairs = 1.0M reads/sample)
    r_wbc = fetch_ena_runs("PRJNA1338940")
    spec_wbc = []
    for r in r_wbc:
        al = r["sample_alias"]
        grp = "KD_Acute_WBC" if al.lower().startswith("acute") else "Ctrl_Fever_WBC"
        spec_wbc.append({"run": r["run_accession"], "label": al, "group": grp,
                         "ftp": r["fastq_ftp"], "paired": r["library_layout"] == "PAIRED"})
    summaries["PRJNA1338940_WBC"] = analyze_cohort("PRJNA1338940_WBC", spec_wbc, max_reads=500_000, min_len=30)

    # 3) PRJNA826467 (GSE200743) — <24h Pre-IVIG KD vs Febrile Control 10x scRNA-seq (biological R2 reads; 1.0M reads/sample)
    r_sc = fetch_ena_runs("PRJNA826467")
    spec_sc = []
    for r in r_sc:
        t = r["sample_title"]
        grp = "KD_PreIVIG_scRNA" if t.startswith("KD") else "Ctrl_FC_scRNA"
        spec_sc.append({"run": r["run_accession"], "label": t, "group": grp,
                        "ftp": r["fastq_ftp"], "paired": r["library_layout"] == "PAIRED"})
    summaries["PRJNA826467_PreIVIG_scRNA"] = analyze_cohort("PRJNA826467_PreIVIG_scRNA", spec_sc, max_reads=1_000_000, min_len=30)

    summaries["elapsed_s"] = round(time.time() - t0, 1)
    (OUT / "m8b_summary.json").write_text(json.dumps(summaries, indent=2))
    print(f"\n=== ALL M8B COHORTS DONE in {summaries['elapsed_s']}s ===", flush=True)


if __name__ == "__main__":
    main()
