#!/usr/bin/env python3
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

WORK = Path("/work")
REF_PARTS = sorted((WORK / "ref" / "grch38_parts").glob("part*.sr.mmi"))
KRAKEN_DB = WORK / "ref" / "kraken_pluspf8"
VIRAL_DMND = WORK / "ref" / "viral_refseq.dmnd"
FASTERQ = "/work/sratoolkit/bin/fasterq-dump"
TRUST4_DIR = Path("/work/TRUST4")
OUT_ROOT = WORK / "out"
TMP_ROOT = WORK / "tmp"
STATUS_FILE = WORK / "aws_status.json"


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def run_cmd(cmd: list[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as fh:
        fh.write(f"[{utc_now()}] CMD {' '.join(cmd)}\n")
        fh.flush()
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed ({proc.returncode}): {' '.join(cmd[:6])}")


def fetch_sra(acc: str, tmp: Path, log_path: Path) -> Path:
    sra_path = tmp / f"{acc}.sra"
    if sra_path.exists() and sra_path.stat().st_size > 0 and not (tmp / f"{acc}.sra.aria2").exists():
        return sra_path
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}"
    run_cmd(
        [
            "aria2c",
            "-x",
            "16",
            "-s",
            "16",
            "--min-split-size=1M",
            "--file-allocation=none",
            "--auto-file-renaming=false",
            "--allow-overwrite=true",
            "--max-tries=5",
            "--retry-wait=3",
            "--summary-interval=0",
            "-d",
            str(tmp),
            "-o",
            f"{acc}.sra",
            url,
        ],
        log_path,
    )
    return sra_path


def process_one_sample(rec: dict, threads: int = 2) -> dict:
    cohort = rec["cohort"]
    acc = rec["run_accession"]
    is_coronary = cohort == "GSE64486"
    out_dir = OUT_ROOT / cohort / acc
    done_path = out_dir / "done.json"
    if done_path.exists():
        return json.loads(done_path.read_text(encoding="utf-8"))

    t0 = time.time()
    tmp = TMP_ROOT / acc
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "commands.log"

    try:
        sra_path = fetch_sra(acc, tmp, log_path)
        clean1 = tmp / "clean_1.fastq.gz"
        clean2 = tmp / "clean_2.fastq.gz"
        fastp_json = out_dir / "fastp.json"
        fastp_html = tmp / "fastp.html"

        # Stream fasterq-dump directly into fastp (zero 30GB uncompressed FASTQ on disk).
        # --disk-limit overrides fasterq-dump's 6x output heuristic since --stdout writes 0 output bytes.
        # For FFPE GSE64486 (2014 HiSeq with 3' N-tails), trim 3' low-Q tails before N filtering.
        extra_fastp = (
            "--cut_right --cut_right_mean_quality 15 --n_base_limit 15 --length_required 30"
            if is_coronary
            else ""
        )
        run_cmd(
            [
                "bash",
                "-lc",
                (
                    f"set -o pipefail; "
                    f"{FASTERQ} --split-spot --skip-technical --stdout "
                    f"--disk-limit 100G --disk-limit-tmp 100G "
                    f"--threads {threads} --temp {tmp} {sra_path} "
                    f"| fastp --stdin --interleaved_in "
                    f"-o {clean1} -O {clean2} "
                    f"--adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA "
                    f"--adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT "
                    f"--low_complexity_filter {extra_fastp} "
                    f"--thread {threads} "
                    f"--json {fastp_json} --html {fastp_html}"
                ),
            ],
            log_path,
        )
        sra_path.unlink(missing_ok=True)

        fp = json.loads(fastp_json.read_text(encoding="utf-8"))
        raw_reads = int(fp["summary"]["before_filtering"]["total_reads"])
        qc_reads = int(fp["summary"]["after_filtering"]["total_reads"])

        # For GSE64486 coronary artery tissue: extract lesion-infiltrating BCR/TCR via TRUST4
        bcr_report_exists = False
        if is_coronary:
            bcr_dir = out_dir / "bcr"
            bcr_dir.mkdir(parents=True, exist_ok=True)
            run_cmd(
                [
                    "perl",
                    str(TRUST4_DIR / "run-trust4"),
                    "-f",
                    str(TRUST4_DIR / "hg38_bcrtcr.fa"),
                    "--ref",
                    str(TRUST4_DIR / "human_IMGT+C.fa"),
                    "-1",
                    str(clean1),
                    "-2",
                    str(clean2),
                    "-o",
                    acc,
                    "--od",
                    str(bcr_dir),
                    "-t",
                    str(threads),
                    "--clean",
                    "1",
                ],
                log_path,
            )
            rep = bcr_dir / f"{acc}_report.tsv"
            bcr_report_exists = rep.exists()
            for item in bcr_dir.iterdir():
                if not item.name.endswith("_report.tsv"):
                    if item.is_dir():
                        shutil.rmtree(item, ignore_errors=True)
                    else:
                        item.unlink(missing_ok=True)

        # 3-part zero-swap streaming host depletion (fits comfortably inside 8 GB RAM!)
        parts = sorted((WORK / "ref" / "grch38_parts").glob("part*.sr.mmi"))
        nonhuman1 = tmp / f"{acc}_nonhuman_1.fastq.gz"
        nonhuman2 = tmp / f"{acc}_nonhuman_2.fastq.gz"
        cur1, cur2 = clean1, clean2
        for idx, pmmi in enumerate(parts):
            is_last = idx == len(parts) - 1
            if is_last:
                nxt1, nxt2 = nonhuman1, nonhuman2
            else:
                nxt1 = tmp / f"pass{idx + 1}_1.fastq.gz"
                nxt2 = tmp / f"pass{idx + 1}_2.fastq.gz"
            run_cmd(
                [
                    "bash",
                    "-lc",
                    (
                        f"set -o pipefail; "
                        f"minimap2 -ax sr -t {threads} -K 50M {pmmi} {cur1} {cur2} "
                        f"| samtools fastq -f 12 -F 2304 -c 1 -1 {nxt1} -2 {nxt2} "
                        f"-0 /dev/null -s /dev/null -n -"
                    ),
                ],
                log_path,
            )
            cur1.unlink(missing_ok=True)
            cur2.unlink(missing_ok=True)
            cur1, cur2 = nxt1, nxt2

        wc_out = subprocess.check_output(
            ["bash", "-lc", f"gzip -dc {nonhuman1} | wc -l"], text=True
        ).strip()
        nonhuman_pairs = int(wc_out) // 4
        mapped_reads = max(0, qc_reads - nonhuman_pairs * 2)

        # Kraken2 PlusPF-8 with --memory-mapping (safe for 8 GB RAM!) + save unclassified reads
        k_report = out_dir / "kraken.report"
        k_out = tmp / "kraken.out"
        unclass_pat = str(tmp / f"{acc}_unclass#.fastq")
        run_cmd(
            [
                "kraken2",
                "--memory-mapping",
                "--db",
                str(KRAKEN_DB),
                "--paired",
                "--confidence",
                "0.1",
                "--threads",
                str(threads),
                "--report",
                str(k_report),
                "--output",
                str(k_out),
                "--unclassified-out",
                unclass_pat,
                str(nonhuman1),
                str(nonhuman2),
            ],
            log_path,
        )
        u1 = tmp / f"{acc}_unclass_1.fastq"
        u2 = tmp / f"{acc}_unclass_2.fastq"
        out_u1 = out_dir / f"{acc}_unclass_1.fastq.gz"
        out_u2 = out_dir / f"{acc}_unclass_2.fastq.gz"
        if u1.exists() and u2.exists():
            run_cmd(["bash", "-lc", f"pigz -p {threads} -c {u1} > {out_u1} && pigz -p {threads} -c {u2} > {out_u2}"], log_path)
        run_cmd(["bash", "-lc", f"pigz -p {threads} -c {k_out} > {out_dir / 'kraken.out.gz'}"], log_path)

        shutil.rmtree(tmp, ignore_errors=True)
        payload = {
            "cohort": cohort,
            "tier": rec.get("tier", cohort),
            "run_accession": acc,
            "sample_alias": rec.get("sample_alias", ""),
            "sample_title": rec.get("sample_title", ""),
            "group": rec.get("group", ""),
            "raw_reads": raw_reads,
            "qc_reads": qc_reads,
            "mapped_reads": mapped_reads,
            "human_mapping_rate": (mapped_reads / qc_reads) if qc_reads else None,
            "nonhuman_pairs": nonhuman_pairs,
            "nonhuman_read_fraction": ((nonhuman_pairs * 2) / raw_reads) if raw_reads else None,
            "bcr_report_exists": bcr_report_exists,
            "elapsed_sec": round(time.time() - t0, 1),
            "status": "completed",
        }
        done_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        return payload
    except Exception as exc:
        traceback.print_exc()
        shutil.rmtree(tmp, ignore_errors=True)
        return {
            "cohort": cohort,
            "run_accession": acc,
            "group": rec.get("group", ""),
            "status": "failed",
            "error": str(exc),
        }


def run_novel_virus_forensics(cohort: str, records: list[dict], kd_groups: set[str], ctrl_groups: set[str]) -> dict:
    novel_dir = OUT_ROOT / "novel_virus" / cohort
    novel_dir.mkdir(parents=True, exist_ok=True)
    log_path = novel_dir / "novel_virus.log"
    threads = os.cpu_count() or 2

    kd_u1, kd_u2, ct_u1, ct_u2 = [], [], [], []
    valid_recs = []
    for rec in records:
        acc = rec["run_accession"]
        u1 = OUT_ROOT / cohort / acc / f"{acc}_unclass_1.fastq.gz"
        u2 = OUT_ROOT / cohort / acc / f"{acc}_unclass_2.fastq.gz"
        if u1.exists() and u2.exists() and u1.stat().st_size > 100:
            valid_recs.append(rec)
            if rec["group"] in kd_groups:
                kd_u1.append(str(u1))
                kd_u2.append(str(u2))
            elif rec["group"] in ctrl_groups:
                ct_u1.append(str(u1))
                ct_u2.append(str(u2))

    summary = {"cohort": cohort, "n_kd_pooled": len(kd_u1), "n_ctrl_pooled": len(ct_u1)}
    if not kd_u1:
        summary["status"] = "no_unclassified_reads"
        return summary

    megahit_out = novel_dir / "megahit_kd"
    shutil.rmtree(megahit_out, ignore_errors=True)
    run_cmd(
        [
            "megahit",
            "-1",
            ",".join(kd_u1),
            "-2",
            ",".join(kd_u2),
            "-t",
            str(threads),
            "-m",
            "0.6",
            "--min-contig-len",
            "300",
            "-o",
            str(megahit_out),
        ],
        log_path,
    )
    contigs = megahit_out / "final.contigs.fa"
    if not contigs.exists() or contigs.stat().st_size == 0:
        summary["status"] = "no_contigs"
        return summary

    dmnd_tsv = novel_dir / "diamond_viral_hits.tsv"
    run_cmd(
        [
            "diamond",
            "blastx",
            "--db",
            str(VIRAL_DMND),
            "--query",
            str(contigs),
            "--out",
            str(dmnd_tsv),
            "--outfmt",
            "6",
            "qseqid",
            "sseqid",
            "pident",
            "length",
            "evalue",
            "bitscore",
            "qlen",
            "stitle",
            "--evalue",
            "1e-5",
            "--max-target-seqs",
            "3",
            "--sensitive",
            "--threads",
            str(threads),
        ],
        log_path,
    )

    hit_ids = set()
    if dmnd_tsv.exists() and dmnd_tsv.stat().st_size > 0:
        for line in dmnd_tsv.read_text(encoding="utf-8", errors="replace").splitlines():
            parts = line.split("\t")
            if parts:
                hit_ids.add(parts[0])
    summary["n_viral_hit_contigs"] = len(hit_ids)

    viral_fa = novel_dir / "viral_hit_contigs.fa"
    if hit_ids:
        with contigs.open("r", encoding="utf-8", errors="replace") as fin, viral_fa.open("w", encoding="utf-8") as fout:
            keep = False
            for line in fin:
                if line.startswith(">"):
                    cid = line[1:].split()[0]
                    keep = cid in hit_ids
                if keep:
                    fout.write(line)

        cov_rows = []
        for rec in valid_recs:
            acc = rec["run_accession"]
            u1 = OUT_ROOT / cohort / acc / f"{acc}_unclass_1.fastq.gz"
            u2 = OUT_ROOT / cohort / acc / f"{acc}_unclass_2.fastq.gz"
            done = json.loads((OUT_ROOT / cohort / acc / "done.json").read_text(encoding="utf-8"))
            raw_reads = done.get("raw_reads") or 1
            paf = subprocess.check_output(
                ["minimap2", "-x", "sr", "-t", str(threads), str(viral_fa), str(u1), str(u2)],
                stderr=subprocess.DEVNULL,
                text=True,
            )
            counts = {}
            for line in paf.splitlines():
                cols = line.split("\t")
                if len(cols) >= 12 and int(cols[11]) >= 10:
                    cid = cols[5]
                    counts[cid] = counts.get(cid, 0) + 1
            for cid, cnt in counts.items():
                cov_rows.append(
                    {
                        "cohort": cohort,
                        "run_accession": acc,
                        "group": rec["group"],
                        "contig_id": cid,
                        "mapped_reads": cnt,
                        "rpm": cnt / raw_reads * 1e6,
                    }
                )
        import pandas as pd

        pd.DataFrame(cov_rows).to_csv(novel_dir / "viral_contig_sample_counts.csv", index=False)
        summary["n_mapped_sample_contig_rows"] = len(cov_rows)

    shutil.rmtree(megahit_out / "intermediate_contigs", ignore_errors=True)
    summary["status"] = "completed"
    (novel_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def write_status(state: dict) -> None:
    state["updated_at"] = utc_now()
    STATUS_FILE.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")


def run_batch(label: str, records: list[dict], state: dict, threads: int = 2) -> None:
    state["current_stage"] = label
    state["stages"][label] = {"total": len(records), "completed": 0, "failed": 0}
    write_status(state)
    print(f"[{utc_now()}] === STAGE {label}: {len(records)} runs (threads={threads}) ===", flush=True)
    for rec in records:
        res = process_one_sample(rec, threads=threads)
        if res.get("status") == "completed":
            state["stages"][label]["completed"] += 1
        else:
            state["stages"][label]["failed"] += 1
        done_n = state["stages"][label]["completed"]
        fail_n = state["stages"][label]["failed"]
        print(
            f"[{utc_now()}] {label} {rec['run_accession']} ({rec['group']}) -> {res.get('status')} "
            f"[{done_n}/{len(records)}, fail={fail_n}] ({res.get('elapsed_sec', '?')}s)",
            flush=True,
        )
        write_status(state)


def package_results(state: dict, name: str = "aws_results_compact.tar.gz") -> None:
    subprocess.run(
        [
            "bash",
            "-lc",
            (
                f"cd /work && tar -czf /work/{name} "
                "--exclude='*_unclass_*.fastq.gz' --exclude='kraken.out.gz' "
                "--exclude='final.contigs.fa' "
                "out aws_status.json"
            ),
        ],
        check=True,
    )
    state["tarball_bytes"] = (WORK / name).stat().st_size
    write_status(state)


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "pilot_and_coronary"
    manifest = json.loads((WORK / "aws_manifest.json").read_text(encoding="utf-8"))
    threads = os.cpu_count() or 2
    state = {"started_at": utc_now(), "mode": mode, "status": "running", "current_stage": "init", "stages": {}}
    write_status(state)

    if mode in {"pilot_and_coronary", "gse_pilot", "all"}:
        run_batch("gse178491_pilot_pending", manifest["gse178491_pilot_pending"], state, threads=threads)
        nv_gse = run_novel_virus_forensics("GSE178491", manifest["gse178491_pilot_pending"], {"KD"}, {"febrile_control"})
        state.setdefault("novel_virus", {})["GSE178491_pilot"] = nv_gse
        package_results(state, "aws_results_gse_pilot.tar.gz")

    if mode in {"pilot_and_coronary", "coronary", "all"}:
        run_batch("gse64486_coronary", manifest["gse64486_coronary"], state, threads=threads)
        nv_ca = run_novel_virus_forensics("GSE64486", manifest["gse64486_coronary"], {"KD_untreated", "KD_treated"}, {"control"})
        state.setdefault("novel_virus", {})["GSE64486"] = nv_ca
        package_results(state, "aws_results_compact.tar.gz")

    if mode == "all":
        run_batch("gse178491_expansion", manifest["gse178491_expansion"], state, threads=threads)
        all_gse = manifest["gse178491_pilot_pending"] + manifest["gse178491_expansion"]
        nv_full = run_novel_virus_forensics("GSE178491", all_gse, {"KD"}, {"febrile_control"})
        state.setdefault("novel_virus", {})["GSE178491_full"] = nv_full
        package_results(state, "aws_results_full.tar.gz")

    state["status"] = "completed"
    state["current_stage"] = "done"
    state["finished_at"] = utc_now()
    write_status(state)
    print(f"[{utc_now()}] === AWS MODE {mode} COMPLETED! ===", flush=True)


if __name__ == "__main__":
    main()
