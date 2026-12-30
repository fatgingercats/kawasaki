from __future__ import annotations

import gzip
import json
import shutil
import subprocess
from pathlib import Path

from src.common.paths import ROOT
from src.m5_pilot.metadata import fastq_urls


REF_FA = ROOT / "data" / "ref" / "GRCh38.primary_assembly.genome.fa"
REF_MMI = ROOT / "data" / "ref" / "GRCh38.primary_assembly.genome.sr.mmi"
REF_PARTS_DIR = ROOT / "data" / "ref" / "grch38_parts"
KRAKEN_DB = ROOT / "data" / "ref" / "kraken_pluspf8"
WORK = ROOT / "data" / "processed" / "m5_pilot"
TMP = ROOT / "data" / "raw" / "m5_pilot" / "tmp"
PEAK_LIMIT_BYTES = 60 * 1024**3


def run(cmd: list[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as handle:
        handle.write("CMD " + " ".join(cmd) + "\n")
        handle.flush()
        proc = subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}): {' '.join(cmd)}")


def disk_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    if path.is_file():
        return path.stat().st_size
    total = 0
    for item in path.rglob("*"):
        if item.is_file():
            total += item.stat().st_size
    return total


def assert_peak_budget() -> int:
    # TMP lives inside data/raw/m5_pilot, so count data/raw/m5_pilot once.
    used = disk_bytes(ROOT / "data" / "ref") + disk_bytes(WORK) + disk_bytes(ROOT / "data" / "raw" / "m5_pilot")
    if used > PEAK_LIMIT_BYTES:
        raise RuntimeError(f"peak new disk {used} exceeds 60 GB cap")
    return used


def count_fastq_reads(path: Path) -> int:
    opener = gzip.open if str(path).endswith(".gz") else open
    lines = 0
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for _ in handle:
            lines += 1
    if lines % 4 != 0:
        raise RuntimeError(f"FASTQ line count is not a multiple of 4: {path}")
    return lines // 4


def _gzip_ok(path: Path) -> bool:
    if not path.exists() or path.stat().st_size == 0:
        return False
    proc = subprocess.run(["gzip", "-t", str(path)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
    return proc.returncode == 0


def download(url: str, dest: Path, log_path: Path, expected_bytes: int | None = None) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_error = None
    aria2 = shutil.which("aria2c")
    for attempt in range(1, 9):
        if _gzip_ok(dest):
            return
        commands = []
        if aria2:
            commands.append(
                [
                    aria2,
                    "--continue=true",
                    "--max-connection-per-server=4",
                    "--split=4",
                    "--min-split-size=1M",
                    "--file-allocation=none",
                    "--auto-file-renaming=false",
                    "--allow-overwrite=true",
                    "--max-tries=5",
                    "--retry-wait=4",
                    "--connect-timeout=30",
                    "--timeout=60",
                    "--dir",
                    str(dest.parent),
                    "--out",
                    dest.name,
                    url,
                ]
            )
        commands.append(
            [
                "curl",
                "--http1.1",
                "-L",
                "--fail",
                "--retry",
                "2",
                "--retry-delay",
                "4",
                "--connect-timeout",
                "30",
                "-C",
                "-",
                "-o",
                str(dest),
                url,
            ]
        )
        for cmd in commands:
            try:
                run(cmd, log_path)
            except RuntimeError as exc:
                last_error = str(exc)
                continue
            if _gzip_ok(dest):
                control = Path(str(dest) + ".aria2")
                control.unlink(missing_ok=True)
                return
            last_error = f"downloaded file failed gzip check: {url}"
            if (
                expected_bytes
                and dest.exists()
                and dest.stat().st_size >= expected_bytes
                and not Path(str(dest) + ".aria2").exists()
            ):
                dest.unlink()
        subprocess.run(["sleep", str(3 * attempt)], check=False)
    raise RuntimeError(last_error or f"download failed: {url}")


def _head_s3_sra(run_accession: str) -> tuple[str, int | None] | None:
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run_accession}/{run_accession}"
    proc = subprocess.run(
        ["curl", "-sI", "--max-time", "12", url],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or not proc.stdout:
        return None
    lines = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
    if not lines or " 200" not in lines[0]:
        return None
    size = None
    for line in lines[1:]:
        if line.lower().startswith("content-length:"):
            val = line.split(":", 1)[1].strip()
            if val.isdigit():
                size = int(val)
    return url, size


def _download_sra_file(url: str, dest: Path, log_path: Path, expected_bytes: int | None) -> bool:
    aria2 = shutil.which("aria2c")
    control = Path(str(dest) + ".aria2")
    for attempt in range(1, 7):
        if dest.exists() and not control.exists():
            if expected_bytes is None or dest.stat().st_size == expected_bytes:
                return True
        if aria2:
            cmd = [
                aria2,
                "--continue=true",
                "--max-connection-per-server=16",
                "--split=16",
                "--min-split-size=1M",
                "--file-allocation=none",
                "--auto-file-renaming=false",
                "--allow-overwrite=true",
                "--max-tries=6",
                "--retry-wait=4",
                "--connect-timeout=30",
                "--timeout=60",
                "--summary-interval=30",
                "--dir",
                str(dest.parent),
                "--out",
                dest.name,
                url,
            ]
        else:
            cmd = [
                "curl",
                "--http1.1",
                "-L",
                "--fail",
                "--retry",
                "3",
                "--retry-delay",
                "4",
                "--connect-timeout",
                "30",
                "-C",
                "-",
                "-o",
                str(dest),
                url,
            ]
        try:
            run(cmd, log_path)
        except RuntimeError:
            subprocess.run(["sleep", str(3 * attempt)], check=False)
            continue
        if dest.exists() and not control.exists():
            if expected_bytes is None or dest.stat().st_size == expected_bytes:
                return True
            dest.unlink(missing_ok=True)
        subprocess.run(["sleep", str(3 * attempt)], check=False)
    return False


def _find_fasterq_dump() -> str | None:
    local = ROOT / ".envs" / "sratoolkit" / "bin" / "fasterq-dump"
    if local.exists():
        return str(local)
    return shutil.which("fasterq-dump")


def fetch_paired_fastqs(
    run_accession: str,
    fastq_ftp: str,
    tmp: Path,
    log_path: Path,
    threads: int = 8,
    fastq_bytes: str | None = None,
) -> tuple[Path, Path]:
    uncomp1 = tmp / f"{run_accession}_1.fastq"
    uncomp2 = tmp / f"{run_accession}_2.fastq"
    if uncomp1.exists() and uncomp2.exists() and uncomp1.stat().st_size > 0 and uncomp2.stat().st_size > 0:
        return uncomp1, uncomp2

    fasterq = _find_fasterq_dump()
    if fasterq:
        s3_info = _head_s3_sra(run_accession)
        if s3_info is not None:
            s3_url, s3_size = s3_info
            sra_path = tmp / f"{run_accession}.sra"
            if _download_sra_file(s3_url, sra_path, log_path, s3_size):
                assert_peak_budget()
                run(
                    [
                        fasterq,
                        "--split-files",
                        "--threads",
                        str(min(threads, 8)),
                        "--outdir",
                        str(tmp),
                        "--temp",
                        str(tmp),
                        str(sra_path),
                    ],
                    log_path,
                )
                sra_path.unlink(missing_ok=True)
                # fasterq-dump names output after the file stem (<run_accession>_1.fastq)
                if uncomp1.exists() and uncomp2.exists() and uncomp1.stat().st_size > 0 and uncomp2.stat().st_size > 0:
                    return uncomp1, uncomp2
                # Clean up any single/partial outputs before ENA fallback
                for leftover in tmp.glob(f"{run_accession}*.fastq"):
                    leftover.unlink(missing_ok=True)

    urls = fastq_urls(fastq_ftp)
    if len(urls) < 2:
        raise RuntimeError(f"{run_accession} does not have paired FASTQ URLs")
    raw1 = tmp / f"{run_accession}_1.fastq.gz"
    raw2 = tmp / f"{run_accession}_2.fastq.gz"
    sizes = _expected_sizes(fastq_bytes)
    download(urls[0], raw1, log_path, sizes[0] if len(sizes) > 0 else None)
    download(urls[1], raw2, log_path, sizes[1] if len(sizes) > 1 else None)
    return raw1, raw2


def prepare_run_tmp(run_accession: str) -> Path:
    tmp = TMP / run_accession
    tmp.mkdir(parents=True, exist_ok=True)
    keep = {
        f"{run_accession}_1.fastq.gz",
        f"{run_accession}_2.fastq.gz",
        f"{run_accession}_1.fastq.gz.aria2",
        f"{run_accession}_2.fastq.gz.aria2",
        f"{run_accession}.sra",
        f"{run_accession}.sra.aria2",
        f"{run_accession}_1.fastq",
        f"{run_accession}_2.fastq",
    }
    for item in tmp.iterdir():
        if item.name in keep:
            continue
        if item.is_dir():
            shutil.rmtree(item)
        else:
            item.unlink()
    return tmp


def _expected_sizes(fastq_bytes: str | None) -> list[int]:
    sizes = []
    for part in str(fastq_bytes or "").split(";"):
        part = part.strip()
        if part.isdigit():
            sizes.append(int(part))
    return sizes


def process_pathogen_run(run_accession: str, fastq_ftp: str, threads: int = 8, fastq_bytes: str | None = None) -> dict:
    assert_peak_budget()
    out_dir = WORK / "pathogen" / run_accession
    done_path = out_dir / "done.json"
    if done_path.exists():
        return json.loads(done_path.read_text(encoding="utf-8"))

    tmp = prepare_run_tmp(run_accession)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "commands.log"

    clean1 = tmp / "clean_1.fastq.gz"
    clean2 = tmp / "clean_2.fastq.gz"
    fasterq = _find_fasterq_dump()
    sra_path = tmp / f"{run_accession}.sra"
    sra_ctrl = tmp / f"{run_accession}.sra.aria2"

    streamed_from_sra = False
    if fasterq:
        # Use already-prefetched .sra if present, otherwise fetch from AWS S3
        if not (sra_path.exists() and sra_path.stat().st_size > 0 and not sra_ctrl.exists()):
            s3_info = _head_s3_sra(run_accession)
            if s3_info is not None:
                s3_url, s3_size = s3_info
                _download_sra_file(s3_url, sra_path, log_path, s3_size)
        if sra_path.exists() and sra_path.stat().st_size > 0 and not sra_ctrl.exists():
            assert_peak_budget()
            # Stream interleaved FASTQ directly from fasterq-dump into fastp so 25-35 GB
            # of uncompressed FASTQ is never written to disk.
            run(
                [
                    "bash",
                    "-lc",
                    (
                        f"set -o pipefail; "
                        f"{fasterq} --split-spot --skip-technical --stdout "
                        f"--threads {min(threads, 6)} --temp {tmp} {sra_path} "
                        f"| fastp --stdin --interleaved_in "
                        f"-o {clean1} -O {clean2} "
                        f"--adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA "
                        f"--adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT "
                        f"--low_complexity_filter "
                        f"--thread {min(threads, 4)} "
                        f"--json {out_dir / 'fastp.json'} "
                        f"--html {out_dir / 'fastp.html'}"
                    ),
                ],
                log_path,
            )
            sra_path.unlink(missing_ok=True)
            streamed_from_sra = True

    if not streamed_from_sra:
        raw1, raw2 = fetch_paired_fastqs(run_accession, fastq_ftp, tmp, log_path, threads=threads, fastq_bytes=fastq_bytes)
        assert_peak_budget()
        run(
            [
                "fastp",
                "-i",
                str(raw1),
                "-I",
                str(raw2),
                "-o",
                str(clean1),
                "-O",
                str(clean2),
                "--detect_adapter_for_pe",
                "--low_complexity_filter",
                "--thread",
                str(min(threads, 4)),
                "--json",
                str(out_dir / "fastp.json"),
                "--html",
                str(out_dir / "fastp.html"),
            ],
            log_path,
        )
        raw1.unlink(missing_ok=True)
        raw2.unlink(missing_ok=True)

    fastp_meta = json.loads((out_dir / "fastp.json").read_text(encoding="utf-8"))
    raw_reads = int(fastp_meta["summary"]["before_filtering"]["total_reads"])
    total_qc_reads = int(fastp_meta["summary"]["after_filtering"]["total_reads"])

    unmapped1 = out_dir / f"{run_accession}_nonhuman_1.fastq.gz"
    unmapped2 = out_dir / f"{run_accession}_nonhuman_2.fastq.gz"
    part_mmis = sorted(REF_PARTS_DIR.glob("part*.sr.mmi")) if REF_PARTS_DIR.exists() else []

    if part_mmis:
        # Zero-swap multi-part streaming host depletion (mathematically identical to full GRCh38 -f 12):
        # a pair is both-unmapped to GRCh38 iff it is both-unmapped to every chromosome partition.
        cur1, cur2 = clean1, clean2
        for idx, pmmi in enumerate(part_mmis):
            is_last = idx == len(part_mmis) - 1
            if is_last:
                nxt1, nxt2 = unmapped1, unmapped2
            else:
                nxt1 = tmp / f"pass{idx + 1}_1.fastq"
                nxt2 = tmp / f"pass{idx + 1}_2.fastq"
            run(
                [
                    "bash",
                    "-lc",
                    (
                        f"set -o pipefail; "
                        f"minimap2 -ax sr -t {threads} -K 100M {pmmi} {cur1} {cur2} "
                        f"| samtools fastq -f 12 -F 2304 -1 {nxt1} -2 {nxt2} "
                        f"-0 /dev/null -s /dev/null -n -"
                    ),
                ],
                log_path,
            )
            cur1.unlink(missing_ok=True)
            cur2.unlink(missing_ok=True)
            cur1, cur2 = nxt1, nxt2
        nonhuman_pairs = count_fastq_reads(unmapped1)
        mapped_reads = max(0, total_qc_reads - nonhuman_pairs * 2)
    else:
        bam = tmp / "human.bam"
        run(
            [
                "bash",
                "-lc",
                "minimap2 -ax sr -t {threads} {ref} {r1} {r2} | samtools sort -n -@ 2 -o {bam}".format(
                    threads=threads,
                    ref=REF_MMI if REF_MMI.exists() else REF_FA,
                    r1=clean1,
                    r2=clean2,
                    bam=bam,
                ),
            ],
            log_path,
        )
        flagstat = out_dir / "flagstat.txt"
        run(["bash", "-lc", f"samtools flagstat {bam} > {flagstat}"], log_path)
        mapped_reads = 0
        for line in flagstat.read_text(encoding="utf-8").splitlines():
            if " mapped (" in line and "primary mapped" not in line and "mate mapped" not in line:
                mapped_reads = int(line.split()[0])
        run(
            [
                "bash",
                "-lc",
                (
                    f"samtools fastq -f 12 -F 2304 -1 {unmapped1} -2 {unmapped2} "
                    f"-0 /dev/null -s /dev/null -n {bam}"
                ),
            ],
            log_path,
        )
        bam.unlink(missing_ok=True)
        clean1.unlink(missing_ok=True)
        clean2.unlink(missing_ok=True)
        nonhuman_pairs = count_fastq_reads(unmapped1)
    report = out_dir / "kraken.report"
    kraken_out = out_dir / "kraken.out"
    kraken_cmd = [
        "kraken2",
        "--db",
        str(KRAKEN_DB),
        "--paired",
        "--confidence",
        "0.1",
        "--threads",
        str(threads),
        "--report",
        str(report),
        "--output",
        str(kraken_out),
        str(unmapped1),
        str(unmapped2),
    ]
    try:
        run(kraken_cmd, log_path)
        kraken_memory_mode = "default"
    except RuntimeError:
        kraken_cmd.insert(1, "--memory-mapping")
        run(kraken_cmd, log_path)
        kraken_memory_mode = "memory-mapping"

    if kraken_out.exists():
        run(["gzip", "-f", str(kraken_out)], log_path)

    shutil.rmtree(tmp, ignore_errors=True)
    peak = assert_peak_budget()
    host_rate = (mapped_reads / total_qc_reads) if total_qc_reads else None
    payload = {
        "run_accession": run_accession,
        "raw_reads": raw_reads,
        "qc_reads": total_qc_reads,
        "mapped_reads": mapped_reads,
        "human_mapping_rate": host_rate,
        "nonhuman_pairs": nonhuman_pairs,
        "nonhuman_read_fraction": ((nonhuman_pairs * 2) / raw_reads) if raw_reads else None,
        "kraken_memory_mode": kraken_memory_mode,
        "peak_new_bytes_after_run": peak,
        "status": "completed",
    }
    done_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def process_bcr_run(
    run_accession: str,
    fastq_ftp: str,
    threads: int = 4,
    max_pairs: int = 200000,
    subsample_seed: int = 42,
) -> dict:
    assert_peak_budget()
    out_dir = WORK / "bcr" / run_accession
    done_path = out_dir / "done.json"
    report = out_dir / f"{run_accession}_report.tsv"
    if done_path.exists() and report.exists():
        return json.loads(done_path.read_text(encoding="utf-8"))

    # Remove any partial TRUST4 artifacts from an interrupted prior attempt
    if out_dir.exists():
        for item in out_dir.iterdir():
            if item.name != "commands.log":
                if item.is_dir():
                    shutil.rmtree(item, ignore_errors=True)
                else:
                    item.unlink(missing_ok=True)

    tmp = prepare_run_tmp(run_accession)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "commands.log"
    raw1, raw2 = fetch_paired_fastqs(run_accession, fastq_ftp, tmp, log_path, threads=threads)
    assert_peak_budget()
    raw_reads = count_fastq_reads(raw1) + count_fastq_reads(raw2)

    # Equal-depth deterministic subsampling prevents O(N^2) TRUST4 blowup on >10M-read
    # amplicon repseq libraries and removes sequencing-depth bias across KD/KDCAL/NC.
    in1, in2 = raw1, raw2
    subsampled_pairs = raw_reads // 2
    if max_pairs and (raw_reads // 2) > max_pairs:
        sub1 = tmp / f"{run_accession}_sub_1.fastq"
        sub2 = tmp / f"{run_accession}_sub_2.fastq"
        run(["seqkit", "sample", "-n", str(max_pairs), "-s", str(subsample_seed), "-2", str(raw1), "-o", str(sub1)], log_path)
        run(["seqkit", "sample", "-n", str(max_pairs), "-s", str(subsample_seed), "-2", str(raw2), "-o", str(sub2)], log_path)
        raw1.unlink(missing_ok=True)
        raw2.unlink(missing_ok=True)
        in1, in2 = sub1, sub2
        subsampled_pairs = count_fastq_reads(in1)

    trust_dir = ROOT / ".envs" / "TRUST4"
    run(
        [
            "perl",
            str(trust_dir / "run-trust4"),
            "-f",
            str(trust_dir / "hg38_bcrtcr.fa"),
            "--ref",
            str(trust_dir / "human_IMGT+C.fa"),
            "-1",
            str(in1),
            "-2",
            str(in2),
            "-o",
            run_accession,
            "--od",
            str(out_dir),
            "-t",
            str(threads),
            "--repseq",
            "--clean",
            "1",
        ],
        log_path,
    )
    in1.unlink(missing_ok=True)
    in2.unlink(missing_ok=True)
    raw1.unlink(missing_ok=True)
    raw2.unlink(missing_ok=True)
    shutil.rmtree(tmp, ignore_errors=True)
    # Keep the CDR3 report and drop bulky intermediates if TRUST4 left them.
    for item in out_dir.iterdir():
        if item.name.endswith("_report.tsv") or item.name in {"done.json", "commands.log"}:
            continue
        if item.is_file() and item.suffix in {".fq", ".fastq", ".bam", ".out", ".fa", ".tsv"}:
            item.unlink()
    peak = assert_peak_budget()
    payload = {
        "run_accession": run_accession,
        "raw_reads": raw_reads,
        "bcr_subsampled_pairs": subsampled_pairs,
        "bcr_subsample_seed": subsample_seed if max_pairs else None,
        "report": str(report),
        "report_exists": report.exists(),
        "peak_new_bytes_after_run": peak,
        "status": "completed" if report.exists() else "failed_no_report",
        "trust4_mode": "repseq_depth_normalized_200k",
    }
    done_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload
