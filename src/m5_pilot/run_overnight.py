from __future__ import annotations

import json
import shutil
import threading
import time
import traceback
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from src.common.paths import OUTPUTS, ROOT
from src.m5_pilot.followup import write_followup
from src.m5_pilot.stream_run import (
    TMP,
    WORK,
    _download_sra_file,
    _find_fasterq_dump,
    _head_s3_sra,
    disk_bytes,
    prepare_run_tmp,
    process_bcr_run,
    process_pathogen_run,
)
from src.run_m5_pilot import (
    META,
    analyze_bcr,
    build_manifests,
    write_pathogen_scan,
    write_sample_manifest,
)

STATUS_PATH = OUTPUTS / "m5_overnight_status.json"
PREFETCH_DISK_SOFT_CAP = 48 * 1024**3  # leave >=12 GB headroom under 60 GB cap
MAX_TMP_BYTES_FOR_PREFETCH = 14 * 1024**3
MAX_PREFETCH_WORKERS = 3


def is_run_cached(run_accession: str) -> bool:
    tmp = TMP / run_accession
    u1, u2 = tmp / f"{run_accession}_1.fastq", tmp / f"{run_accession}_2.fastq"
    if u1.exists() and u2.exists() and u1.stat().st_size > 0 and u2.stat().st_size > 0:
        return True
    sra = tmp / f"{run_accession}.sra"
    ctrl = tmp / f"{run_accession}.sra.aria2"
    if sra.exists() and sra.stat().st_size > 0 and not ctrl.exists():
        return True
    return False


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def current_m5_disk_bytes() -> int:
    return (
        disk_bytes(ROOT / "data" / "ref")
        + disk_bytes(WORK)
        + disk_bytes(ROOT / "data" / "raw" / "m5_pilot")
    )


def interleave_gse_runs(frame: pd.DataFrame) -> pd.DataFrame:
    """Order included GSE178491 runs alternating KD and febrile_control, smallest first."""
    todo = frame.loc[frame["include_in_pilot"]].copy()
    kd = todo.loc[todo["group"].eq("KD")].sort_values(
        by=["fastq_bytes_sum", "run_accession"], ascending=[True, True]
    )
    fc = todo.loc[todo["group"].eq("febrile_control")].sort_values(
        by=["fastq_bytes_sum", "run_accession"], ascending=[True, True]
    )
    kd_rows = list(kd.to_dict(orient="records"))
    fc_rows = list(fc.to_dict(orient="records"))
    ordered = []
    for i in range(max(len(kd_rows), len(fc_rows))):
        if i < len(kd_rows):
            ordered.append(kd_rows[i])
        if i < len(fc_rows):
            ordered.append(fc_rows[i])
    return pd.DataFrame(ordered)


def is_run_done(cohort: str, run_accession: str) -> bool:
    if cohort == "SRP594059":
        out_dir = WORK / "bcr" / run_accession
        return (out_dir / "done.json").exists() and (out_dir / f"{run_accession}_report.tsv").exists()
    out_dir = WORK / "pathogen" / run_accession
    return (out_dir / "done.json").exists()


def write_status(state: dict) -> None:
    state["updated_at"] = utc_now()
    state["disk_gb"] = round(current_m5_disk_bytes() / (1024**3), 2)
    STATUS_PATH.parent.mkdir(parents=True, exist_ok=True)
    STATUS_PATH.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")


def prefetch_sra_one(
    cohort: str,
    run_accession: str,
    stop_event: threading.Event,
    priority_acc_ref: list[str | None],
) -> tuple[str, bool, str]:
    if stop_event.is_set() or is_run_done(cohort, run_accession):
        return run_accession, True, "already_done"
    if is_run_cached(run_accession):
        return run_accession, True, "already_cached"
    if not _find_fasterq_dump():
        return run_accession, False, "no_fasterq_dump"

    # Wait politely if disk budget is tight — EXCEPT for the head-of-line run compute is waiting on!
    while not stop_event.is_set():
        if priority_acc_ref[0] == run_accession or is_run_cached(run_accession):
            break
        total_used = current_m5_disk_bytes()
        tmp_used = disk_bytes(TMP)
        if total_used < PREFETCH_DISK_SOFT_CAP and tmp_used < MAX_TMP_BYTES_FOR_PREFETCH:
            break
        time.sleep(3)
    if stop_event.is_set():
        return run_accession, False, "stopped"
    if is_run_cached(run_accession):
        return run_accession, True, "already_cached"

    subdir = "bcr" if cohort == "SRP594059" else "pathogen"
    out_dir = WORK / subdir / run_accession
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "commands.log"
    tmp = prepare_run_tmp(run_accession)

    s3_info = _head_s3_sra(run_accession)
    if s3_info is None:
        return run_accession, False, "no_s3_object"
    s3_url, s3_size = s3_info
    sra_path = tmp / f"{run_accession}.sra"
    ok = _download_sra_file(s3_url, sra_path, log_path, s3_size)
    return run_accession, ok, "s3_prefetched" if ok else "s3_download_failed"


def run_cohort_pipelined(
    cohort_name: str,
    ordered_df: pd.DataFrame,
    kind: str,
    manifests: dict[str, pd.DataFrame],
    state: dict,
    checkpoint_every: int = 4,
) -> list[dict]:
    records = ordered_df.to_dict(orient="records")
    pending = [rec for rec in records if not is_run_done(cohort_name, str(rec["run_accession"]))]
    already_done = len(records) - len(pending)
    print(
        f"[{utc_now()}] === COHORT {cohort_name} ({kind}): total={len(records)}, already_done={already_done}, pending={len(pending)} ===",
        flush=True,
    )
    state["current_cohort"] = cohort_name
    state["cohorts"][cohort_name] = {
        "total": len(records),
        "completed": already_done,
        "failed": 0,
        "pending": len(pending),
    }
    write_status(state)

    if not pending:
        return []

    stop_event = threading.Event()
    results: list[dict] = []
    # Keep at most MAX_PREFETCH_WORKERS futures submitted ahead of the compute cursor
    pending_queue = deque(pending)
    in_flight: deque[tuple[dict, object]] = deque()
    priority_acc_ref: list[str | None] = [str(pending[0]["run_accession"]) if pending else None]

    with ThreadPoolExecutor(max_workers=MAX_PREFETCH_WORKERS) as pool:
        def fill_prefetch() -> None:
            while len(in_flight) < MAX_PREFETCH_WORKERS and pending_queue:
                rec = pending_queue.popleft()
                acc = str(rec["run_accession"])
                fut = pool.submit(prefetch_sra_one, cohort_name, acc, stop_event, priority_acc_ref)
                in_flight.append((rec, fut))

        fill_prefetch()
        processed_since_checkpoint = 0

        while in_flight:
            rec, fut = in_flight.popleft()
            acc = str(rec["run_accession"])
            priority_acc_ref[0] = acc
            # Wait for this run's prefetch to finish (while other workers keep downloading!)
            try:
                _, pref_ok, pref_msg = fut.result()
                print(f"[{utc_now()}] prefetch {cohort_name} {acc}: {pref_msg}", flush=True)
            except Exception as exc:
                print(f"[{utc_now()}] prefetch {cohort_name} {acc} error: {exc}", flush=True)

            # Immediately queue the next run for prefetching while we compute this one
            fill_prefetch()
            priority_acc_ref[0] = str(in_flight[0][0]["run_accession"]) if in_flight else None

            # Single-threaded compute step (safe for 16 GB RAM, full 8 threads)
            state["active_compute_run"] = f"{cohort_name}:{acc}"
            write_status(state)
            try:
                if kind == "pathogen":
                    res = process_pathogen_run(
                        acc,
                        str(rec["fastq_ftp"]),
                        threads=8,
                        fastq_bytes=str(rec.get("fastq_bytes", "")),
                    )
                else:
                    res = process_bcr_run(acc, str(rec["fastq_ftp"]), threads=8)
                res["status"] = res.get("status", "completed")
            except Exception as exc:
                traceback.print_exc()
                # Clean up broken tmp dir so disk never leaks
                shutil.rmtree(TMP / acc, ignore_errors=True)
                res = {"run_accession": acc, "status": "failed", "error": str(exc)}

            res["cohort"] = cohort_name
            res["group"] = rec["group"]
            res["molecule"] = rec["molecule"]
            results.append(res)
            if res["status"] == "completed":
                state["cohorts"][cohort_name]["completed"] += 1
            else:
                state["cohorts"][cohort_name]["failed"] += 1
            state["cohorts"][cohort_name]["pending"] = max(
                0, state["cohorts"][cohort_name]["pending"] - 1
            )
            state["active_compute_run"] = None
            print(
                f"[{utc_now()}] DONE {cohort_name} {acc} -> {res['status']} "
                f"({state['cohorts'][cohort_name]['completed']}/{len(records)})",
                flush=True,
            )
            write_status(state)

            processed_since_checkpoint += 1
            if processed_since_checkpoint >= checkpoint_every:
                write_sample_manifest(manifests, results)
                processed_since_checkpoint = 0

    checkpoint_outputs(manifests, results, kind)
    return results


def checkpoint_outputs(manifests: dict[str, pd.DataFrame], results: list[dict], kind: str) -> None:
    try:
        if kind == "pathogen":
            scan = write_pathogen_scan(manifests)
            write_followup(
                pd.concat(
                    [manifests["DRP006594"], manifests["SRP229553"], manifests["GSE178491"]],
                    ignore_index=True,
                ),
                scan,
            )
        else:
            bcr_done = [
                acc
                for acc in manifests["SRP594059"]["run_accession"]
                if (WORK / "bcr" / str(acc) / f"{acc}_report.tsv").exists()
            ]
            if len(bcr_done) >= 2:
                analyze_bcr(manifests["SRP594059"])
        write_sample_manifest(manifests, results)
    except Exception as exc:
        print(f"[{utc_now()}] checkpoint warning: {exc}", flush=True)


def main() -> None:
    manifests = build_manifests()
    gate = json.loads((META / "m5_sampling_lock.json").read_text(encoding="utf-8"))[
        "srp594059_library_gate"
    ]
    state = {
        "started_at": utc_now(),
        "status": "running",
        "current_cohort": None,
        "active_compute_run": None,
        "cohorts": {},
    }
    write_status(state)

    all_results: list[dict] = []

    # 1. SRP229553 (smallest first)
    srp_df = (
        manifests["SRP229553"]
        .loc[manifests["SRP229553"]["include_in_pilot"]]
        .sort_values(by=["fastq_bytes_sum", "run_accession"], ascending=[True, True])
    )
    all_results.extend(run_cohort_pipelined("SRP229553", srp_df, "pathogen", manifests, state, checkpoint_every=3))

    # 2. SRP594059 (Pilot B BCR repertoire, smallest first)
    if gate:
        bcr_df = (
            manifests["SRP594059"]
            .loc[manifests["SRP594059"]["include_in_pilot"]]
            .sort_values(by=["fastq_bytes_sum", "run_accession"], ascending=[True, True])
        )
        all_results.extend(run_cohort_pipelined("SRP594059", bcr_df, "bcr", manifests, state, checkpoint_every=4))

    # 3. GSE178491 (Pilot A main: locked seed=42 15+15, interleaved KD / febrile_control smallest first)
    gse_df = interleave_gse_runs(manifests["GSE178491"])
    all_results.extend(run_cohort_pipelined("GSE178491", gse_df, "pathogen", manifests, state, checkpoint_every=4))

    # Final full refresh of all tables
    scan = write_pathogen_scan(manifests)
    write_followup(
        pd.concat(
            [manifests["DRP006594"], manifests["SRP229553"], manifests["GSE178491"]],
            ignore_index=True,
        ),
        scan,
    )
    if gate:
        analyze_bcr(manifests["SRP594059"])
    write_sample_manifest(manifests, all_results)
    (OUTPUTS / "m5_pilot_handoff.json").write_text(
        json.dumps({"stage": "overnight_all", "n_results": len(all_results)}, indent=2) + "\n",
        encoding="utf-8",
    )
    state["status"] = "completed"
    state["current_cohort"] = None
    state["finished_at"] = utc_now()
    write_status(state)
    print(f"[{utc_now()}] ALL COHORTS COMPLETED!", flush=True)


if __name__ == "__main__":
    main()
