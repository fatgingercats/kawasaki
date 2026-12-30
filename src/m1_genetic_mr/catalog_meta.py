from __future__ import annotations

import json
import re
from pathlib import Path

from src.common.paths import DATA_RAW, ROOT


STUDY_JSON = {
    "GCST90013537": DATA_RAW / "m2_audit" / "GCST90013537.json",
    "GCST90014243": DATA_RAW / "m2_audit" / "GCST90014243.json",
}

PAGE_GLOBS = [
    DATA_RAW / "m1_discovery" / "gwas_catalog",
    DATA_RAW / "m2_audit" / "gwas_live",
]


def _ints(text: str | None) -> list[int]:
    if not text or str(text).strip() in {"NA", "nan"}:
        return []
    return [int(x.replace(",", "")) for x in re.findall(r"\d[\d,]*", str(text))]


def parse_sample_counts(initial: str | None, replication: str | None = None) -> dict:
    init_vals = _ints(initial)
    repl_vals = _ints(replication)
    cases = None
    controls = None
    blob = f"{initial or ''} {replication or ''}".lower()
    if "case" in blob and "control" in blob:
        # Pair consecutive case/control counts when the catalog string uses that layout.
        case_hits = [int(x.replace(",", "")) for x in re.findall(r"([\d,]+)\s+[A-Za-z ,/-]*cases", f"{initial or ''} {replication or ''}")]
        control_hits = [int(x.replace(",", "")) for x in re.findall(r"([\d,]+)\s+[A-Za-z ,/-]*controls", f"{initial or ''} {replication or ''}")]
        if case_hits:
            cases = sum(case_hits)
        if control_hits:
            controls = sum(control_hits)
    n = None
    repl_text = str(replication or "")
    if cases is not None and controls is not None:
        n = cases + controls
    elif init_vals:
        n = sum(init_vals)
        if repl_vals and "up to" not in repl_text.lower():
            n += sum(repl_vals)
    return {"n": n, "n_cases": cases, "n_controls": controls, "case_fraction": (cases / n) if cases and n else None}


def _ingest_study(records: dict, study: dict, source: str) -> None:
    acc = study.get("accession_id")
    if not acc or acc in records:
        return
    counts = parse_sample_counts(study.get("initial_sample_size"), study.get("replication_sample_size"))
    records[acc] = {
        "accession_id": acc,
        "disease_trait": study.get("disease_trait"),
        "initial_sample_size": study.get("initial_sample_size"),
        "replication_sample_size": study.get("replication_sample_size"),
        "discovery_ancestry": study.get("discovery_ancestry"),
        "full_summary_stats_available": study.get("full_summary_stats_available"),
        "source_file": source,
        **counts,
    }


def load_catalog_records() -> dict[str, dict]:
    records: dict[str, dict] = {}
    for acc, path in STUDY_JSON.items():
        if path.exists():
            _ingest_study(records, json.loads(path.read_text(encoding="utf-8")), str(path.relative_to(ROOT)))
    for folder in PAGE_GLOBS:
        if not folder.exists():
            continue
        for path in sorted(folder.glob("*.json")):
            try:
                payload = json.loads(path.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                continue
            studies = payload.get("_embedded", {}).get("studies", []) if isinstance(payload, dict) else []
            for study in studies:
                _ingest_study(records, study, str(path.relative_to(ROOT)))
    return records
