from __future__ import annotations

import csv
from pathlib import Path

from src.common.paths import LEDGER_PATH

FIELDS = ["record_id", "module", "claim", "result_class", "evidence_label", "source", "notes"]


def write_ledger(rows: list[dict]) -> None:
    LEDGER_PATH.parent.mkdir(parents=True, exist_ok=True)
    with LEDGER_PATH.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in FIELDS})


def append_ledger(rows: list[dict]) -> None:
    existing = []
    if LEDGER_PATH.exists() and LEDGER_PATH.stat().st_size > 0:
        with LEDGER_PATH.open("r", encoding="utf-8") as handle:
            existing = list(csv.DictReader(handle))
    write_ledger(existing + rows)
