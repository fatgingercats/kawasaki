from __future__ import annotations

from pathlib import Path

import pandas as pd

RANK_CODE = {"G": "genus", "S": "species"}


def parse_kraken_report(path: Path) -> pd.DataFrame:
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            rank = parts[3].strip()
            if rank not in RANK_CODE:
                continue
            rows.append(
                {
                    "rank": RANK_CODE[rank],
                    "taxid": parts[4].strip(),
                    "name": parts[5].strip(),
                    "clade_reads": int(float(parts[1])),
                    "taxon_reads": int(float(parts[2])),
                }
            )
    return pd.DataFrame(rows)
