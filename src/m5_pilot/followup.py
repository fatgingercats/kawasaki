from __future__ import annotations

import gzip
import math
from collections import Counter
from pathlib import Path

import pandas as pd

from src.common.paths import ROOT, TABLES
from src.m5_pilot.stream_run import WORK

REF_DIR = ROOT / "data" / "ref"


def _entropy(seq: str) -> float:
    seq = seq.upper()
    n = len(seq)
    if n == 0:
        return float("nan")
    counts = [seq.count(base) for base in "ACGT"]
    known = sum(counts)
    if known == 0:
        return 0.0
    return float(-sum((c / known) * math.log2(c / known) for c in counts if c))


def descendant_taxids(report: Path, taxid: str) -> set[str]:
    lines = report.read_text(encoding="utf-8", errors="replace").splitlines()
    start = None
    indent = None
    found = {str(taxid)}
    for i, line in enumerate(lines):
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        if parts[4].strip() == str(taxid):
            start = i
            indent = len(parts[5]) - len(parts[5].lstrip(" "))
            break
    if start is None:
        return found
    for line in lines[start + 1 :]:
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        child_indent = len(parts[5]) - len(parts[5].lstrip(" "))
        if child_indent <= indent:
            break
        found.add(parts[4].strip())
    return found


def _assigned_ids(kraken_out: Path, taxids: set[str]) -> set[str]:
    ids = set()
    opener = gzip.open if str(kraken_out).endswith(".gz") else open
    with opener(kraken_out, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[0] == "C" and parts[2] in taxids:
                ids.add(parts[1])
    return ids


def _sequences(fastq_gz: Path, ids: set[str]) -> list[str]:
    seqs = []
    if not fastq_gz.exists() or not ids:
        return seqs
    with gzip.open(fastq_gz, "rt", encoding="utf-8", errors="replace") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().strip()
            handle.readline()
            handle.readline()
            read_id = header[1:].split()[0]
            if read_id in ids or read_id.split("/")[0] in ids:
                seqs.append(seq)
    return seqs


def local_reference_for(name: str) -> Path | None:
    tokens = [token for token in str(name).lower().replace("_", " ").split() if len(token) >= 4]
    if not tokens:
        return None
    for path in REF_DIR.rglob("*"):
        if not path.is_file():
            continue
        lowered = path.name.lower()
        if any(token in lowered for token in tokens) and path.suffix.lower() in {".fa", ".fna", ".fasta", ".gz"}:
            return path
    return None


def followup_taxon(manifest: pd.DataFrame, taxid: str, name: str) -> pd.DataFrame:
    rows = []
    reference = local_reference_for(name)
    for row in manifest.itertuples(index=False):
        run_dir = WORK / "pathogen" / row.run_accession
        report = run_dir / "kraken.report"
        kraken_out = run_dir / "kraken.out.gz"
        if not report.exists() or not kraken_out.exists():
            continue
        taxids = descendant_taxids(report, str(taxid))
        ids = _assigned_ids(kraken_out, taxids)
        seqs = _sequences(run_dir / f"{row.run_accession}_nonhuman_1.fastq.gz", ids)
        seqs += _sequences(run_dir / f"{row.run_accession}_nonhuman_2.fastq.gz", ids)
        counts = Counter(seqs)
        top_n = counts.most_common(1)[0][1] if counts else 0
        entropies = [_entropy(seq) for seq in seqs]
        lengths = [len(seq) for seq in seqs]
        rows.append(
            {
                "cohort": row.cohort,
                "run_accession": row.run_accession,
                "group": row.group,
                "molecule": row.molecule,
                "taxid": str(taxid),
                "name": name,
                "assigned_taxids": ";".join(sorted(taxids)),
                "n_assigned_pairs": len(ids),
                "n_sequences": len(seqs),
                "n_unique_sequences": len(counts),
                "unique_fraction": (len(counts) / len(seqs)) if seqs else float("nan"),
                "most_common_sequence_fraction": (top_n / len(seqs)) if seqs else float("nan"),
                "median_length": float(pd.Series(lengths).median()) if lengths else float("nan"),
                "median_base_entropy": float(pd.Series(entropies).median()) if entropies else float("nan"),
                "coverage_uniformity": "unidentifiable_no_local_reference" if reference is None else "local_reference_present_not_aligned",
                "local_reference": "" if reference is None else str(reference),
                "evidence_label": "[O]" if seqs else "[U]",
            }
        )
    return pd.DataFrame(rows)


def write_followup(manifest: pd.DataFrame, scan: pd.DataFrame) -> pd.DataFrame:
    triggered = scan.loc[scan["followup_trigger"].fillna(False), ["cohort", "taxid", "name"]].drop_duplicates()
    frames = []
    for row in triggered.itertuples(index=False):
        block = manifest.loc[manifest["cohort"].eq(row.cohort) & manifest["include_in_pilot"]]
        frames.append(followup_taxon(block, str(row.taxid), row.name))
    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    TABLES.mkdir(parents=True, exist_ok=True)
    out.to_csv(TABLES / "m5_pilot_followup.csv", index=False)
    return out
