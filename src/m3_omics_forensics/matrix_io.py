from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

import pandas as pd

from src.m3_omics_forensics.metadata_audit import parse_sample_label


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def parse_series_matrix(path: Path) -> dict:
    titles = []
    accessions = []
    sources = []
    characteristics: list[list[str]] = []
    platform = None
    table_lines = []
    in_table = False
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("!Series_platform_id"):
                platform = line.split("\t", 1)[-1].strip().strip('"')
                if platform.startswith("!Series_platform_id"):
                    platform = line.split("=", 1)[-1].strip().strip('"')
            elif line.startswith("!Sample_title"):
                titles = next(csv.reader([line], delimiter="\t"))[1:]
            elif line.startswith("!Sample_geo_accession"):
                accessions = next(csv.reader([line], delimiter="\t"))[1:]
            elif line.startswith("!Sample_source_name_ch1"):
                sources = next(csv.reader([line], delimiter="\t"))[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                characteristics.append(next(csv.reader([line], delimiter="\t"))[1:])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                table_lines.append(line)
    expr = None
    if table_lines:
        from io import StringIO

        frame = pd.read_csv(StringIO("".join(table_lines)), sep="\t")
        if frame.shape[1] > 1 and frame.shape[0] > 0:
            frame = frame.rename(columns={frame.columns[0]: "feature_id"})
            expr = frame.set_index("feature_id")
            expr.columns = [str(col).strip('"') for col in expr.columns]
    samples = []
    n = max(len(accessions), len(titles))
    for i in range(n):
        bits = []
        if i < len(titles):
            bits.append(titles[i])
        if i < len(sources):
            bits.append(sources[i])
        for row in characteristics:
            if i < len(row):
                bits.append(row[i])
        text = "; ".join(bits)
        samples.append(
            {
                "sample_id": accessions[i] if i < len(accessions) else (titles[i] if i < len(titles) else str(i)),
                "title": titles[i] if i < len(titles) else "",
                "label_text": text,
                "label": parse_sample_label(text),
            }
        )
    return {"platform": platform, "samples": samples, "expression": expr}


def parse_soft_samples(path: Path) -> list[dict]:
    samples = []
    current = None
    with _open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("^SAMPLE"):
                if current:
                    samples.append(current)
                current = {"sample_id": line.split("=", 1)[1].strip(), "bits": []}
            elif current is not None and line.startswith("!Sample_title"):
                current["title"] = line.split("=", 1)[1].strip()
                current["bits"].append(current["title"])
            elif current is not None and (
                line.startswith("!Sample_source_name") or line.startswith("!Sample_characteristics")
            ):
                current["bits"].append(line.split("=", 1)[1].strip())
    if current:
        samples.append(current)
    for sample in samples:
        text = "; ".join(sample.get("bits") or [])
        sample["label_text"] = text
        sample["label"] = parse_sample_label(text)
        match = re.search(r"\[([^\]]+)\]", sample.get("title") or "")
        sample["matrix_column"] = match.group(1) if match else sample.get("title")
    return samples


def load_table(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, sep=None, engine="python")
    return frame


def collapse_to_symbols(expr: pd.DataFrame, probe_to_symbol: dict[str, str] | None = None) -> pd.DataFrame:
    mapped = []
    symbols = []
    for feature in expr.index:
        key = str(feature)
        symbol = None
        if probe_to_symbol and key in probe_to_symbol:
            symbol = probe_to_symbol[key]
        elif re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]*", key) and not key.startswith(("ILMN_", "ENSG", "AFFX")):
            symbol = key
        if symbol:
            mapped.append(feature)
            symbols.append(symbol.split("///")[0].strip())
    if not mapped:
        return pd.DataFrame()
    block = expr.loc[mapped].apply(pd.to_numeric, errors="coerce")
    block.index = symbols
    return block.groupby(level=0).mean()


def load_gpl_symbol_map(path: Path) -> dict[str, str]:
    mapping = {}
    with _open_text(path) as handle:
        header = None
        for line in handle:
            if line.startswith("#") or line.startswith("!") or line.startswith("^"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            row = dict(zip(header, parts))
            probe = row.get("ID")
            symbol = (row.get("Gene symbol") or "").strip()
            if probe and symbol and symbol != "":
                mapping[probe] = symbol
    return mapping
