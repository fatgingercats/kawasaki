from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd


def fastq_urls(fastq_ftp: str) -> list[str]:
    parts = [part.strip() for part in str(fastq_ftp or "").split(";") if part.strip()]
    paired = [part for part in parts if part.endswith("_1.fastq.gz") or part.endswith("_2.fastq.gz")]
    chosen = sorted(paired) if len(paired) >= 2 else parts
    urls = []
    for part in chosen:
        if part.startswith("http"):
            urls.append(part)
        else:
            urls.append("https://" + part.lstrip("/"))
    return urls


def fastq_bytes(value: str) -> int:
    total = 0
    for part in str(value or "").split(";"):
        part = part.strip()
        if part.isdigit():
            total += int(part)
    return total


def drp006594_group(title: str) -> str:
    text = str(title or "").lower()
    if "afebrile" in text:
        return "afebrile"
    if "healthy" in text:
        return "healthy"
    if "kawasaki" in text:
        return "KD"
    return "unclassified"


def drp006594_molecule(title: str) -> str:
    text = f" {str(title or '')} "
    if " RNA " in text:
        return "RNA"
    if " DNA " in text:
        return "DNA"
    return "unreported"


def srp229553_molecule(alias: str, experiment_title: str) -> str:
    text = f"{alias} {experiment_title}".upper()
    if re.search(r"\bRNA\b", text):
        return "RNA"
    if re.search(r"\bDNA\b", text):
        return "DNA"
    return "unreported"


def srp594059_group(alias: str) -> str:
    text = str(alias or "").strip().upper()
    if text.startswith("KDCAL"):
        return "KDCAL"
    if text.startswith("KD"):
        return "KD"
    if text.startswith("NC"):
        return "NC"
    return "unclassified"


def parse_gse178491_soft(path: Path) -> pd.DataFrame:
    opener = gzip.open if str(path).endswith(".gz") else open
    rows = []
    current: dict[str, str] = {}
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith("^SAMPLE"):
                if current:
                    rows.append(current)
                current = {"gsm": line.split("=", 1)[1].strip()}
            elif line.startswith("!Sample_title"):
                current["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1"):
                value = line.split("=", 1)[1].strip()
                if ":" in value:
                    key, item = value.split(":", 1)
                    current[key.strip().lower()] = item.strip()
            elif line.startswith("!Sample_relation") and "SRA:" in line:
                current["sra"] = line.rsplit("/", 1)[-1].strip()
    if current:
        rows.append(current)
    return pd.DataFrame(rows)


def gse178491_eligible(soft: pd.DataFrame, ena: pd.DataFrame) -> pd.DataFrame:
    merged = ena.merge(soft, left_on="sample_alias", right_on="gsm", how="left", suffixes=("", "_soft"))
    disease = merged["disease"].fillna("").str.strip()
    stage = merged["disease stage"].fillna("").str.strip().str.lower()
    prep = merged["cdna prep"].fillna("").str.strip().str.lower()
    keep = (
        disease.isin(["Kawasaki Disease", "Febrile control"])
        & stage.eq("acute")
        & prep.eq("ribosomal/globin depletion")
        & merged["run_accession"].notna()
    )
    out = merged.loc[keep].copy()
    out["group"] = np.where(out["disease"].eq("Kawasaki Disease"), "KD", "febrile_control")
    out["exclusion_reason"] = ""
    return out


def sample_gse178491(eligible: pd.DataFrame, seed: int = 42, n: int = 15) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    picked = []
    for group in ("KD", "febrile_control"):
        runs = sorted(eligible.loc[eligible["group"].eq(group), "run_accession"].astype(str).tolist())
        order = list(runs)
        rng.shuffle(order)
        chosen = set(order[:n])
        block = eligible.loc[eligible["run_accession"].isin(chosen)].copy()
        block["sampled"] = True
        block["sample_order"] = block["run_accession"].map({run: i for i, run in enumerate(order[:n])})
        picked.append(block)
    return pd.concat(picked, ignore_index=True)


def library_gate_srp594059(study_title: str, study_description: str) -> tuple[bool, str]:
    text = f"{study_title} {study_description}".lower()
    tokens = ("immunoglobulin", "igh", "bcr", "cdr3", "receptor repertoire")
    hit = [token for token in tokens if token in text]
    if "cdr3" in text and ("immunoglobulin" in text or "igh" in text or "bcr" in text):
        return True, "live study record identifies immunoglobulin CDR3 repertoire: " + ",".join(hit)
    return False, "live study record does not identify BCR or immunoglobulin CDR3 sequencing"
