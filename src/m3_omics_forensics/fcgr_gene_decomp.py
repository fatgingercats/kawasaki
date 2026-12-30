from __future__ import annotations

import gzip
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from src.common.stats import benjamini_hochberg
from src.m3_omics_forensics.matrix_io import collapse_to_symbols, load_gpl_symbol_map, parse_series_matrix
from src.m3_omics_forensics.scores import mannwhitney_contrast

ACTIVATING = ["FCGR1A", "FCGR2A", "FCGR3A", "FCGR3B"]
INHIBITORY = ["FCGR2B"]
DOWNSTREAM = ["SYK", "PLCG2"]
CALCIUM = ["ITPKC", "ORAI1", "STIM1"]
MARKERS = ["CSF3R", "S100A8", "S100A9", "CD14"]
TARGET_GENES = ACTIVATING + INHIBITORY + DOWNSTREAM + CALCIUM + MARKERS
RATIO_NAME = "activating_minus_FCGR2B_log2"


def log2p1(values) -> np.ndarray:
    array = np.asarray(values, dtype=float)
    # log2(x+1) is undefined for x <= -1. Those microarray intensities stay missing.
    safe = np.where(array <= -1.0, np.nan, array)
    return np.log2(safe + 1.0)


def expression_scale(frame: pd.DataFrame) -> str:
    values = frame.to_numpy(dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return "unknown"
    if float(np.nanmax(finite)) <= 20 and float(np.nanmin(finite)) > 0:
        return "already_log2"
    return "linear_or_count"


def to_log2_scale(values, scale: str) -> np.ndarray:
    array = np.asarray(values, dtype=float)
    if scale == "already_log2":
        return array
    return log2p1(array)


def activating_inhibitory_log_ratio(frame: pd.DataFrame, scale: str = "linear_or_count") -> pd.Series:
    activating = [gene for gene in ACTIVATING if gene in frame.columns]
    if not activating or "FCGR2B" not in frame.columns:
        return pd.Series(np.nan, index=frame.index)
    act = np.column_stack([to_log2_scale(frame[gene], scale) for gene in activating]).mean(axis=1)
    inhib = to_log2_scale(frame["FCGR2B"], scale)
    return pd.Series(act - inhib, index=frame.index, name=RATIO_NAME)


def prefer_symbol(ensembl_id: str, candidates: list[str], requested: set[str]) -> str:
    requested_hits = [symbol for symbol in candidates if symbol in requested]
    if len(requested_hits) == 1:
        return requested_hits[0]
    protein = [symbol for symbol in candidates if symbol and not symbol.startswith("LOC")]
    if len(protein) == 1:
        return protein[0]
    if candidates:
        return sorted(candidates)[0]
    return ensembl_id


def residualize_on_marker(gene: pd.Series, marker: pd.Series) -> pd.Series:
    aligned = pd.concat([gene.rename("gene"), marker.rename("marker")], axis=1).dropna()
    design = sm.add_constant(aligned["marker"])
    fit = sm.OLS(aligned["gene"], design).fit()
    residual = aligned["gene"] - fit.predict(design)
    return residual.reindex(gene.index)


def load_symbol_candidates(gene2ensembl: Path, gene_info: Path) -> dict[str, list[str]]:
    gene_to_symbol = {}
    with gzip.open(gene_info, "rt", errors="replace") as handle:
        header = handle.readline().lstrip("#").strip().split("\t")
        idx_id = header.index("GeneID")
        idx_symbol = header.index("Symbol")
        idx_tax = header.index("tax_id")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts[idx_tax] != "9606":
                continue
            gene_to_symbol[parts[idx_id]] = parts[idx_symbol]
    mapping: dict[str, set[str]] = defaultdict(set)
    with gzip.open(gene2ensembl, "rt", errors="replace") as handle:
        header = handle.readline().lstrip("#").strip().split("\t")
        idx_tax = header.index("tax_id")
        idx_gene = header.index("GeneID")
        idx_ens = header.index("Ensembl_gene_identifier")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts[idx_tax] != "9606":
                continue
            ensembl = parts[idx_ens]
            symbol = gene_to_symbol.get(parts[idx_gene])
            if ensembl and ensembl != "-" and symbol:
                mapping[ensembl].add(symbol)
                mapping[ensembl.split(".")[0]].add(symbol)
    return {key: sorted(values) for key, values in mapping.items()}


def map_ensembl_to_symbol(ensembl_id: str, candidates: dict[str, list[str]], requested: set[str]) -> str:
    key = str(ensembl_id)
    options = candidates.get(key) or candidates.get(key.split(".")[0]) or []
    return prefer_symbol(key, options, requested)


def load_microarray_symbols(matrix_path: Path, annot_path: Path) -> pd.DataFrame:
    parsed = parse_series_matrix(matrix_path)
    gpl = load_gpl_symbol_map(annot_path)
    symbols = collapse_to_symbols(parsed["expression"], gpl)
    symbols.columns = [str(col).strip('"') for col in symbols.columns]
    return symbols


def load_gse255555_symbols(counts_path: Path, candidates: dict[str, list[str]]) -> tuple[pd.DataFrame, list[dict]]:
    frame = pd.read_csv(counts_path)
    requested = set(TARGET_GENES)
    mapped = []
    audit = []
    for gene_id in frame["geneID"].astype(str):
        options = candidates.get(gene_id) or candidates.get(gene_id.split(".")[0]) or []
        symbol = map_ensembl_to_symbol(gene_id, candidates, requested)
        mapped.append(symbol)
        if gene_id.split(".")[0] in {"ENSG00000197943"} or (len(options) > 1 and symbol in requested):
            audit.append(
                {
                    "ensembl_id": gene_id,
                    "candidate_symbols": ";".join(options),
                    "chosen_symbol": symbol,
                    "requested_hit": symbol in requested,
                }
            )
    sample_cols = [col for col in frame.columns if col != "geneID"]
    numeric = frame[sample_cols].apply(pd.to_numeric, errors="coerce")
    numeric.index = mapped
    collapsed = numeric.groupby(level=0).mean()
    return collapsed, audit


def marker_score(expr: pd.DataFrame, scale: str = "linear_or_count") -> pd.Series:
    present = [gene for gene in MARKERS if gene in expr.index]
    if len(present) < 2:
        return pd.Series(np.nan, index=expr.columns)
    block = expr.loc[present].astype(float).T
    logged = pd.DataFrame(to_log2_scale(block, scale), index=block.index, columns=block.columns)
    z = (logged - logged.mean(axis=0)) / logged.std(axis=0, ddof=0).replace(0, np.nan)
    return z.mean(axis=1)


def gene_table(expr: pd.DataFrame, scale: str = "linear_or_count") -> pd.DataFrame:
    rows = {}
    for gene in TARGET_GENES:
        if gene in expr.index:
            rows[gene] = expr.loc[gene].astype(float)
    table = pd.DataFrame(rows)
    table[RATIO_NAME] = activating_inhibitory_log_ratio(table, scale=scale)
    return table


def _contrast_row(values: pd.Series, labels: pd.Series, left: str, right: str) -> dict:
    result = mannwhitney_contrast(values, labels, left, right)
    median_diff = None
    if result["median_left"] is not None and result["median_right"] is not None:
        median_diff = result["median_left"] - result["median_right"]
    result["median_diff"] = median_diff
    return result


def apply_fdr(rows: list[dict], keys: list[str]) -> list[dict]:
    groups: dict[tuple, list[int]] = defaultdict(list)
    for index, row in enumerate(rows):
        row["fdr_q"] = None
        row["fdr_significant"] = False
        if row.get("pval") is None or row.get("status") != "estimated":
            continue
        groups[tuple(row.get(key) for key in keys)].append(index)
    for indices in groups.values():
        qvals = benjamini_hochberg([rows[index]["pval"] for index in indices])
        for index, qval in zip(indices, qvals):
            rows[index]["fdr_q"] = qval
            rows[index]["fdr_significant"] = bool(qval < 0.05)
    return rows


def coexpression_rows(table: pd.DataFrame, labels: pd.Series, accession: str) -> list[dict]:
    partners = DOWNSTREAM + CALCIUM
    rows = []
    groups = [("all_labeled", labels.notna())]
    for label in sorted(set(labels.dropna())):
        groups.append((str(label), labels == label))
    for group_name, mask in groups:
        sub = table.loc[mask]
        for partner in partners:
            base = {
                "accession": accession,
                "group": group_name,
                "x": RATIO_NAME,
                "y": partner,
                "n": int(sub[[RATIO_NAME, partner]].dropna().shape[0]) if partner in sub.columns else 0,
            }
            if partner not in sub.columns or base["n"] < 8:
                rows.append({**base, "rho": None, "pval": None, "status": "unidentifiable", "evidence_label": "[U]"})
                continue
            pair = sub[[RATIO_NAME, partner]].dropna()
            rho, pval = stats.spearmanr(pair[RATIO_NAME], pair[partner])
            rows.append(
                {
                    **base,
                    "rho": float(rho),
                    "pval": float(pval),
                    "status": "estimated",
                    "evidence_label": "[O]",
                }
            )
    return rows
