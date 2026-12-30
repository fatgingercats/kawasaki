from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist

from src.common.stats import benjamini_hochberg
from src.m3_omics_forensics.metadata_audit import parse_sample_label


def pathway_score(expr: pd.DataFrame, genes: list[str], min_genes: int = 5) -> dict[str, float]:
    present = [gene for gene in genes if gene in expr.index]
    if len(present) < min_genes:
        return {sample: float("nan") for sample in expr.columns}
    block = expr.loc[present].astype(float)
    centered = block.sub(block.mean(axis=1), axis=0)
    scale = block.std(axis=1, ddof=0).replace(0, np.nan)
    z = centered.div(scale, axis=0)
    means = z.mean(axis=0, skipna=True)
    return {sample: float(means[sample]) if pd.notna(means[sample]) else float("nan") for sample in expr.columns}


def choose_subtypes(score_matrix: pd.DataFrame) -> dict:
    clean = score_matrix.dropna()
    if clean.shape[0] < 8 or clean.shape[1] < 2:
        return {"status": "unidentifiable", "k": None, "silhouette": None, "labels": {}}
    values = clean.to_numpy(dtype=float)
    best = {"k": None, "silhouette": -1.0, "labels": None}
    for k in (2, 3, 4):
        if clean.shape[0] <= k:
            continue
        clusters = fcluster(linkage(values, method="ward"), t=k, criterion="maxclust")
        if len(set(clusters)) < 2:
            continue
        sil = _silhouette(values, clusters)
        if sil > best["silhouette"]:
            best = {"k": k, "silhouette": sil, "labels": clusters}
    if best["labels"] is None:
        return {"status": "unidentifiable", "k": None, "silhouette": None, "labels": {}}
    return {
        "status": "estimated",
        "k": int(best["k"]),
        "silhouette": float(best["silhouette"]),
        "labels": {sample: int(label) for sample, label in zip(clean.index, best["labels"])},
    }


def _silhouette(values: np.ndarray, labels: np.ndarray) -> float:
    if len(set(labels)) < 2:
        return -1.0
    distances = pdist(values)
    # compact silhouette using condensed distances
    n = len(values)
    index = {}
    cursor = 0
    for i in range(n - 1):
        for j in range(i + 1, n):
            index[(i, j)] = distances[cursor]
            cursor += 1

    def dist(i: int, j: int) -> float:
        if i == j:
            return 0.0
        a, b = (i, j) if i < j else (j, i)
        return float(index[(a, b)])

    scores = []
    for i in range(n):
        same = [j for j in range(n) if labels[j] == labels[i] and j != i]
        if not same:
            continue
        a = float(np.mean([dist(i, j) for j in same]))
        b = None
        for lab in set(labels):
            if lab == labels[i]:
                continue
            other = [j for j in range(n) if labels[j] == lab]
            mean_other = float(np.mean([dist(i, j) for j in other]))
            b = mean_other if b is None else min(b, mean_other)
        if b is None:
            continue
        scores.append((b - a) / max(a, b) if max(a, b) else 0.0)
    return float(np.mean(scores)) if scores else -1.0


def mannwhitney_contrast(scores: pd.Series, labels: pd.Series, left: str, right: str) -> dict:
    a = scores.loc[labels == left].dropna()
    b = scores.loc[labels == right].dropna()
    if len(a) < 3 or len(b) < 3:
        return {
            "n_left": int(len(a)),
            "n_right": int(len(b)),
            "median_left": float(a.median()) if len(a) else None,
            "median_right": float(b.median()) if len(b) else None,
            "statistic": None,
            "pval": None,
            "status": "unidentifiable",
        }
    stat = stats.mannwhitneyu(a, b, alternative="two-sided")
    return {
        "n_left": int(len(a)),
        "n_right": int(len(b)),
        "median_left": float(a.median()),
        "median_right": float(b.median()),
        "statistic": float(stat.statistic),
        "pval": float(stat.pvalue),
        "status": "estimated",
    }


def fdr_within(rows: list[dict]) -> list[dict]:
    indexed = [i for i, row in enumerate(rows) if row.get("pval") is not None]
    qvals = benjamini_hochberg([rows[i]["pval"] for i in indexed])
    for row in rows:
        row["fdr_q"] = None
        row["fdr_significant"] = False
    for i, q in zip(indexed, qvals):
        rows[i]["fdr_q"] = q
        rows[i]["fdr_significant"] = bool(q < 0.05)
    return rows


__all__ = [
    "pathway_score",
    "choose_subtypes",
    "mannwhitney_contrast",
    "fdr_within",
    "parse_sample_label",
]
