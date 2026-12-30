from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm

from src.m3_omics_forensics.fcgr_gene_decomp import to_log2_scale

ACTIVATING = ["FCGR1A", "FCGR2A", "FCGR3A", "FCGR3B"]
PANEL_GENES = ACTIVATING + ["FCGR2B", "SYK", "PLCG2", "ITPKC", "NFATC1", "NFATC2"]
NEUTROPHIL_MARKERS = ["CSF3R", "CXCR2", "S100A8", "S100A9"]
MONOCYTE_MARKERS = ["CD14", "VCAN", "CSF1R"]
SCORE_FEATURES = ["activating_fcgr_score", "FCGR2B", "activating_minus_inhibitory_fcgr"]


def deposited_scale(frame: pd.DataFrame) -> str:
    values = frame.to_numpy(dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return "unknown"
    # A few negative probes on an otherwise linear intensity matrix do not make the matrix centered.
    if float(np.nanmax(finite)) > 50 or float(np.nanmedian(finite)) > 20:
        return "linear_or_count"
    if float(np.nanmax(finite)) <= 20 and float(np.nanmedian(finite)) >= 2:
        return "already_log2"
    if float(np.nanmin(finite)) < 0:
        return "deposited_normalized"
    if float(np.nanmax(finite)) <= 20 and float(np.nanmin(finite)) > 0:
        return "already_log2"
    return "linear_or_count"


def transform_values(values, scale: str) -> np.ndarray:
    array = np.asarray(values, dtype=float)
    if scale == "deposited_normalized" or scale == "already_log2":
        return array
    return to_log2_scale(array, "linear_or_count")


def activating_fcgr_score(frame: pd.DataFrame, scale: str = "linear_or_count") -> tuple[pd.Series, list[str]]:
    present = [gene for gene in ACTIVATING if gene in frame.columns]
    if not present:
        return pd.Series(np.nan, index=frame.index), []
    stacked = np.column_stack([transform_values(frame[gene], scale) for gene in present])
    finite = np.isfinite(stacked)
    counts = finite.sum(axis=1)
    values = np.full(stacked.shape[0], np.nan)
    usable = counts > 0
    if usable.any():
        values[usable] = np.nansum(np.where(finite, stacked, 0.0), axis=1)[usable] / counts[usable]
    score = pd.Series(values, index=frame.index, name="activating_fcgr_score")
    return score, present


def add_fcgr_scores(table: pd.DataFrame, scale: str) -> pd.DataFrame:
    out = table.copy()
    score, _present = activating_fcgr_score(out, scale=scale)
    out["activating_fcgr_score"] = score
    if "FCGR2B" in out.columns:
        inhib = transform_values(out["FCGR2B"], scale)
        out["FCGR2B_transformed"] = inhib
        out["activating_minus_inhibitory_fcgr"] = out["activating_fcgr_score"] - inhib
    else:
        out["FCGR2B_transformed"] = np.nan
        out["activating_minus_inhibitory_fcgr"] = np.nan
    for gene in PANEL_GENES:
        if gene in out.columns:
            out[f"{gene}_transformed"] = transform_values(out[gene], scale)
    return out


def marker_mean(expr: pd.DataFrame, genes: list[str], scale: str) -> pd.Series:
    present = [gene for gene in genes if gene in expr.index]
    if len(present) < 2:
        return pd.Series(np.nan, index=expr.columns)
    block = pd.DataFrame(
        {gene: transform_values(expr.loc[gene], scale) for gene in present},
        index=expr.columns,
    )
    z = (block - block.mean(axis=0)) / block.std(axis=0, ddof=0).replace(0, np.nan)
    return z.mean(axis=1)


def coefficient_attenuation(beta_unadjusted, beta_adjusted):
    if beta_unadjusted is None or beta_adjusted is None:
        return None
    if not np.isfinite(beta_unadjusted) or not np.isfinite(beta_adjusted) or beta_unadjusted == 0:
        return None
    return float(1.0 - (beta_adjusted / beta_unadjusted))


def decode_gse63881_phenotype(phenotype, ofi_meaning=None) -> str:
    text = str(phenotype or "")
    if text in {"Mild", "Moderate", "Severe"}:
        return "KD"
    if text == "OFI":
        if ofi_meaning == "other_febrile_illness":
            return "febrile_control"
        if ofi_meaning == "kawasaki":
            return "KD"
        return "unlabeled"
    return "unlabeled"


def ols_group_coefficient(values: pd.Series, group: pd.Series, left: str, covariates: pd.DataFrame | None = None) -> dict:
    frame = pd.DataFrame({"y": values, "group": group})
    if covariates is not None:
        frame = pd.concat([frame, covariates], axis=1)
    labels = [label for label in frame["group"].dropna().unique()]
    right_labels = [label for label in labels if label != left]
    if len(right_labels) != 1:
        return {"n": int(frame["y"].notna().sum()), "beta": None, "pval": None, "status": "unidentifiable"}
    right = right_labels[0]
    sub = frame.loc[frame["group"].isin([left, right])].dropna()
    n_left = int((sub["group"] == left).sum())
    n_right = int((sub["group"] == right).sum())
    if n_left < 3 or n_right < 3:
        return {
            "n_left": n_left,
            "n_right": n_right,
            "beta": None,
            "se": None,
            "pval": None,
            "status": "unidentifiable",
        }
    design = pd.DataFrame({"is_left": (sub["group"] == left).astype(float)}, index=sub.index)
    if covariates is not None:
        design = pd.concat([design, sub[covariates.columns]], axis=1)
    design = sm.add_constant(design, has_constant="add")
    fit = sm.OLS(sub["y"], design).fit()
    return {
        "n_left": n_left,
        "n_right": n_right,
        "beta": float(fit.params["is_left"]),
        "se": float(fit.bse["is_left"]),
        "pval": float(fit.pvalues["is_left"]),
        "status": "estimated",
    }
