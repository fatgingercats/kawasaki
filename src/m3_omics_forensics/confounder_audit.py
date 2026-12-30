from __future__ import annotations

import csv
import gzip
import re

import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

from src.common.stats import benjamini_hochberg
from src.m3_omics_forensics.scores import mannwhitney_contrast

AXES = [
    "ifn_type_i",
    "ifn_type_ii",
    "ifn_type_iii",
    "rig_mda5",
    "cgas_sting",
    "fcg_receptor",
    "complement",
    "il1",
    "neutrophil",
    "endothelial_calcium",
]
ESTIMABLE_AXES = [axis for axis in AXES if axis != "ifn_type_iii"]
CONTRASTS = [
    ("KD", "MIS-C", "KD_vs_MIS-C"),
    ("KD", "viral", "KD_vs_viral"),
    ("KD", "bacterial", "KD_vs_bacterial"),
]
AUDIT_COHORTS = ["GSE255555", "GSE73461", "GSE68004", "GSE167028"]


def age_adjusted_contrast(frame: pd.DataFrame, left: str, right: str) -> dict:
    sub = frame.loc[frame["group"].isin([left, right]), ["score", "group", "age_months"]].dropna()
    n_left = int((sub["group"] == left).sum())
    n_right = int((sub["group"] == right).sum())
    if n_left < 3 or n_right < 3 or sub["age_months"].nunique() < 2:
        return {
            "n_left": n_left,
            "n_right": n_right,
            "beta_group": None,
            "se": None,
            "pval": None,
            "status": "unidentifiable",
        }
    sub = sub.assign(is_left=(sub["group"] == left).astype(int))
    fit = smf.ols("score ~ is_left + age_months", data=sub).fit()
    return {
        "n_left": n_left,
        "n_right": n_right,
        "beta_group": float(fit.params["is_left"]),
        "se": float(fit.bse["is_left"]),
        "pval": float(fit.pvalues["is_left"]),
        "status": "estimated",
    }


def paired_axis_change(frame: pd.DataFrame, pre: str, post: str) -> dict:
    wide = frame.pivot_table(index="pair_id", columns="phase", values="score", aggfunc="first")
    if pre not in wide.columns or post not in wide.columns:
        return {"n_pairs": 0, "median_post_minus_pre": None, "direction": None, "statistic": None, "pval": None, "status": "unidentifiable"}
    paired = wide[[pre, post]].dropna()
    n_pairs = int(len(paired))
    if n_pairs < 5:
        return {
            "n_pairs": n_pairs,
            "median_post_minus_pre": float((paired[post] - paired[pre]).median()) if n_pairs else None,
            "direction": None,
            "statistic": None,
            "pval": None,
            "status": "unidentifiable",
        }
    delta = paired[post] - paired[pre]
    median = float(delta.median())
    if (delta == 0).all():
        return {
            "n_pairs": n_pairs,
            "median_post_minus_pre": median,
            "direction": "zero",
            "statistic": 0.0,
            "pval": 1.0,
            "status": "estimated",
        }
    result = stats.wilcoxon(delta, alternative="two-sided", zero_method="wilcox")
    direction = "increase" if median > 0 else "decrease" if median < 0 else "zero"
    return {
        "n_pairs": n_pairs,
        "median_post_minus_pre": median,
        "direction": direction,
        "statistic": float(result.statistic),
        "pval": float(result.pvalue),
        "status": "estimated",
    }


def _open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def parse_matrix_fields(path) -> pd.DataFrame:
    titles = []
    accessions = []
    characteristics = []
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("!Sample_title"):
                titles = [item.strip('"') for item in next(csv.reader([line], delimiter="\t"))[1:]]
            elif line.startswith("!Sample_geo_accession"):
                accessions = [item.strip('"') for item in next(csv.reader([line], delimiter="\t"))[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                characteristics.append([item.strip('"') for item in next(csv.reader([line], delimiter="\t"))[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    rows = []
    for index, accession in enumerate(accessions):
        row = {
            "sample_id": accession,
            "title": titles[index] if index < len(titles) else "",
        }
        for values in characteristics:
            if index >= len(values):
                continue
            raw = values[index]
            if ":" in raw:
                key, value = raw.split(":", 1)
                row[key.strip().lower()] = value.strip()
            else:
                row[f"characteristic_{len(row)}"] = raw
        rows.append(row)
    return pd.DataFrame(rows)


def _field_present(series: pd.Series) -> pd.Series:
    text = series.fillna("").astype(str).str.strip()
    return text.ne("") & ~text.str.upper().isin(["NA", "N/A", "NULL", "NONE"])


def _canonical_fields(frame: pd.DataFrame) -> dict[str, str | None]:
    columns = {column.lower(): column for column in frame.columns}
    age = next((columns[key] for key in columns if key == "age" or key.startswith("age")), None)
    sex = next((columns[key] for key in columns if key in {"sex", "gender"}), None)
    ivig = next((columns[key] for key in columns if "ivig" in key or key in {"treatment", "pre_vs_post_ivig"}), None)
    day = next((columns[key] for key in columns if "day" in key or "illness" in key), None)
    return {"age": age, "sex": sex, "ivig_status": ivig, "day_of_illness": day}


def completeness_rows(accession: str, frame: pd.DataFrame) -> list[dict]:
    mapping = _canonical_fields(frame)
    rows = []
    n = int(len(frame))
    for field, column in mapping.items():
        present = int(_field_present(frame[column]).sum()) if column else 0
        rows.append(
            {
                "record_type": "field_completeness",
                "accession": accession,
                "field": field,
                "observed_field": column or "",
                "n_samples": n,
                "n_present": present,
                "completeness": present / n if n else 0.0,
                "status": "complete" if n and present == n else "partial" if present else "absent",
                "evidence_label": "[O]",
                "notes": "Completeness is counted from local GEO series-matrix characteristics only.",
            }
        )
    return rows


def _score_wide(scores: pd.DataFrame, accession: str) -> pd.DataFrame:
    sub = scores.loc[scores["accession"] == accession, ["sample", "label", "axis", "score"]].copy()
    wide = sub.pivot_table(index=["sample", "label"], columns="axis", values="score", aggfunc="first").reset_index()
    return wide


def _apply_fdr(rows: list[dict], family_keys: list[str]) -> list[dict]:
    groups: dict[tuple, list[int]] = {}
    for index, row in enumerate(rows):
        if row.get("pval") is None or row.get("status") != "estimated":
            row["fdr_q"] = None
            row["fdr_significant"] = False
            continue
        key = tuple(row.get(name) for name in family_keys)
        groups.setdefault(key, []).append(index)
    for indices in groups.values():
        qvals = benjamini_hochberg([rows[index]["pval"] for index in indices])
        for index, qval in zip(indices, qvals):
            rows[index]["fdr_q"] = qval
            rows[index]["fdr_significant"] = bool(qval < 0.05)
    return rows


def unadjusted_ols(frame: pd.DataFrame, left: str, right: str) -> dict:
    sub = frame.loc[frame["group"].isin([left, right]), ["score", "group"]].dropna()
    n_left = int((sub["group"] == left).sum())
    n_right = int((sub["group"] == right).sum())
    if n_left < 3 or n_right < 3:
        return {"beta_group": None, "pval": None, "status": "unidentifiable"}
    sub = sub.assign(is_left=(sub["group"] == left).astype(int))
    fit = smf.ols("score ~ is_left", data=sub).fit()
    return {"beta_group": float(fit.params["is_left"]), "pval": float(fit.pvalues["is_left"]), "status": "estimated"}


def contrast_rows(scores: pd.DataFrame, metadata: dict[str, pd.DataFrame]) -> list[dict]:
    rows = []
    for accession in AUDIT_COHORTS:
        wide = _score_wide(scores, accession)
        meta = metadata[accession]
        sample_key = "sample_id" if accession != "GSE255555" and accession != "GSE167028" and accession != "GSE345987" else "title"
        if accession in {"GSE255555", "GSE167028", "GSE345987"}:
            sample_key = "title" if accession != "GSE255555" else "description_or_title"
        merged = wide.copy()
        age_column = None
        if accession == "GSE68004":
            meta = meta.copy()
            meta["age_months"] = pd.to_numeric(meta.get("age (mos.)"), errors="coerce")
            merged = wide.merge(meta[["sample_id", "age_months", "final condition"]], left_on="sample", right_on="sample_id", how="left")
            age_column = "age_months"
        elif accession == "GSE167028":
            merged = wide.merge(meta[["title", "age group"]], left_on="sample", right_on="title", how="left")
        for left, right, contrast in CONTRASTS:
            for axis in AXES:
                base = {
                    "record_type": "contrast",
                    "accession": accession,
                    "contrast": contrast,
                    "axis": axis,
                    "restriction": "unadjusted",
                    "evidence_label": "[O]",
                }
                if axis == "ifn_type_iii" or axis not in wide.columns:
                    rows.append({**base, "status": "unidentifiable", "evidence_label": "[U]", "notes": "Type III interferon axis was unidentifiable in the locked scoring run."})
                    continue
                labels = wide["label"]
                result = mannwhitney_contrast(wide[axis], labels, left, right)
                median_diff = None
                if result["median_left"] is not None and result["median_right"] is not None:
                    median_diff = result["median_left"] - result["median_right"]
                rows.append(
                    {
                        **base,
                        **result,
                        "median_diff": median_diff,
                        "notes": "Unadjusted within-cohort Mann-Whitney on locked label-blind pathway scores.",
                    }
                )
                age_row = {
                    "record_type": "contrast",
                    "accession": accession,
                    "contrast": contrast,
                    "axis": axis,
                    "restriction": "age_adjusted",
                }
                if age_column is None or result["status"] != "estimated":
                    rows.append(
                        {
                            **age_row,
                            "n_left": result["n_left"],
                            "n_right": result["n_right"],
                            "status": "unidentifiable",
                            "evidence_label": "[U]",
                            "notes": "Numeric sample age is absent, or the locked-label contrast is unidentifiable.",
                        }
                    )
                else:
                    model_frame = merged.rename(columns={axis: "score", "label": "group"})
                    adjusted = age_adjusted_contrast(model_frame, left, right)
                    unadjusted = unadjusted_ols(model_frame, left, right)
                    beta_change = None
                    if adjusted["beta_group"] is not None and unadjusted["beta_group"] is not None:
                        beta_change = adjusted["beta_group"] - unadjusted["beta_group"]
                    rows.append(
                        {
                            **age_row,
                            **adjusted,
                            "beta_unadjusted": unadjusted["beta_group"],
                            "beta_adjusted": adjusted["beta_group"],
                            "beta_change": beta_change,
                            "evidence_label": "[O]" if adjusted["status"] == "estimated" else "[U]",
                            "notes": "OLS score ~ group + age in months. beta_change is adjusted minus unadjusted group coefficient.",
                        }
                    )
                rows.append(
                    {
                        "record_type": "contrast",
                        "accession": accession,
                        "contrast": contrast,
                        "axis": axis,
                        "restriction": "pre_ivig",
                        "status": "unidentifiable",
                        "evidence_label": "[U]",
                        "notes": "Sample-level pre-IVIG status is absent from the local GEO characteristics of this cohort.",
                    }
                )
        if accession == "GSE167028":
            pediatric = merged.loc[merged.get("age group", pd.Series(dtype=str)).astype(str).str.lower().eq("pediatric")]
            for axis in ESTIMABLE_AXES:
                result = mannwhitney_contrast(pediatric[axis], pediatric["label"], "KD", "MIS-C")
                rows.append(
                    {
                        "record_type": "contrast",
                        "accession": accession,
                        "contrast": "KD_vs_MIS-C",
                        "axis": axis,
                        "restriction": "pediatric_only",
                        **result,
                        "median_diff": None
                        if result["median_left"] is None or result["median_right"] is None
                        else result["median_left"] - result["median_right"],
                        "evidence_label": "[O]" if result["status"] == "estimated" else "[U]",
                        "notes": "Age is available only as pediatric versus adult. KD and MIS-C samples in this series are all pediatric.",
                    }
                )
        if accession == "GSE68004":
            sensitivity = merged.copy()
            condition = sensitivity["final condition"].astype(str)
            sensitivity["group"] = "unlabeled"
            sensitivity.loc[condition.isin(["cKD", "inKD"]), "group"] = "KD"
            sensitivity.loc[condition.eq("HAdV"), "group"] = "viral"
            sensitivity.loc[condition.eq("GAS"), "group"] = "bacterial"
            sensitivity.loc[condition.eq("healthy"), "group"] = "healthy"
            for left, right, contrast in (("KD", "viral", "KD_vs_viral"), ("KD", "bacterial", "KD_vs_bacterial"), ("KD", "healthy", "KD_vs_healthy")):
                for axis in ESTIMABLE_AXES:
                    result = mannwhitney_contrast(sensitivity[axis], sensitivity["group"], left, right)
                    rows.append(
                        {
                            "record_type": "contrast",
                            "accession": accession,
                            "contrast": contrast,
                            "axis": axis,
                            "restriction": "sensitivity_token_map",
                            **result,
                            "median_diff": None
                            if result["median_left"] is None or result["median_right"] is None
                            else result["median_left"] - result["median_right"],
                            "evidence_label": "[O]" if result["status"] == "estimated" else "[U]",
                            "notes": "Post-hoc sensitivity only: HAdV mapped to viral and GAS mapped to bacterial. GAS/SF remains unlabeled. This does not replace the locked label rule.",
                        }
                    )
                    model_frame = sensitivity.rename(columns={axis: "score"})
                    adjusted = age_adjusted_contrast(model_frame, left, right)
                    unadjusted = unadjusted_ols(model_frame, left, right)
                    beta_change = None
                    if adjusted.get("beta_group") is not None and unadjusted.get("beta_group") is not None:
                        beta_change = adjusted["beta_group"] - unadjusted["beta_group"]
                    rows.append(
                        {
                            "record_type": "contrast",
                            "accession": accession,
                            "contrast": contrast,
                            "axis": axis,
                            "restriction": "sensitivity_token_map_age_adjusted",
                            **adjusted,
                            "beta_unadjusted": unadjusted.get("beta_group"),
                            "beta_adjusted": adjusted.get("beta_group"),
                            "beta_change": beta_change,
                            "evidence_label": "[O]" if adjusted["status"] == "estimated" else "[U]",
                            "notes": "Age-adjusted sensitivity contrast after the explicit HAdV/GAS token map.",
                        }
                    )
    return _apply_fdr(rows, ["accession", "restriction"])


def paired_rows(scores: pd.DataFrame, metadata: dict[str, pd.DataFrame]) -> list[dict]:
    rows = []
    ivig_meta = metadata["GSE345987"]
    ivig_scores = _score_wide(scores, "GSE345987")
    paired = ivig_scores.merge(ivig_meta[["title", "treatment"]], left_on="sample", right_on="title", how="left")
    paired["pair_id"] = paired["title"].str.extract(r"(\d+)$", expand=False)
    paired["phase"] = paired["treatment"].map({"before treatment": "pre", "after treatment": "post"})
    for axis in AXES:
        base = {
            "record_type": "paired",
            "accession": "GSE345987",
            "contrast": "post_ivig_vs_pre_ivig",
            "axis": axis,
            "restriction": "paired_ivig",
        }
        if axis == "ifn_type_iii":
            rows.append({**base, "status": "unidentifiable", "evidence_label": "[U]", "notes": "Type III interferon axis was unidentifiable in the locked scoring run."})
            continue
        result = paired_axis_change(paired[["pair_id", "phase", axis]].rename(columns={axis: "score"}), pre="pre", post="post")
        rows.append(
            {
                **base,
                **result,
                "evidence_label": "[O]" if result["status"] == "estimated" else "[U]",
                "notes": "Five paired neutrophil samples from acute KD patients with coronary artery aneurysms. Titles pair pre-IVIG i with post-IVIG i. Age, sex, and day of illness are absent.",
            }
        )

    conv_meta = metadata["GSE73463"]
    conv_scores = _score_wide(scores, "GSE73463")
    paired = conv_scores.merge(conv_meta[["sample_id", "title", "dataset"]], left_on="sample", right_on="sample_id", how="left")
    paired["pair_id"] = paired["title"].str.replace(r"[AC]$", "", regex=True)
    paired["phase"] = paired["dataset"].map({"validation - acute": "acute", "validation - conv": "conv"})
    for axis in AXES:
        base = {
            "record_type": "paired",
            "accession": "GSE73463",
            "contrast": "convalescent_vs_acute",
            "axis": axis,
            "restriction": "paired_acute_convalescent",
        }
        if axis == "ifn_type_iii":
            rows.append({**base, "status": "unidentifiable", "evidence_label": "[U]", "notes": "Type III interferon axis was unidentifiable in the locked scoring run."})
            continue
        result = paired_axis_change(paired[["pair_id", "phase", axis]].rename(columns={axis: "score"}), pre="acute", post="conv")
        rows.append(
            {
                **base,
                **result,
                "evidence_label": "[O]" if result["status"] == "estimated" else "[U]",
                "notes": "Paired by title stem. Phase is acute versus convalescent. GEO characteristics do not label IVIG timing, so this contrast is not rewritten as post-IVIG versus pre-IVIG.",
            }
        )
    return _apply_fdr(rows, ["accession", "restriction"])
