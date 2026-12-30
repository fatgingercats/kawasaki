from __future__ import annotations

import math

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

from src.common.stats import benjamini_hochberg
from src.m5_pilot.kitome import gate_taxon


def _median(values: list[float]) -> float:
    if not values:
        return float("nan")
    return float(np.median(values))


def contrast_table(sample_taxa: pd.DataFrame, cohort: str, molecule: str, case_label: str, control_label: str) -> pd.DataFrame:
    case = sample_taxa.loc[sample_taxa["group"].eq(case_label)]
    control = sample_taxa.loc[sample_taxa["group"].eq(control_label)]
    case_ids = sorted(case["run_accession"].unique())
    control_ids = sorted(control["run_accession"].unique())
    keys = sample_taxa.loc[:, ["rank", "taxid", "name"]].drop_duplicates()
    rows = []
    for key in keys.itertuples(index=False):
        case_rpm = []
        control_rpm = []
        case_det = 0
        control_det = 0
        for run in case_ids:
            hit = case.loc[
                case["run_accession"].eq(run) & case["rank"].eq(key.rank) & case["taxid"].eq(key.taxid),
                "rpm",
            ]
            value = float(hit.iloc[0]) if len(hit) else 0.0
            case_rpm.append(value)
            case_det += int(value > 0)
        for run in control_ids:
            hit = control.loc[
                control["run_accession"].eq(run) & control["rank"].eq(key.rank) & control["taxid"].eq(key.taxid),
                "rpm",
            ]
            value = float(hit.iloc[0]) if len(hit) else 0.0
            control_rpm.append(value)
            control_det += int(value > 0)
        if case_det + control_det == 0:
            continue
        if len(set(case_rpm + control_rpm)) == 1:
            p_rpm = 1.0
        else:
            p_rpm = float(mannwhitneyu(case_rpm, control_rpm, alternative="two-sided").pvalue)
        table = [
            [case_det, len(case_ids) - case_det],
            [control_det, len(control_ids) - control_det],
        ]
        p_prev = float(fisher_exact(table, alternative="two-sided").pvalue)
        kd_prev = case_det / len(case_ids) if case_ids else float("nan")
        ctrl_prev = control_det / len(control_ids) if control_ids else float("nan")
        gate, gate_reason = gate_taxon(key.name, case_det, kd_prev, ctrl_prev, True)
        rows.append(
            {
                "cohort": cohort,
                "molecule": molecule,
                "contrast": f"{case_label}_vs_{control_label}",
                "rank": key.rank,
                "taxid": key.taxid,
                "name": key.name,
                "n_kd": len(case_ids),
                "n_control": len(control_ids),
                "kd_detected": case_det,
                "control_detected": control_det,
                "kd_prevalence": kd_prev,
                "control_prevalence": ctrl_prev,
                "kd_median_rpm": _median(case_rpm),
                "control_median_rpm": _median(control_rpm),
                "mannwhitney_p": p_rpm,
                "fisher_p": p_prev,
                "kitome_gate": gate,
                "kitome_reason": gate_reason,
            }
        )
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    for rank, idx in out.groupby("rank").groups.items():
        out.loc[idx, "mannwhitney_q"] = benjamini_hochberg(out.loc[idx, "mannwhitney_p"].tolist())
        out.loc[idx, "fisher_q"] = benjamini_hochberg(out.loc[idx, "fisher_p"].tolist())
    out["primary_fdr_hit"] = (out["mannwhitney_q"] < 0.05) | (out["fisher_q"] < 0.05)
    out["sensitivity_q_lt_0_1"] = (out["mannwhitney_q"] < 0.1) | (out["fisher_q"] < 0.1)
    out["kd_enriched"] = (out["kd_median_rpm"] > out["control_median_rpm"]) | (out["kd_prevalence"] > out["control_prevalence"])
    out["candidate_pathogen"] = (
        out["primary_fdr_hit"] & out["kd_enriched"] & out["kitome_gate"].eq("pass_kitome_gate")
    )
    out["followup_trigger"] = out["sensitivity_q_lt_0_1"] | out["candidate_pathogen"]
    out["coverage_uniformity"] = np.where(out["followup_trigger"], "pending_or_unidentifiable", "not_triggered")
    out["evidence_label"] = "[O]"
    return out.sort_values(["rank", "mannwhitney_q", "name"]).reset_index(drop=True)


def descriptive_table(sample_taxa: pd.DataFrame, cohort: str, molecule: str, group_label: str) -> pd.DataFrame:
    block = sample_taxa.loc[sample_taxa["group"].eq(group_label)]
    ids = sorted(block["run_accession"].unique())
    rows = []
    keys = block.loc[:, ["rank", "taxid", "name"]].drop_duplicates()
    for key in keys.itertuples(index=False):
        rpms = []
        detected = 0
        for run in ids:
            hit = block.loc[
                block["run_accession"].eq(run) & block["rank"].eq(key.rank) & block["taxid"].eq(key.taxid),
                "rpm",
            ]
            value = float(hit.iloc[0]) if len(hit) else 0.0
            rpms.append(value)
            detected += int(value > 0)
        prev = detected / len(ids) if ids else float("nan")
        gate, gate_reason = gate_taxon(key.name, detected if group_label == "KD" else 0, prev, None, False)
        if group_label != "KD" and gate == "pass_kitome_gate":
            gate, gate_reason = "descriptive_only", "no_kd_contrast"
        rows.append(
            {
                "cohort": cohort,
                "molecule": molecule,
                "contrast": f"{group_label}_descriptive_no_control",
                "rank": key.rank,
                "taxid": key.taxid,
                "name": key.name,
                "n_kd": len(ids) if group_label == "KD" else 0,
                "n_control": 0 if group_label == "KD" else len(ids),
                "kd_detected": detected if group_label == "KD" else math.nan,
                "control_detected": math.nan if group_label == "KD" else detected,
                "kd_prevalence": prev if group_label == "KD" else math.nan,
                "control_prevalence": math.nan if group_label == "KD" else prev,
                "kd_median_rpm": _median(rpms) if group_label == "KD" else math.nan,
                "control_median_rpm": math.nan if group_label == "KD" else _median(rpms),
                "mannwhitney_p": math.nan,
                "fisher_p": math.nan,
                "mannwhitney_q": math.nan,
                "fisher_q": math.nan,
                "kitome_gate": gate,
                "kitome_reason": gate_reason if group_label == "KD" else "no_control_contrast",
                "primary_fdr_hit": False,
                "sensitivity_q_lt_0_1": False,
                "kd_enriched": False,
                "candidate_pathogen": False,
                "followup_trigger": False,
                "coverage_uniformity": "not_triggered",
                "evidence_label": "[U]",
            }
        )
    return pd.DataFrame(rows)
