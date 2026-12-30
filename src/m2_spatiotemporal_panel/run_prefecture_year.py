from __future__ import annotations

import pandas as pd
from scipy import stats

from src.common.paths import DATA_PROCESSED, TABLES
from src.m2_spatiotemporal_panel.prefecture_year import (
    YEARS,
    age_rebound_ratios,
    annual_pathogen_sums,
    apply_fdr,
    build_prefecture_year_panel,
    fit_twfe,
    prefecture_relative_changes,
    spearman_pair,
)
from src.m2_spatiotemporal_panel.run_m2 import TRANSMISSION_CLASS


def run_prefecture_year() -> dict:
    kd = pd.read_csv(TABLES / "m4_japan_prefecture_kd_counts.csv")
    panel = pd.read_csv(DATA_PROCESSED / "m2_panel" / "idwr_teiten_panel_long.csv")
    annual = annual_pathogen_sums(panel, YEARS)
    merged = build_prefecture_year_panel(kd, annual)
    diseases = sorted(panel["disease"].dropna().unique())

    national = pd.read_csv(TABLES / "m4_japan_annual_kd_series.csv")
    discrepancy_rows = []
    for year in YEARS:
        pref_sum = int(kd.loc[kd["year"] == year, "cases_total"].sum())
        nat = int(national.loc[national["year"] == year, "cases_total"].iloc[0])
        discrepancy_rows.append({"year": year, "prefecture_sum": pref_sum, "national_cases": nat, "difference": pref_sum - nat})

    rows = []
    for disease in diseases:
        years_present = sorted(merged.loc[merged[disease].notna(), "year"].unique()) if disease in merged.columns else []
        for outcome, analysis in (
            ("incidence_0_4_per_100k", "twfe_incidence"),
            ("cases_total", "twfe_cases_sensitivity"),
        ):
            fit = fit_twfe(merged, disease, outcome) if disease in merged.columns else {
                "status": "unidentifiable",
                "n_obs": 0,
                "beta_per_1000": None,
                "se": None,
                "pval": None,
                "reason": "disease absent after prefecture-year merge",
            }
            label = "[O]" if fit["status"] == "estimated" else "[U]"
            note = (
                "prefecture and year fixed effects; cluster-robust SE by prefecture; annual association, not a weekly lag; dash reports recoded to 0"
            )
            if disease == "COVID-19":
                note += "; COVID-19 sentinel coverage begins 2023 week 19, so 2019-2022 are absent and 2023 is a partial year"
            rows.append(
                {
                    "analysis": analysis,
                    "disease": disease,
                    "transmission_class": TRANSMISSION_CLASS.get(disease, "unclassified"),
                    "outcome": outcome,
                    "years_present": ",".join(str(y) for y in years_present),
                    "n_obs": fit["n_obs"],
                    "estimate": fit["beta_per_1000"],
                    "se": fit["se"],
                    "pval": fit["pval"],
                    "status": fit["status"],
                    "evidence_label": label,
                    "notes": note if fit["status"] == "estimated" else fit["reason"],
                }
            )

    primary = [row for row in rows if row["analysis"] == "twfe_incidence"]
    apply_fdr(primary)
    sensitivity = [row for row in rows if row["analysis"] == "twfe_cases_sensitivity"]
    apply_fdr(sensitivity)

    kd_changes = {
        kind: prefecture_relative_changes(merged, "incidence_0_4_per_100k", kind)
        for kind in ("drop", "rebound", "rebound_vs_2019")
    }
    diff_rows = []
    for kind in ("drop", "rebound", "rebound_vs_2019"):
        block = []
        for disease in diseases:
            if disease not in merged.columns:
                assoc = {"n": 0, "rho": None, "pval": None, "status": "unidentifiable"}
            else:
                pathogen_change = prefecture_relative_changes(merged, disease, kind)
                assoc = spearman_pair(kd_changes[kind], pathogen_change)
            label = "[O]" if assoc["status"] == "estimated" else "[U]"
            block.append(
                {
                    "analysis": f"first_difference_{kind}",
                    "disease": disease,
                    "transmission_class": TRANSMISSION_CLASS.get(disease, "unclassified"),
                    "outcome": "incidence_0_4_per_100k",
                    "years_present": "",
                    "n_obs": assoc["n"],
                    "estimate": assoc["rho"],
                    "se": None,
                    "pval": assoc["pval"],
                    "status": assoc["status"],
                    "evidence_label": label,
                    "notes": "Spearman correlation of prefecture relative changes; ecological, not a causal lag",
                }
            )
        apply_fdr(block)
        diff_rows.extend(block)

    out = pd.DataFrame(rows + diff_rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    out.to_csv(TABLES / "m2_prefecture_year_twfe.csv", index=False)
    pd.DataFrame(discrepancy_rows).to_csv(TABLES / "m2_prefecture_national_count_check.csv", index=False)
    merged.to_csv(DATA_PROCESSED / "m2_panel" / "prefecture_year_panel.csv", index=False)

    age = pd.read_csv(TABLES / "m4_japan_age_incidence_2021_2024.csv")
    age_out = age_rebound_ratios(age)
    estimated = age_out.loc[age_out["status"] == "estimated"]
    if len(estimated) >= 5:
        order = list(range(len(estimated)))
        rho, pval = stats.spearmanr(order, estimated["rebound_ratio"])
        gradient = {
            "age_group": "gradient_spearman",
            "rebound_ratio": float(rho),
            "pval": float(pval),
            "status": "estimated",
            "evidence_label": "[O]",
            "notes": "Spearman correlation between age-group order 0,1,2,3,4,5-9 and rebound ratio; 2019 age baseline absent",
        }
    else:
        gradient = {
            "age_group": "gradient_spearman",
            "status": "unidentifiable",
            "evidence_label": "[U]",
            "notes": "fewer than 5 age groups estimated",
        }
    age_table = pd.concat([age_out, pd.DataFrame([gradient])], ignore_index=True)
    age_table.to_csv(TABLES / "m4_age_rebound_ratios.csv", index=False)

    return {
        "panel_rows": int(len(merged)),
        "twfe_rows": int(len(out)),
        "age_rows": int(len(age_table)),
        "unmatched_pathogen_rows": int(merged[diseases[0]].isna().sum()) if diseases else None,
        "discrepancies": discrepancy_rows,
    }


if __name__ == "__main__":
    print(run_prefecture_year())
