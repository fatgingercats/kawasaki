from __future__ import annotations

import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

from src.common.stats import benjamini_hochberg
from src.m2_spatiotemporal_panel.idwr_parse import PREFECTURES

AGE_GROUPS = ["0歳", "1歳", "2歳", "3歳", "4歳", "5-9歳"]
YEARS = [2019, 2020, 2021, 2022, 2023, 2024]


def canonical_prefecture_map() -> dict[int, str]:
    return {index + 1: name for index, name in enumerate(PREFECTURES)}


def relative_change(new: float, old: float) -> float | None:
    if old is None or new is None or pd.isna(old) or pd.isna(new) or float(old) == 0:
        return None
    return (float(new) - float(old)) / float(old)


def annual_pathogen_sums(panel: pd.DataFrame, years: list[int] | None = None) -> pd.DataFrame:
    years = years or YEARS
    frame = panel.loc[panel["prefecture"].ne("総数") & panel["year"].isin(years)].copy()
    frame["reports_filled"] = frame["reports"].fillna(0.0)
    grouped = (
        frame.groupby(["prefecture", "year", "disease"], as_index=False)
        .agg(
            reports_sum=("reports_filled", "sum"),
            n_weeks=("week", "nunique"),
            n_dash_or_missing=("reports", lambda s: int(s.isna().sum())),
        )
    )
    grouped["reports_weekly_mean"] = grouped["reports_sum"] / grouped["n_weeks"]
    return grouped


def build_prefecture_year_panel(kd: pd.DataFrame, pathogen_annual: pd.DataFrame) -> pd.DataFrame:
    code_to_name = canonical_prefecture_map()
    kd_frame = kd.copy()
    kd_frame["prefecture_code"] = kd_frame["prefecture_code"].astype(int)
    kd_frame["year"] = kd_frame["year"].astype(int)
    kd_frame["prefecture_canonical"] = kd_frame["prefecture_code"].map(code_to_name)
    if kd_frame["prefecture_canonical"].isna().any():
        missing = sorted(kd_frame.loc[kd_frame["prefecture_canonical"].isna(), "prefecture_code"].unique())
        raise ValueError(f"unmapped prefecture codes: {missing}")
    wide = pathogen_annual.pivot_table(
        index=["prefecture", "year"],
        columns="disease",
        values="reports_sum",
        aggfunc="sum",
    ).reset_index()
    wide["year"] = wide["year"].astype(int)
    merged = kd_frame.merge(
        wide,
        left_on=["prefecture_canonical", "year"],
        right_on=["prefecture", "year"],
        how="left",
        suffixes=("_kd", "_idwr"),
    )
    return merged


def fit_twfe(panel: pd.DataFrame, disease: str, outcome: str) -> dict:
    cols = ["prefecture_code", "year", outcome, disease]
    frame = panel.loc[:, cols].dropna().copy()
    if frame.empty or frame[disease].nunique() < 2 or frame["year"].nunique() < 2:
        return {
            "status": "unidentifiable",
            "n_obs": int(len(frame)),
            "beta_per_1000": None,
            "se": None,
            "pval": None,
            "reason": "insufficient within-panel variation or missing exposure years",
        }
    frame["exposure_per_1000"] = frame[disease] / 1000.0
    model = smf.ols(f"{outcome} ~ exposure_per_1000 + C(prefecture_code) + C(year)", data=frame).fit(
        cov_type="cluster",
        cov_kwds={"groups": frame["prefecture_code"]},
    )
    return {
        "status": "estimated",
        "n_obs": int(model.nobs),
        "beta_per_1000": float(model.params["exposure_per_1000"]),
        "se": float(model.bse["exposure_per_1000"]),
        "pval": float(model.pvalues["exposure_per_1000"]),
        "reason": "",
    }


def prefecture_relative_changes(panel: pd.DataFrame, value_col: str, kind: str) -> pd.Series:
    wide = panel.pivot_table(index="prefecture_code", columns="year", values=value_col, aggfunc="first")
    changes = {}
    for code, row in wide.iterrows():
        if kind == "drop":
            changes[code] = relative_change(row.get(2020), row.get(2019))
        elif kind == "rebound":
            base = row.get(2022)
            later = None
            if pd.notna(row.get(2023)) and pd.notna(row.get(2024)):
                later = (float(row.get(2023)) + float(row.get(2024))) / 2.0
            changes[code] = relative_change(later, base)
        elif kind == "rebound_vs_2019":
            later = None
            if pd.notna(row.get(2023)) and pd.notna(row.get(2024)):
                later = (float(row.get(2023)) + float(row.get(2024))) / 2.0
            changes[code] = relative_change(later, row.get(2019))
        else:
            raise ValueError(kind)
    return pd.Series(changes, name=value_col)


def spearman_pair(left: pd.Series, right: pd.Series) -> dict:
    joined = pd.concat([left, right], axis=1, keys=["left", "right"]).dropna()
    if len(joined) < 5 or joined["left"].nunique() < 2 or joined["right"].nunique() < 2:
        return {"n": int(len(joined)), "rho": None, "pval": None, "status": "unidentifiable"}
    rho, pval = stats.spearmanr(joined["left"], joined["right"])
    return {"n": int(len(joined)), "rho": float(rho), "pval": float(pval), "status": "estimated"}


def age_rebound_ratios(age: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for age_group in AGE_GROUPS:
        sub = age.loc[age["age_group"] == age_group]
        values = {int(row.year): float(row.incidence_total) for row in sub.itertuples()}
        if not all(year in values for year in (2021, 2022, 2023, 2024)):
            rows.append(
                {
                    "age_group": age_group,
                    "baseline_mean_2021_2022": None,
                    "later_mean_2023_2024": None,
                    "rebound_ratio": None,
                    "status": "unidentifiable",
                    "evidence_label": "[U]",
                }
            )
            continue
        baseline = (values[2021] + values[2022]) / 2.0
        later = (values[2023] + values[2024]) / 2.0
        rows.append(
            {
                "age_group": age_group,
                "incidence_2021": values[2021],
                "incidence_2022": values[2022],
                "incidence_2023": values[2023],
                "incidence_2024": values[2024],
                "baseline_mean_2021_2022": baseline,
                "later_mean_2023_2024": later,
                "rebound_ratio": later / baseline if baseline else None,
                "status": "estimated",
                "evidence_label": "[O]",
            }
        )
    return pd.DataFrame(rows)


def apply_fdr(rows: list[dict], p_key: str = "pval", q_key: str = "fdr_q") -> list[dict]:
    indexed = [i for i, row in enumerate(rows) if row.get(p_key) is not None]
    qvals = benjamini_hochberg([rows[i][p_key] for i in indexed])
    for row in rows:
        row[q_key] = None
        row["fdr_significant"] = False
    for i, q in zip(indexed, qvals):
        rows[i][q_key] = q
        rows[i]["fdr_significant"] = bool(q < 0.05)
    return rows
