from __future__ import annotations

import re
import unicodedata

import numpy as np
import pandas as pd
from scipy import stats

from src.common.config import load_config, verify_config_lock
from src.common.paths import DATA_PROCESSED, DATA_RAW, TABLES, ensure_directories
from src.m4_secular_apc.pdf_tables import (
    monthly_kd_status,
    parse_jnskd_2023_24_annual,
    parse_jnskd_2023_24_prefecture,
    parse_wave27_prefecture,
)


def _norm(text: str) -> str:
    return unicodedata.normalize("NFKC", text).replace(",", "")


def parse_age_incidence_table6(text: str) -> pd.DataFrame:
    rows = []
    block = None
    for line in _norm(text).splitlines():
        if "表6" in line and "年齢階級" in line:
            block = "start"
            continue
        if block and line.startswith("====="):
            break
        match = re.match(
            r"^\s*(0歳|1歳|2歳|3\s*歳|4歳|5[-－]\s*9\s*歳|全体[（(]0[-－]9\s*歳[）)])\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)",
            line,
        )
        if match and block:
            age = re.sub(r"\s+", "", match.group(1))
            # first occurrence block is 2021/2022; second is 2023/2024. Detect by running count.
            rows.append(
                {
                    "age_group": age,
                    "v1": float(match.group(2)),
                    "v2": float(match.group(3)),
                    "v3": float(match.group(4)),
                    "v4": float(match.group(5)),
                    "v5": float(match.group(6)),
                    "v6": float(match.group(7)),
                    "v7": float(match.group(8)),
                }
            )
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    # table is printed twice: 2021-22 then 2023-24
    out = []
    half = len(df) // 2
    mapping = [(df.iloc[:half], 2021, 2022), (df.iloc[half:], 2023, 2024)]
    for chunk, y1, y2 in mapping:
        for row in chunk.itertuples(index=False):
            out.append({"year": y1, "age_group": row.age_group, "incidence_total": row.v1, "incidence_male": row.v2, "incidence_female": row.v3, "source_table": "JNSKD_2023-24_table6", "evidence_label": "[O]"})
            out.append({"year": y2, "age_group": row.age_group, "incidence_total": row.v4, "incidence_male": row.v5, "incidence_female": row.v6, "source_table": "JNSKD_2023-24_table6", "evidence_label": "[O]"})
    return pd.DataFrame(out)


def parse_diagnostic_capture(texts: dict[str, str]) -> pd.DataFrame:
    rows = []
    patterns = [
        ("wave26", texts.get("wave26", ""), r"2019\s*年が\s*([\d.]+)%.*?2020\s*年は\s*([\d.]+)%", [2019, 2020]),
        ("wave27", texts.get("wave27", ""), r"不全型が([\d,]+)人（([\d.]+)%）", None),
        ("2023_24", texts.get("2023_24", ""), r"不全型\s+([\d,]+)\s+\(([\d.]+)\)\s+([\d,]+)\s+\(([\d.]+)\)\s+([\d,]+)\s+\(([\d.]+)\)", None),
    ]
    wave26 = _norm(texts.get("wave26", ""))
    m = re.search(r"不全型が\s*([\d,]+)\s*人\(([\d.]+)%\)", wave26)
    if m:
        rows.append({"period": "2019-2020", "incomplete_n": int(m.group(1).replace(",", "")), "incomplete_pct": float(m.group(2)), "source": "wave26", "evidence_label": "[O]"})
    m = re.search(r"年が\s*([\d.]+)%\(([\d,]+)\s*人\)に対して\s*2020\s*年は\s*([\d.]+)%\(([\d,]+)\s*人\)", wave26)
    if m:
        rows.append({"period": "2019", "incomplete_pct": float(m.group(1)), "incomplete_n": int(m.group(2).replace(",", "")), "source": "wave26", "evidence_label": "[O]"})
        rows.append({"period": "2020", "incomplete_pct": float(m.group(3)), "incomplete_n": int(m.group(4).replace(",", "")), "source": "wave26", "evidence_label": "[O]"})
    wave27 = _norm(texts.get("wave27", ""))
    m = re.search(r"定型例が\s*([\d,]+)人\(([\d.]+)%\).*?不全型が\s*([\d,]+)人\(([\d.]+)%\)", wave27)
    if m:
        rows.append({"period": "2021-2022", "complete_n": int(m.group(1).replace(",", "")), "complete_pct": float(m.group(2)), "incomplete_n": int(m.group(3).replace(",", "")), "incomplete_pct": float(m.group(4)), "source": "wave27", "evidence_label": "[O]"})
    report = _norm(texts.get("2023_24", ""))
    m = re.search(r"不全型\s+(\d+)\s+\(([\d.]+)\)\s+(\d+)\s+\(([\d.]+)\)\s+(\d+)\s+\(([\d.]+)\)", report)
    if m:
        rows.append({"period": "2023-2024", "incomplete_n": int(m.group(1)), "incomplete_pct": float(m.group(2)), "source": "JNSKD_2023-24", "evidence_label": "[O]"})
        rows.append({"period": "2023", "incomplete_n": int(m.group(3)), "incomplete_pct": float(m.group(4)), "source": "JNSKD_2023-24", "evidence_label": "[O]"})
        rows.append({"period": "2024", "incomplete_n": int(m.group(5)), "incomplete_pct": float(m.group(6)), "source": "JNSKD_2023-24", "evidence_label": "[O]"})
    return pd.DataFrame(rows)


def its_2020(annual: pd.DataFrame) -> pd.DataFrame:
    df = annual.loc[annual["year"].between(2000, 2024)].copy()
    df["time"] = df["year"] - 2000
    df["post"] = (df["year"] >= 2020).astype(int)
    df["time_after"] = np.where(df["year"] >= 2020, df["year"] - 2020, 0)
    y = df["incidence_0_4_per_100k"].to_numpy(float)
    X = np.column_stack([np.ones(len(df)), df["time"], df["post"], df["time_after"]])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    dof = max(len(y) - X.shape[1], 1)
    sigma2 = float(np.sum(resid**2) / dof)
    try:
        cov = sigma2 * np.linalg.inv(X.T @ X)
        se = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        se = np.array([np.nan] * 4)
    rows = []
    names = ["intercept", "pre_slope", "level_change_2020", "slope_change_after_2020"]
    for name, beta, s in zip(names, coef, se):
        z = beta / s if s and s == s and s > 0 else np.nan
        p = float(2 * stats.norm.sf(abs(z))) if z == z else None
        rows.append(
            {
                "model": "segmented_OLS_annual_incidence_2000_2024",
                "term": name,
                "estimate": float(beta),
                "se": None if s != s else float(s),
                "pval": p,
                "evidence_label": "[O]",
                "notes": "annual national series only; not a prefecture staggered design; COVID/NPI co-occurs with other 2020 changes",
            }
        )
    return pd.DataFrame(rows)


def run_m4() -> dict:
    ensure_directories()
    verify_config_lock()
    load_config()
    text_dir = DATA_PROCESSED / "m2_pdf_full"
    texts = {
        "2023_24": (text_dir / "2023_24.txt").read_text(encoding="utf-8"),
        "wave27": (text_dir / "wave27.txt").read_text(encoding="utf-8"),
        "wave26": (text_dir / "wave26.txt").read_text(encoding="utf-8"),
    }
    annual = parse_jnskd_2023_24_annual(texts["2023_24"])
    pref_recent = parse_jnskd_2023_24_prefecture(texts["2023_24"])
    pref_wave27 = parse_wave27_prefecture(texts["wave27"])
    monthly = monthly_kd_status(texts["2023_24"] + "\n" + texts["wave27"] + "\n" + texts["wave26"])
    age = parse_age_incidence_table6(texts["2023_24"])
    capture = parse_diagnostic_capture(texts)
    TABLES.mkdir(parents=True, exist_ok=True)
    annual.to_csv(TABLES / "m4_japan_annual_kd_series.csv", index=False)
    pref = pd.concat([pref_wave27, pref_recent], ignore_index=True)
    pref.to_csv(TABLES / "m4_japan_prefecture_kd_counts.csv", index=False)
    age.to_csv(TABLES / "m4_japan_age_incidence_2021_2024.csv", index=False)
    capture.to_csv(TABLES / "m4_diagnostic_capture_proxies.csv", index=False)

    apc = pd.DataFrame(
        [
            {
                "analysis": "age_period_cohort_decomposition",
                "status": "unidentifiable",
                "evidence_label": "[U]",
                "reason": "official extractable tables provide annual totals and only a short 2021-2024 age-incidence slice; a full age-by-year Lexis surface was not present as numeric tables",
                "n_annual_years": int(annual["year"].nunique()) if not annual.empty else 0,
                "n_age_year_rows": int(len(age)),
            }
        ]
    )
    apc.to_csv(TABLES / "m4_apc_decomposition.csv", index=False)

    early = pd.DataFrame(
        [
            {
                "exposure": "live births / first-birth share / maternal age / caesarean or preterm",
                "status": "blocked",
                "evidence_label": "[U]",
                "reason": "ESTAT_APP_ID missing and portal pages did not yield a machine-readable municipal table in this run",
            },
            {
                "exposure": "vaccine introduction years",
                "status": "not_retrieved_as_official_numeric_schedule",
                "evidence_label": "[U]",
                "reason": "no live official schedule table was locked into the analysis inputs; years were not filled from memory",
            },
        ]
    )
    early.to_csv(TABLES / "m4_early_life_exposures_timeline.csv", index=False)

    its = its_2020(annual) if not annual.empty else pd.DataFrame()
    # descriptive 2020 drop
    extra = []
    if set(annual["year"]) >= {2019, 2020, 2024}:
        c2019 = int(annual.loc[annual["year"] == 2019, "cases_total"].iloc[0])
        c2020 = int(annual.loc[annual["year"] == 2020, "cases_total"].iloc[0])
        c2024 = int(annual.loc[annual["year"] == 2024, "cases_total"].iloc[0])
        extra.append(
            {
                "model": "annual_count_contrast",
                "term": "pct_change_2020_vs_2019",
                "estimate": (c2020 - c2019) / c2019 * 100,
                "se": None,
                "pval": None,
                "evidence_label": "[O]",
                "notes": f"cases 2019={c2019}; 2020={c2020}; 2024={c2024}",
            }
        )
    its_out = pd.concat([its, pd.DataFrame(extra)], ignore_index=True) if extra else its
    its_out.to_csv(TABLES / "m4_quasi_experiment_its_results.csv", index=False)

    secular = []
    if not annual.empty:
        y = annual.loc[annual["year"].between(1970, 2019)]
        if len(y) >= 10:
            slope, intercept, r, p, se = stats.linregress(y["year"], y["incidence_0_4_per_100k"])
            secular.append({"window": "1970-2019", "slope_per_year": slope, "pval": p, "r": r, "evidence_label": "[O]"})
        y2 = annual.loc[annual["year"].between(2000, 2019)]
        if len(y2) >= 8:
            slope, intercept, r, p, se = stats.linregress(y2["year"], y2["incidence_0_4_per_100k"])
            secular.append({"window": "2000-2019", "slope_per_year": slope, "pval": p, "r": r, "evidence_label": "[O]"})
    pd.DataFrame(secular).to_csv(TABLES / "m4_secular_trend_slopes.csv", index=False)

    return {
        "annual_rows": int(len(annual)),
        "prefecture_rows": int(len(pref)),
        "monthly": monthly,
        "age_rows": int(len(age)),
        "capture_rows": int(len(capture)),
    }
