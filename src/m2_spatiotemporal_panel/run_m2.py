from __future__ import annotations

import pandas as pd
from scipy import stats

from src.common.config import load_config, verify_config_lock
from src.common.paths import DATA_PROCESSED, TABLES, ensure_directories
from src.common.stats import benjamini_hochberg
from src.m2_spatiotemporal_panel.harvest_idwr import harvest_idwr_panel
from src.m2_spatiotemporal_panel.lags import locked_lag_months, locked_lag_weeks, scan_lags


TRANSMISSION_CLASS = {
    "インフルエンザ": "droplet_aerosol",
    "COVID-19": "droplet_aerosol",
    "ＲＳウイルス感染症": "droplet_contact",
    "咽頭結膜熱": "droplet_contact",
    "Ａ群溶血性レンサ球菌咽頭炎": "droplet_contact",
    "水痘": "droplet_contact",
    "流行性耳下腺炎": "droplet_contact",
    "手足口病": "faecal_oral_contact",
    "ヘルパンギーナ": "faecal_oral_contact",
    "感染性胃腸炎": "faecal_oral",
    "感染性胃腸炎（ロタウイルス）": "faecal_oral",
    "伝染性紅斑": "droplet_contact",
    "突発性発しん": "other_or_unknown",
    "マイコプラズマ肺炎": "droplet_aerosol",
    "クラミジア肺炎": "droplet_aerosol",
    "急性出血性結膜炎": "contact",
    "流行性角結膜炎": "contact",
    "細菌性髄膜炎": "other_or_unknown",
    "無菌性髄膜炎": "other_or_unknown",
}


def national_weekly(panel: pd.DataFrame) -> pd.DataFrame:
    sub = panel.loc[panel["prefecture"] == "総数"].copy()
    if sub.empty:
        sub = (
            panel.loc[panel["prefecture"] != "総数"]
            .groupby(["year", "week", "disease"], as_index=False)["reports"]
            .sum()
        )
    return sub


def run_m2(reuse_panel: bool = True) -> dict:
    ensure_directories()
    verify_config_lock()
    config = load_config()
    panel_path = DATA_PROCESSED / "m2_panel" / "idwr_teiten_panel_long.csv"
    if reuse_panel and panel_path.exists():
        panel = pd.read_csv(panel_path)
        harvest_info = {"n_week_files": None, "reused": True}
    else:
        harvested = harvest_idwr_panel()
        panel = harvested["panel"]
        harvest_info = {"n_week_files": harvested["n_week_files"], "reused": False}

    TABLES.mkdir(parents=True, exist_ok=True)
    if panel.empty:
        clean = pd.DataFrame(columns=["year", "week", "prefecture", "disease", "reports", "reports_per_sentinel", "source_url", "evidence_label"])
    else:
        clean = panel.copy()
        clean["transmission_class"] = clean["disease"].map(TRANSMISSION_CLASS).fillna("unclassified")
    clean.to_csv(TABLES / "m2_niid_idwr_panel_clean.csv", index=False)

    lag = scan_lags(pathogen_panel=clean, kd_weekly=None)
    lag_rows = []
    diseases = sorted(clean["disease"].dropna().unique()) if not clean.empty else []
    for disease in diseases:
        for lag_w in locked_lag_weeks():
            lag_rows.append(
                {
                    "outcome": "weekly_prefecture_KD",
                    "exposure": disease,
                    "lag_weeks": lag_w,
                    "estimate": None,
                    "pval": None,
                    "fdr_q": None,
                    "status": "unidentifiable",
                    "evidence_label": "[U]",
                    "reason": lag["reason"],
                }
            )
        for lag_m in locked_lag_months():
            lag_rows.append(
                {
                    "outcome": "monthly_KD",
                    "exposure": disease,
                    "lag_months": lag_m,
                    "estimate": None,
                    "pval": None,
                    "fdr_q": None,
                    "status": "unidentifiable",
                    "evidence_label": "[U]",
                    "reason": "monthly KD counts were published only as figures; digitization excluded",
                }
            )
    lag_df = pd.DataFrame(lag_rows)
    lag_df.to_csv(TABLES / "m2_pathogen_kd_lag_scan_all.csv", index=False)

    # NPI descriptive decoupling using national annual KD counts and annual pathogen sums.
    annual_kd_path = TABLES / "m4_japan_annual_kd_series.csv"
    npi_rows = []
    if annual_kd_path.exists() and not clean.empty:
        kd = pd.read_csv(annual_kd_path)
        nat = national_weekly(clean)
        week_cov = (
            nat.groupby("year", as_index=False)["week"]
            .nunique()
            .rename(columns={"week": "n_weeks"})
        )
        week_cov["complete_year"] = week_cov["n_weeks"] >= 52
        week_cov.to_csv(TABLES / "m2_idwr_week_coverage.csv", index=False)
        complete_years = set(week_cov.loc[week_cov["complete_year"], "year"].astype(int))
        annual_path = (
            nat.dropna(subset=["reports"])
            .loc[nat["year"].isin(complete_years)]
            .groupby(["year", "disease"], as_index=False)["reports"]
            .sum()
            .rename(columns={"reports": "annual_reports"})
        )
        start, end = config["module_2_spatiotemporal_panel"]["npi_window"]["start"], config["module_2_spatiotemporal_panel"]["npi_window"]["end"]
        baseline_years = [2018, 2019]
        for disease, g in annual_path.groupby("disease"):
            base = g.loc[g["year"].isin(baseline_years), "annual_reports"]
            y2020 = g.loc[g["year"] == 2020, "annual_reports"]
            y2023 = g.loc[g["year"] == 2023, "annual_reports"]
            y2024 = g.loc[g["year"] == 2024, "annual_reports"]
            if base.empty or y2020.empty:
                npi_rows.append(
                    {
                        "series": disease,
                        "transmission_class": TRANSMISSION_CLASS.get(disease, "unclassified"),
                        "baseline_mean_2018_2019": None if base.empty else float(base.mean()),
                        "value_2020": None if y2020.empty else float(y2020.iloc[0]),
                        "pct_change_2020_vs_baseline": None,
                        "value_2023": None if y2023.empty else float(y2023.iloc[0]),
                        "value_2024": None if y2024.empty else float(y2024.iloc[0]),
                        "evidence_label": "[U]",
                        "notes": "insufficient overlapping years for the preregistered NPI window",
                    }
                )
                continue
            baseline = float(base.mean())
            v2020 = float(y2020.iloc[0])
            npi_rows.append(
                {
                    "series": disease,
                    "transmission_class": TRANSMISSION_CLASS.get(disease, "unclassified"),
                    "baseline_mean_2018_2019": baseline,
                    "value_2020": v2020,
                    "pct_change_2020_vs_baseline": None if baseline == 0 else (v2020 - baseline) / baseline * 100,
                    "value_2023": None if y2023.empty else float(y2023.iloc[0]),
                    "value_2024": None if y2024.empty else float(y2024.iloc[0]),
                    "evidence_label": "[O]",
                    "notes": f"IDWR national annual sum of weekly reports; NPI window {start} to {end}; not a causal estimate",
                }
            )
        if set(kd["year"]) >= {2018, 2019, 2020}:
            base = float(kd.loc[kd["year"].isin(baseline_years), "cases_total"].mean())
            v2020 = float(kd.loc[kd["year"] == 2020, "cases_total"].iloc[0])
            npi_rows.append(
                {
                    "series": "Kawasaki_disease_national_survey",
                    "transmission_class": "outcome",
                    "baseline_mean_2018_2019": base,
                    "value_2020": v2020,
                    "pct_change_2020_vs_baseline": (v2020 - base) / base * 100,
                    "value_2023": float(kd.loc[kd["year"] == 2023, "cases_total"].iloc[0]) if (kd["year"] == 2023).any() else None,
                    "value_2024": float(kd.loc[kd["year"] == 2024, "cases_total"].iloc[0]) if (kd["year"] == 2024).any() else None,
                    "evidence_label": "[O]",
                    "notes": "Jichi nationwide survey annual counts; ascertainment differs from IDWR sentinel reports",
                }
            )
        # Spearman of annual KD vs pathogen in overlapping years, full spectrum, then FDR.
        overlap_rows = []
        years = sorted(set(kd["year"]).intersection(set(annual_path["year"])))
        pvals = []
        tmp = []
        for disease, g in annual_path.groupby("disease"):
            merged = kd.merge(g, on="year")
            if len(merged) < 4:
                rho, p = None, None
            else:
                rho, p = stats.spearmanr(merged["cases_total"], merged["annual_reports"])
            tmp.append((disease, rho, p, len(merged)))
            if p is not None and p == p:
                pvals.append(p)
        qvals = benjamini_hochberg(pvals) if pvals else []
        qi = 0
        for disease, rho, p, n in tmp:
            q = None
            if p is not None and p == p:
                q = qvals[qi]
                qi += 1
            overlap_rows.append(
                {
                    "series": f"spearman_annual_KD_vs_{disease}",
                    "transmission_class": TRANSMISSION_CLASS.get(disease, "unclassified"),
                    "baseline_mean_2018_2019": None,
                    "value_2020": rho,
                    "pct_change_2020_vs_baseline": p,
                    "value_2023": q,
                    "value_2024": n,
                    "evidence_label": "[O]",
                    "notes": "value_2020=spearman rho; pct_change=raw p; value_2023=BH FDR q; value_2024=n years; ecological annual correlation only",
                }
            )
        npi_rows.extend(overlap_rows)
    npi = pd.DataFrame(npi_rows)
    npi.to_csv(TABLES / "m2_covid_npi_decoupling.csv", index=False)

    nc = pd.DataFrame(
        [
            {
                "negative_control": "non-infectious paediatric injury or fixed healthcare utilisation",
                "status": "unavailable",
                "evidence_label": "[U]",
                "reason": "no official weekly prefecture injury/utilisation series was retrieved alongside IDWR",
            },
            {
                "negative_control": "weather confounders",
                "status": "not_harvested",
                "evidence_label": "[U]",
                "reason": "JMA/ERA5 prefecture weekly weather files were not retrieved in this milestone run",
            },
        ]
    )
    nc.to_csv(TABLES / "m2_negative_controls.csv", index=False)
    return {
        "harvest": harvest_info,
        "panel_rows": int(len(clean)),
        "n_diseases": int(clean["disease"].nunique()) if not clean.empty else 0,
        "lag_rows": int(len(lag_df)),
        "contains_kawasaki": bool(clean["disease"].astype(str).str.contains("川崎").any()) if not clean.empty else False,
    }
