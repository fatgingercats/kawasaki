from __future__ import annotations

import pandas as pd

from src.common.config import load_config


def locked_lag_weeks() -> list[int]:
    return list(load_config()["module_2_spatiotemporal_panel"]["lag_weeks"])


def locked_lag_months() -> list[int]:
    return list(load_config()["module_2_spatiotemporal_panel"]["lag_months_if_weekly_kd_unavailable"])


def scan_lags(*, pathogen_panel: pd.DataFrame, kd_weekly: pd.DataFrame | None) -> dict:
    lags = locked_lag_weeks()
    if kd_weekly is None or kd_weekly.empty:
        return {
            "status": "unidentifiable",
            "evidence_label": "[U]",
            "lags_tested": lags,
            "n_pathogen_rows": int(len(pathogen_panel)),
            "reason": "weekly prefecture KD outcome series was not present in official numeric tables",
            "results": [],
        }
    raise NotImplementedError("weekly KD lag scan is only executed when an official weekly KD series exists")
