from __future__ import annotations

import json
from datetime import datetime, timezone

import pandas as pd

from src.common.config import verify_config_lock
from src.common.ledger import write_ledger
from src.common.paths import TABLES, OUTPUTS, ensure_directories
from src.m1_genetic_mr.coloc_loci import run_coloc_for_top_loci
from src.m1_genetic_mr.run_mr import run_mr
from src.m2_spatiotemporal_panel.run_m2 import run_m2
from src.m4_secular_apc.run_m4 import run_m4


def build_ledger() -> list[dict]:
    rows = []
    def add(record_id, module, claim, result_class, label, source, notes):
        rows.append(
            {
                "record_id": record_id,
                "module": module,
                "claim": claim,
                "result_class": result_class,
                "evidence_label": label,
                "source": source,
                "notes": notes,
            }
        )

    lag = pd.read_csv(TABLES / "m2_pathogen_kd_lag_scan_all.csv") if (TABLES / "m2_pathogen_kd_lag_scan_all.csv").exists() else pd.DataFrame()
    if not lag.empty:
        add("M2-LAG-001", "M2", "weekly pathogen-to-KD lag scan", "unidentifiable", "[U]", "m2_pathogen_kd_lag_scan_all.csv", "weekly prefecture KD series absent; all preregistered lags reported as unidentifiable")
        add("M2-LAG-002", "M2", "monthly pathogen-to-KD lag scan", "unidentifiable", "[U]", "m2_pathogen_kd_lag_scan_all.csv", "monthly KD published as figures only; not digitized")
    npi = pd.read_csv(TABLES / "m2_covid_npi_decoupling.csv") if (TABLES / "m2_covid_npi_decoupling.csv").exists() else pd.DataFrame()
    if not npi.empty:
        add("M2-NPI-001", "M2", "2020 pathogen and KD annual changes", "descriptive", "[O]", "m2_covid_npi_decoupling.csv", "annual contrasts are observations, not causal effects")
        spearman = npi.loc[npi["series"].astype(str).str.startswith("spearman_")]
        if not spearman.empty and "value_2023" in spearman.columns:
            n_sig = int((spearman["value_2023"] < 0.05).sum())
            add("M2-NPI-002", "M2", "annual KD-pathogen Spearman associations after FDR", "null_or_mixed", "[O]", "m2_covid_npi_decoupling.csv", f"{n_sig} of {len(spearman)} annual correlations had FDR q<0.05; ecological only")

    mr = pd.read_csv(TABLES / "m1_mr_all_results.csv") if (TABLES / "m1_mr_all_results.csv").exists() else pd.DataFrame()
    if not mr.empty and "method" in mr.columns:
        ivw = mr.loc[(mr["method"] == "IVW") & (mr["outcome_role"] == "primary")]
        if not ivw.empty:
            n_fdr = int(ivw["fdr_significant"].fillna(False).sum()) if "fdr_significant" in ivw.columns else 0
            add("M1-MR-001", "M1", "forward MR of available exposures on European KD", "scan_complete", "[O]", "m1_mr_all_results.csv", f"{n_fdr} IVW results survived FDR 0.05; robustness requires multi-method concordance and LD-panel clumping was unavailable")
        nc = mr.loc[(mr["method"] == "IVW") & (mr["outcome_role"] == "negative_control")]
        if not nc.empty:
            n_nc = int((nc["pval"] < 0.05).sum())
            hits = nc.loc[nc["pval"] < 0.05, ["exposure", "outcome"]].astype(str)
            hit_txt = "; ".join(f"{r.exposure}->{r.outcome}" for r in hits.itertuples(index=False)) or "none"
            add("M1-MR-NC", "M1", "negative-control MR outcomes", "pipeline_check", "[O]", "m1_mr_all_results.csv", f"{n_nc} of {len(nc)} negative-control IVW tests had raw p<0.05: {hit_txt}")
        add("M1-MR-EA", "M1", "East Asian KD MR", "unidentifiable", "[U]", "m1_mr_all_results.csv", "no East Asian KD full summary statistics")
    coloc = pd.read_csv(TABLES / "m1_coloc_and_cross_disease.csv") if (TABLES / "m1_coloc_and_cross_disease.csv").exists() else pd.DataFrame()
    if not coloc.empty:
        n_h4 = int((coloc.get("pp_h4", pd.Series(dtype=float)) > 0.8).sum()) if "pp_h4" in coloc.columns else 0
        add("M1-COLOC-001", "M1", "coloc PP.H4>0.8", "scan_complete", "[O]", "m1_coloc_and_cross_disease.csv", f"{n_h4} loci exceeded PP.H4 0.8")

    add("M4-APC-001", "M4", "age-period-cohort decomposition", "unidentifiable", "[U]", "m4_apc_decomposition.csv", "full age-by-year surface not available as numeric tables")
    add("M4-EARLY-001", "M4", "early-life exposure ITS/DiD", "unidentifiable", "[U]", "m4_early_life_exposures_timeline.csv", "e-Stat app ID missing; vaccine years not filled from memory")
    annual = pd.read_csv(TABLES / "m4_japan_annual_kd_series.csv") if (TABLES / "m4_japan_annual_kd_series.csv").exists() else pd.DataFrame()
    if not annual.empty:
        add("M4-ANN-001", "M4", "Japan annual KD counts 1965-2024 extracted from official table", "observation", "[O]", "m4_japan_annual_kd_series.csv", f"n_years={annual['year'].nunique()}")
    return rows


def main() -> None:
    ensure_directories()
    verify_config_lock()
    summary = {
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "m4": run_m4(),
        "m2": run_m2(reuse_panel=True),
        "m1": run_mr(),
    }
    coloc = run_coloc_for_top_loci()
    summary["coloc_rows"] = int(len(coloc))
    ledger = build_ledger()
    write_ledger(ledger)
    summary["ledger_rows"] = len(ledger)
    summary["finished_at_utc"] = datetime.now(timezone.utc).isoformat()
    (OUTPUTS / "m2_handoff.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
