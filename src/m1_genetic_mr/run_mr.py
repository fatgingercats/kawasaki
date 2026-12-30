from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from src.common.config import load_config, verify_config_lock
from src.common.http_client import write_json
from src.common.paths import DATA_PROCESSED, DATA_RAW, TABLES, ensure_directories
from src.common.stats import benjamini_hochberg
from src.m1_genetic_mr.catalog_meta import load_catalog_records
from src.m1_genetic_mr.download_sumstats import gzip_ok
from src.m1_genetic_mr.gwas_io import distance_clump, load_reconstructed_kd, read_sumstats
from src.m1_genetic_mr.mr_methods import run_mr_battery


FILE_MAP = {
    "GCST90013537": DATA_RAW / "m2_gwas" / "files" / "GCST90013537.h.tsv.gz",
    "GCST90014243": DATA_RAW / "m2_gwas" / "files" / "GCST90014243.h.tsv.gz",
    "GCST90018950": DATA_RAW / "m2_gwas" / "files" / "GCST90018950.h.tsv.gz",
    "GCST90018961": DATA_RAW / "m2_gwas" / "files" / "GCST90018961.h.tsv.gz",
    "GCST90025967": DATA_RAW / "m2_gwas" / "files" / "GCST90025967.h.tsv.gz",
    "GCST90652548": DATA_RAW / "m2_gwas" / "files" / "GCST90652548.h.tsv.gz",
    "GCST90025984": DATA_RAW / "m2_gwas" / "files" / "GCST90025984.h.tsv.gz",
    "GCST90025977": DATA_RAW / "m2_gwas" / "files" / "GCST90025977.h.tsv.gz",
    "GCST90014022": DATA_RAW / "m2_gwas" / "files" / "GCST90014022.h.tsv.gz",
    "GCST90081484": DATA_RAW / "m2_gwas" / "files" / "GCST90081484.h.tsv.gz",
}


def _usable(path: Path) -> bool:
    if not path.exists() or path.stat().st_size <= 1000:
        return False
    if str(path).endswith(".gz"):
        return gzip_ok(path)
    return True


def _flatten_methods(prefix: dict, battery: dict) -> list[dict]:
    rows = []
    for method in battery.get("methods", []):
        row = dict(prefix)
        row.update(method)
        row["n_instruments"] = battery.get("n_instruments")
        row["mean_f"] = battery.get("mean_f")
        row["min_f"] = battery.get("min_f")
        rows.append(row)
    if not rows:
        row = dict(prefix)
        row.update({"method": None, "beta": None, "se": None, "pval": None, "n_instruments": battery.get("n_instruments", 0), "error": battery.get("error")})
        rows.append(row)
    return rows


def _attach_n(df: pd.DataFrame, n_value) -> pd.DataFrame:
    if df.empty:
        return df
    out = df.copy()
    if "n" not in out.columns or out["n"].isna().all():
        out["n"] = n_value
    return out


def _robust_flag(group: pd.DataFrame) -> bool:
    ivw = group.loc[group["method"] == "IVW"]
    wm = group.loc[group["method"] == "Weighted_Median"]
    egger = group.loc[group["method"] == "MR_Egger"]
    steiger = group.loc[group["method"] == "Steiger_directionality"]
    if ivw.empty or not bool(ivw.iloc[0].get("fdr_significant")):
        return False
    if int(ivw.iloc[0].get("n_instruments") or 0) < 3:
        return False
    if pd.isna(ivw.iloc[0].get("mean_f")) or float(ivw.iloc[0]["mean_f"]) < 10:
        return False
    ivw_beta = ivw.iloc[0].get("beta")
    if wm.empty or ivw_beta is None or wm.iloc[0].get("beta") is None:
        return False
    if (float(ivw_beta) > 0) != (float(wm.iloc[0]["beta"]) > 0):
        return False
    if steiger.empty or not bool(steiger.iloc[0].get("correct_direction")):
        return False
    if not egger.empty and egger.iloc[0].get("intercept_pval") is not None and float(egger.iloc[0]["intercept_pval"]) < 0.05:
        return False
    return True


def run_mr() -> dict:
    ensure_directories()
    verify_config_lock()
    config = load_config()
    fmin = float(config["statistics"]["mr_weak_instrument_f_min"])
    processed = DATA_PROCESSED / "m2_gwas"
    processed.mkdir(parents=True, exist_ok=True)
    catalog = load_catalog_records()
    pd.DataFrame(catalog.values()).to_csv(TABLES / "m1_gwas_analysis_inputs.csv", index=False)

    inventory_rows = []
    for acc, path in FILE_MAP.items():
        inventory_rows.append(
            {
                "accession_id": acc,
                "local_path": str(path),
                "present": _usable(path),
                "bytes": path.stat().st_size if path.exists() else 0,
                "catalog_n": catalog.get(acc, {}).get("n"),
                "catalog_sample_size": catalog.get(acc, {}).get("initial_sample_size"),
            }
        )
    pd.DataFrame(inventory_rows).to_csv(TABLES / "m1_gwas_sumstats_download_status.csv", index=False)

    results = []
    instruments_log = []
    kd_path = FILE_MAP["GCST90013537"]
    original_kd = DATA_RAW / "m2_gwas" / "original" / "GCST90013537_buildGRCh37.tsv"
    processed_kd = processed / "kd_gcst90013537_usable_snps.csv"
    audit_path = processed / "kd_gcst90013537_effect_audit.json"
    kd_calib = {}
    if processed_kd.exists() and processed_kd.stat().st_size > 1000:
        kd = pd.read_csv(processed_kd)
        kd_source = "processed_reconstructed_cache"
        if audit_path.exists():
            kd_calib = json.loads(audit_path.read_text(encoding="utf-8"))
    else:
        kd_h = read_sumstats(kd_path) if _usable(kd_path) else pd.DataFrame()
        if kd_h.empty and original_kd.exists() and _usable(kd_path):
            kd, kd_calib = load_reconstructed_kd(original_kd, kd_path)
            kd_source = "reconstructed_from_deposited_khor_and_new_cohort_components"
        elif not kd_h.empty:
            kd = kd_h
            kd_source = "harmonised"
        else:
            kd = pd.DataFrame()
            kd_source = "missing"
    if kd.empty:
        results.append(
            {
                "analysis": "forward_MR",
                "exposure": "ALL",
                "outcome": "KD_European_GCST90013537",
                "ancestry": "European",
                "status": "unidentifiable",
                "evidence_label": "[U]",
                "reason": "primary European KD file missing or lacks usable beta/SE",
            }
        )
        pd.DataFrame(results).to_csv(TABLES / "m1_mr_all_results.csv", index=False)
        return {"status": "missing_kd"}

    if kd_source != "processed_reconstructed_cache":
        kd.to_csv(processed_kd, index=False)
    audit_payload = {"source": kd_calib.get("source", kd_source), "n_snps": int(len(kd)), **{k: v for k, v in kd_calib.items() if k not in {"source", "n_snps"}}}
    audit_payload["kd_effect_limitation"] = "harmonised GCST90013537 stores p-values only; effects were inverse-variance reconstructed from deposited Khor log-OR/SE and new-cohort score/info, then mapped to unique rsIDs. Reconstruction correlates with deposited z.meta but is not identical."
    write_json(audit_path, audit_payload)
    kd = _attach_n(kd, catalog.get("GCST90013537", {}).get("n"))

    exposures = [
        ("C-reactive protein", "GCST90018950", "mixed_European_EastAsian_file"),
        ("LDL cholesterol", "GCST90018961", "mixed_European_EastAsian_file"),
        ("vitamin D", "GCST90025967", "European"),
        ("vitamin D levels", "GCST90652548", "European_British"),
        ("lymphocyte count", "GCST90025984", "European"),
        ("neutrophil count", "GCST90025977", "European"),
    ]
    outcomes = [
        ("Kawasaki disease", "GCST90013537", "European", "primary"),
        ("Kawasaki disease replication", "GCST90014243", "European", "replication"),
        ("bone mineral density", "GCST90014022", "European", "negative_control"),
        ("fracture", "GCST90081484", "European", "negative_control"),
    ]

    clumped_by_exposure: dict[str, pd.DataFrame] = {}
    for exp_label, exp_acc, exp_ancestry in exposures:
        path = FILE_MAP[exp_acc]
        if not _usable(path):
            for out_label, out_acc, out_ancestry, role in outcomes:
                results.append(
                    {
                        "analysis": "forward_MR",
                        "exposure": exp_label,
                        "exposure_id": exp_acc,
                        "outcome": out_label,
                        "outcome_id": out_acc,
                        "outcome_role": role,
                        "ancestry_exposure": exp_ancestry,
                        "ancestry_outcome": out_ancestry,
                        "status": "unidentifiable",
                        "evidence_label": "[U]",
                        "reason": "exposure summary statistics not downloaded or gzip invalid",
                    }
                )
            continue
        raw_exp = read_sumstats(path, pmax=5e-8)
        raw_exp = raw_exp.loc[(raw_exp["beta"] / raw_exp["se"]) ** 2 >= fmin]
        clumped = distance_clump(raw_exp)
        clumped = _attach_n(clumped, catalog.get(exp_acc, {}).get("n"))
        clumped_by_exposure[exp_acc] = clumped
        instruments_log.append(
            {
                "exposure": exp_label,
                "exposure_id": exp_acc,
                "n_gws_f10": int(len(raw_exp)),
                "n_clumped": int(len(clumped)),
                "clump_method": "distance_1Mb_no_ancestry_LD_panel",
                "ancestry": exp_ancestry,
            }
        )

    instrument_union = set()
    for clumped in clumped_by_exposure.values():
        instrument_union.update(clumped["snp"].tolist())

    outcome_tables = {"GCST90013537": kd}
    for _, out_acc, _, _ in outcomes:
        if out_acc == "GCST90013537":
            continue
        if _usable(FILE_MAP[out_acc]) and instrument_union:
            outcome_tables[out_acc] = _attach_n(read_sumstats(FILE_MAP[out_acc], rsids=instrument_union), catalog.get(out_acc, {}).get("n"))
        else:
            outcome_tables[out_acc] = pd.DataFrame()

    for exp_label, exp_acc, exp_ancestry in exposures:
        clumped = clumped_by_exposure.get(exp_acc, pd.DataFrame())
        if exp_acc not in clumped_by_exposure:
            continue
        snps = set(clumped["snp"]) if not clumped.empty else set()
        for out_label, out_acc, out_ancestry, role in outcomes:
            out_df = outcome_tables.get(out_acc, pd.DataFrame())
            prefix = {
                "analysis": "forward_MR",
                "exposure": exp_label,
                "exposure_id": exp_acc,
                "outcome": out_label,
                "outcome_id": out_acc,
                "outcome_role": role,
                "ancestry_exposure": exp_ancestry,
                "ancestry_outcome": out_ancestry,
                "ld_clump": "distance_1Mb",
                "status": "estimated",
                "kd_effect_source": kd_source if out_acc == "GCST90013537" else None,
            }
            if out_df.empty or clumped.empty:
                row = dict(prefix)
                row.update({"status": "unidentifiable", "evidence_label": "[U]", "reason": "no instruments or outcome SNPs", "method": None, "pval": None})
                results.append(row)
                continue
            out_sub = out_df.loc[out_df["snp"].isin(snps)].copy()
            battery = run_mr_battery(clumped, out_sub)
            note = "MR estimate under standard IV assumptions; LD clumping used 1Mb distance because no ancestry reference panel was available"
            if "mixed" in exp_ancestry:
                note += "; exposure file pools European and East Asian samples and is not an ancestry-matched European analysis"
            if out_acc == "GCST90013537":
                note += "; KD effects are reconstructed from deposited components and are not identical to deposited z.meta"
            for row in _flatten_methods(prefix, battery):
                row["evidence_label"] = "[O]" if row.get("pval") is not None or row.get("method") == "Steiger_directionality" else "[U]"
                row["causal_note"] = note
                results.append(row)

    kd_gws = kd.loc[kd["pval"] <= 5e-8].copy()
    kd_gws = kd_gws.loc[(kd_gws["beta"] / kd_gws["se"]) ** 2 >= fmin]
    kd_inst = distance_clump(kd_gws)
    instruments_log.append({"exposure": "Kawasaki disease", "exposure_id": "GCST90013537", "n_gws_f10": int(len(kd_gws)), "n_clumped": int(len(kd_inst)), "clump_method": "distance_1Mb_no_ancestry_LD_panel"})
    kd_snps = set(kd_inst["snp"]) if not kd_inst.empty else set()
    for exp_label, exp_acc, exp_ancestry in exposures:
        path = FILE_MAP[exp_acc]
        prefix = {
            "analysis": "reverse_MR",
            "exposure": "Kawasaki disease",
            "exposure_id": "GCST90013537",
            "outcome": exp_label,
            "outcome_id": exp_acc,
            "outcome_role": "reverse",
            "ancestry_exposure": "European",
            "ancestry_outcome": exp_ancestry,
            "ld_clump": "distance_1Mb",
            "kd_effect_source": kd_source,
        }
        if not _usable(path) or kd_inst.empty:
            row = dict(prefix)
            row.update({"status": "unidentifiable", "evidence_label": "[U]", "reason": "KD instruments or exposure file missing", "method": None, "pval": None})
            results.append(row)
            continue
        exp_lookup = _attach_n(read_sumstats(path, rsids=kd_snps), catalog.get(exp_acc, {}).get("n"))
        battery = run_mr_battery(kd_inst, exp_lookup)
        for row in _flatten_methods(prefix, battery):
            row["status"] = "estimated" if row.get("method") else "unidentifiable"
            row["evidence_label"] = "[O]" if row.get("pval") is not None or row.get("method") == "Steiger_directionality" else "[U]"
            row["causal_note"] = "reverse MR; same LD-panel and KD-reconstruction limitations as forward MR"
            results.append(row)

    for item in [
        ("East Asian KD GWAS MR", "no East Asian KD study returned full summary statistics from the live catalog"),
        ("myopia negative control MR", "live catalog myopia studies lacked full summary statistics"),
        ("IL-6 / IL-1 / TNF / calcium / immune-cell panel MR", "disease_trait queries returned 0 for several cytokines; EFO hits were protein-QTL or non-matched ancestries and were not substituted after seeing KD results"),
        ("ancestry pooling", "East Asian and European statistics were not pooled"),
        ("East Asian CRP/LDL exposure MR against European KD", "East Asian CRP GCST90018730 and LDL GCST90018741 have full summary statistics, but no East Asian KD outcome summary statistics were available; cross-ancestry MR was not substituted"),
    ]:
        results.append(
            {
                "analysis": "availability",
                "exposure": item[0],
                "status": "unidentifiable" if "pooling" not in item[0] else "not_performed",
                "evidence_label": "[U]" if "pooling" not in item[0] else "[O]",
                "reason": item[1],
                "method": None,
                "pval": None,
            }
        )

    res = pd.DataFrame(results)
    if "pval" in res.columns:
        res["fdr_q"] = None
        res["fdr_significant"] = False
        for (analysis, role), sub in res.groupby(["analysis", "outcome_role"], dropna=False):
            mask = sub["pval"].notna() & (sub["method"] == "IVW")
            idx = sub.loc[mask].index
            pvals = res.loc[idx, "pval"].astype(float).tolist()
            q = benjamini_hochberg(pvals)
            res.loc[idx, "fdr_q"] = q
            res.loc[idx, "fdr_significant"] = [x < float(config["statistics"]["fdr_threshold"]) for x in q]
        res["robust_multi_method"] = False
        if {"analysis", "exposure_id", "outcome_id"}.issubset(res.columns):
            for _, group in res.groupby(["analysis", "exposure_id", "outcome_id"], dropna=False):
                flag = _robust_flag(group)
                res.loc[group.index, "robust_multi_method"] = flag
                if flag:
                    res.loc[group.index, "evidence_label"] = "[C]"
    res.to_csv(TABLES / "m1_mr_all_results.csv", index=False)
    pd.DataFrame(instruments_log).to_csv(TABLES / "m1_mr_instrument_log.csv", index=False)
    write_json(processed / "mr_run_summary.json", {"n_result_rows": int(len(res)), "n_kd_snps": int(len(kd)), "kd_source": kd_source})
    return {"n_result_rows": int(len(res)), "n_kd_snps": int(len(kd)), "kd_source": kd_source}
