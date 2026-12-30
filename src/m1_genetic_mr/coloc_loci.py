from __future__ import annotations

import subprocess

import pandas as pd

from src.common.paths import DATA_PROCESSED, DATA_RAW, TABLES
from src.m1_genetic_mr.catalog_meta import load_catalog_records
from src.m1_genetic_mr.gwas_io import extract_windows, read_sumstats


EXPOSURES = {
    "C-reactive protein": ("GCST90018950", DATA_RAW / "m2_gwas" / "files" / "GCST90018950.h.tsv.gz"),
    "LDL cholesterol": ("GCST90018961", DATA_RAW / "m2_gwas" / "files" / "GCST90018961.h.tsv.gz"),
    "vitamin D": ("GCST90025967", DATA_RAW / "m2_gwas" / "files" / "GCST90025967.h.tsv.gz"),
    "vitamin D levels": ("GCST90652548", DATA_RAW / "m2_gwas" / "files" / "GCST90652548.h.tsv.gz"),
    "lymphocyte count": ("GCST90025984", DATA_RAW / "m2_gwas" / "files" / "GCST90025984.h.tsv.gz"),
    "neutrophil count": ("GCST90025977", DATA_RAW / "m2_gwas" / "files" / "GCST90025977.h.tsv.gz"),
}


def _lead_loci(df: pd.DataFrame, max_loci: int) -> pd.DataFrame:
    if df.empty:
        return df
    work = df.dropna(subset=["pval", "chrom", "pos"]).sort_values("pval")
    leads = work.drop_duplicates(["chrom"]).head(max_loci)
    return leads


def _run_coloc(d1: pd.DataFrame, d2: pd.DataFrame, n1: int | None, n2: int | None, s2: float | None, out_dir, tag: str) -> dict:
    merged = d1.merge(d2, on="snp", suffixes=("_1", "_2"))
    if len(merged) < 20:
        return {"n_overlap": int(len(merged)), "pp_h4": None, "status": "insufficient_overlap", "evidence_label": "[U]"}
    if n1 is None or n2 is None or s2 is None:
        return {
            "n_overlap": int(len(merged)),
            "pp_h4": None,
            "status": "unidentifiable",
            "evidence_label": "[U]",
            "reason": "catalog sample size or KD case fraction missing",
        }
    in1 = out_dir / f"{tag}_d1.csv"
    in2 = out_dir / f"{tag}_d2.csv"
    merged[["snp", "beta_1", "se_1", "eaf_1"]].rename(columns={"beta_1": "beta", "se_1": "se", "eaf_1": "eaf"}).to_csv(in1, index=False)
    merged[["snp", "beta_2", "se_2", "eaf_2"]].rename(columns={"beta_2": "beta", "se_2": "se", "eaf_2": "eaf"}).to_csv(in2, index=False)
    r_script = f"""
    suppressMessages(library(coloc))
    d1 <- read.csv("{in1}")
    d2 <- read.csv("{in2}")
    d1 <- d1[is.finite(d1$beta) & is.finite(d1$se) & d1$se>0,]
    d2 <- d2[is.finite(d2$beta) & is.finite(d2$se) & d2$se>0,]
    common <- intersect(d1$snp, d2$snp)
    d1 <- d1[match(common, d1$snp),]
    d2 <- d2[match(common, d2$snp),]
    ds1 <- list(beta=d1$beta, varbeta=d1$se^2, snp=d1$snp, type="quant", N={int(n1)}, MAF=pmin(pmax(ifelse(is.na(d1$eaf),0.2,d1$eaf),0.01),0.99))
    ds2 <- list(beta=d2$beta, varbeta=d2$se^2, snp=d2$snp, type="cc", s={float(s2)}, N={int(n2)}, MAF=pmin(pmax(ifelse(is.na(d2$eaf),0.2,d2$eaf),0.01),0.99))
    fit <- coloc.abf(ds1, ds2)
    cat(paste(fit$summary, collapse=","))
    """
    proc = subprocess.run(["Rscript", "-e", r_script], capture_output=True, text=True, timeout=180)
    summary = proc.stdout.strip().split(",")
    pp_h4 = float(summary[-1]) if len(summary) >= 6 else None
    return {
        "n_overlap": int(len(merged)),
        "pp_h4": pp_h4,
        "status": "estimated" if pp_h4 is not None else "coloc_failed",
        "evidence_label": "[C]" if pp_h4 is not None and pp_h4 > 0.8 else ("[O]" if pp_h4 is not None else "[U]"),
        "coloc_summary": proc.stdout.strip(),
        "stderr": proc.stderr[-300:] if proc.returncode else "",
        "n_exposure": int(n1),
        "n_kd": int(n2),
        "kd_case_fraction": float(s2),
        "maf_fallback": "KD EAF absent; coloc MAF fallback 0.2 used only when EAF missing",
    }


def run_coloc_for_top_loci(max_loci: int = 5) -> pd.DataFrame:
    rows = []
    kd_path = DATA_PROCESSED / "m2_gwas" / "kd_gcst90013537_usable_snps.csv"
    if not kd_path.exists():
        out = pd.DataFrame([{"status": "unidentifiable", "evidence_label": "[U]", "reason": "reconstructed KD table missing", "pp_h4": None}])
        out.to_csv(TABLES / "m1_coloc_and_cross_disease.csv", index=False)
        return out
    kd = pd.read_csv(kd_path)
    catalog = load_catalog_records()
    kd_meta = catalog.get("GCST90013537", {})
    n_kd = kd_meta.get("n")
    s_kd = kd_meta.get("case_fraction")
    processed = DATA_PROCESSED / "m2_gwas" / "coloc"
    processed.mkdir(parents=True, exist_ok=True)

    kd_leads = _lead_loci(kd.loc[kd["pval"] <= 5e-8], max_loci=max_loci)

    for exposure, (acc, path) in EXPOSURES.items():
        n_exp = catalog.get(acc, {}).get("n")
        if not path.exists():
            rows.append({"exposure": exposure, "exposure_id": acc, "status": "unidentifiable", "evidence_label": "[U]", "reason": "exposure file missing", "pp_h4": None})
            continue
        exp_gws = read_sumstats(path, pmax=5e-8)
        exp_leads = _lead_loci(exp_gws, max_loci=max_loci)
        windows = []
        locus_meta = []
        for locus in exp_leads.itertuples(index=False):
            key = f"exp_{locus.snp}"
            windows.append((key, str(locus.chrom), int(locus.pos - 500_000), int(locus.pos + 500_000)))
            locus_meta.append((key, "exposure_gws_lead", locus.snp, str(locus.chrom), int(locus.pos)))
        for locus in kd_leads.itertuples(index=False):
            key = f"kd_{locus.snp}"
            windows.append((key, str(locus.chrom), int(locus.pos - 500_000), int(locus.pos + 500_000)))
            locus_meta.append((key, "kd_gws_lead", locus.snp, str(locus.chrom), int(locus.pos)))
        if not windows:
            rows.append({"exposure": exposure, "exposure_id": acc, "status": "no_gws_locus", "evidence_label": "[O]", "reason": "no p<5e-8 locus in exposure or KD", "pp_h4": None})
            continue
        extracted = extract_windows(path, windows)
        for key, locus_role, lead_snp, chrom, pos in locus_meta:
            d1 = extracted.get(key, pd.DataFrame())
            if d1.empty:
                rows.append({"exposure": exposure, "exposure_id": acc, "lead_snp": lead_snp, "locus_role": locus_role, "chrom": chrom, "status": "unidentifiable", "evidence_label": "[U]", "reason": "exposure region empty", "pp_h4": None})
                continue
            d2 = kd.loc[kd["snp"].isin(set(d1["snp"]))].copy()
            tag = f"{exposure.replace(' ', '_')}_{key}"
            try:
                fit = _run_coloc(d1, d2, n_exp, n_kd, s_kd, processed, tag)
            except Exception as exc:  # noqa: BLE001
                fit = {"status": "coloc_failed", "evidence_label": "[U]", "reason": str(exc), "pp_h4": None, "n_overlap": None}
            rows.append(
                {
                    "exposure": exposure,
                    "exposure_id": acc,
                    "outcome": "Kawasaki disease",
                    "outcome_id": "GCST90013537",
                    "lead_snp": lead_snp,
                    "locus_role": locus_role,
                    "chrom": chrom,
                    "pos": pos,
                    "ancestry_note": "KD outcome is European; CRP/LDL exposure files are mixed European+East Asian and are not ancestry-matched",
                    **fit,
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "m1_coloc_and_cross_disease.csv", index=False)
    return out
