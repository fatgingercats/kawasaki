from __future__ import annotations

import csv
from pathlib import Path

from src.common.paths import OUTPUTS, TABLES


FIELDS = [
    "module",
    "data_need",
    "source_id",
    "access_mode",
    "status",
    "time_or_data_resolution",
    "ready_for_next_milestone",
    "blocking_issue",
    "evidence_label",
    "notes",
]


def build_feasibility(results: dict) -> list[dict]:
    gwas = results["gwas_catalog"]["inventories"]
    kd_catalog = gwas.get("kd_disease_trait", {})
    kd_full = kd_catalog.get("full_summary_stats_available") or []
    opengwas = results["opengwas"]
    ncbi = results["ncbi"]
    idwr = results["idwr"]
    estat = results["estat"]
    jichi = results["jichi"]
    env = results["env"]

    geo_kd_n = ncbi.get("counts", {}).get("geo_kd") or 0
    geo_misc_n = ncbi.get("counts", {}).get("geo_misc") or 0
    sra_kd_n = ncbi.get("counts", {}).get("sra_kd") or 0

    r_pkgs = env.get("r", {}).get("packages", {})
    missing_r = [k for k, v in r_pkgs.items() if k != "_rscript" and v == "MISSING"]

    rows = [
        {
            "module": "M1",
            "data_need": "KD GWAS study metadata",
            "source_id": "gwas_catalog_kd_disease_trait",
            "access_mode": "GWAS Catalog REST v2",
            "status": "direct_api" if kd_catalog.get("n_studies") else "empty_live_query",
            "time_or_data_resolution": "study-level metadata",
            "ready_for_next_milestone": "yes_for_inventory",
            "blocking_issue": "",
            "evidence_label": "[O]",
            "notes": f"n_studies={kd_catalog.get('n_studies')}; full_summary_stats={len(kd_full)}",
        },
        {
            "module": "M1",
            "data_need": "KD GWAS full summary statistics for MR",
            "source_id": "gwas_catalog_or_opengwas",
            "access_mode": "catalog flag + OpenGWAS/FTP",
            "status": "partial",
            "time_or_data_resolution": "genome-wide summary stats",
            "ready_for_next_milestone": "partial",
            "blocking_issue": (
                "OpenGWAS JWT missing"
                if not opengwas.get("jwt_present")
                else "confirm downloadable files for each ancestry-specific KD GWAS"
            ),
            "evidence_label": "[O]",
            "notes": f"catalog_full_ss={kd_full}; opengwas_http={opengwas.get('gwasinfo', {}).get('http_status')}",
        },
        {
            "module": "M1",
            "data_need": "exposure GWAS / pQTL / eQTL inventory",
            "source_id": "gwas_catalog_exposure_traits",
            "access_mode": "GWAS Catalog REST v2",
            "status": "direct_api_for_catalog_traits",
            "time_or_data_resolution": "study-level metadata",
            "ready_for_next_milestone": "yes_for_inventory",
            "blocking_issue": "UKB-PPP/eQTLGen file access still portal-specific",
            "evidence_label": "[O]",
            "notes": "Catalog trait searches executed live; molecular QTL portals probed separately",
        },
        {
            "module": "M1",
            "data_need": "R MR packages",
            "source_id": "local_r",
            "access_mode": "local environment",
            "status": "tools_missing" if missing_r else "ready",
            "time_or_data_resolution": "n/a",
            "ready_for_next_milestone": "no_until_packages_installed",
            "blocking_issue": ",".join(missing_r),
            "evidence_label": "[O]",
            "notes": "Milestone 2 needs TwoSampleMR/coloc or a documented Python equivalent",
        },
        {
            "module": "M2",
            "data_need": "Japan weekly pathogen panel",
            "source_id": "jihs_idwr_weekly",
            "access_mode": "JIHS HTTP CSV",
            "status": "direct_http" if idwr.get("n_sample_csv_ok") else "unavailable",
            "time_or_data_resolution": "week x prefecture x disease",
            "ready_for_next_milestone": "yes_for_pathogen_exposures",
            "blocking_issue": "",
            "evidence_label": "[O]",
            "notes": f"sampled_csv_ok={idwr.get('n_sample_csv_ok')}",
        },
        {
            "module": "M2",
            "data_need": "Japan weekly prefecture KD outcome",
            "source_id": "jihs_idwr_or_jichi",
            "access_mode": "IDWR CSV + Jichi PDF survey",
            "status": "not_in_idwr_sample" if not idwr.get("kawasaki_found_in_sampled_idwr_csv") else "present_in_idwr",
            "time_or_data_resolution": "survey PDFs are biennial/annual/monthly aggregates, not a public weekly CSV",
            "ready_for_next_milestone": "no_for_weekly_kd_panel",
            "blocking_issue": "public weekly prefecture KD series not identified in sampled official IDWR files",
            "evidence_label": "[O]",
            "notes": f"jichi_pdfs_ok={jichi.get('n_ok')}; weekly lag 0-8 cannot start until a KD outcome series is locked",
        },
        {
            "module": "M2",
            "data_need": "prefecture child population denominators",
            "source_id": "estat",
            "access_mode": "e-Stat API or portal files",
            "status": "portal_ok_api_blocked" if estat.get("api", {}).get("estat_result_status") not in (0, "0") else "api_ok",
            "time_or_data_resolution": "depends on harvested table",
            "ready_for_next_milestone": "partial",
            "blocking_issue": "" if estat.get("app_id_present") else "ESTAT_APP_ID missing",
            "evidence_label": "[O]",
            "notes": "Portal reachable; official API needs application ID",
        },
        {
            "module": "M3",
            "data_need": "KD GEO series metadata",
            "source_id": "ncbi_geo_kd",
            "access_mode": "NCBI E-utilities",
            "status": "direct_api" if geo_kd_n else "empty_live_query",
            "time_or_data_resolution": "series metadata",
            "ready_for_next_milestone": "yes_for_metadata_audit",
            "blocking_issue": "",
            "evidence_label": "[O]",
            "notes": f"live_gse_count={geo_kd_n}",
        },
        {
            "module": "M3",
            "data_need": "MIS-C GEO series metadata",
            "source_id": "ncbi_geo_misc",
            "access_mode": "NCBI E-utilities",
            "status": "direct_api" if geo_misc_n else "empty_live_query",
            "time_or_data_resolution": "series metadata",
            "ready_for_next_milestone": "yes_for_metadata_audit",
            "blocking_issue": "query may include non-MIS-C hits; Milestone 3A must curate",
            "evidence_label": "[O]",
            "notes": f"live_gse_count={geo_misc_n}",
        },
        {
            "module": "M3",
            "data_need": "raw FASTQ pathogen scan",
            "source_id": "ncbi_sra_kd",
            "access_mode": "SRA metadata now; FASTQ later",
            "status": "metadata_only",
            "time_or_data_resolution": "run-level metadata",
            "ready_for_next_milestone": "no_fastq_deferred",
            "blocking_issue": "sra-tools/kraken2/STAR missing; large FASTQ download out of scope for M1",
            "evidence_label": "[O]",
            "notes": f"live_sra_count={sra_kd_n}; disk audit recorded in M0",
        },
        {
            "module": "M4",
            "data_need": "Japan long-run KD survey tables",
            "source_id": "jichi_kd_national_survey",
            "access_mode": "public PDF",
            "status": "direct_http_pdf" if jichi.get("n_ok") else "unavailable",
            "time_or_data_resolution": "biennial reports with annual/monthly figures and prefecture tables",
            "ready_for_next_milestone": "yes_for_pdf_extraction_with_audit",
            "blocking_issue": "numeric extraction must preserve table provenance; figure-only series stay empty",
            "evidence_label": "[O]",
            "notes": f"downloaded_ok={jichi.get('n_ok')}",
        },
        {
            "module": "M4",
            "data_need": "Japan births / parity / maternal age",
            "source_id": "estat_vital",
            "access_mode": "e-Stat portal/API",
            "status": "portal_ok",
            "time_or_data_resolution": "annual vital statistics if tables harvested",
            "ready_for_next_milestone": "partial",
            "blocking_issue": "" if estat.get("app_id_present") else "ESTAT_APP_ID missing for automated table pull",
            "evidence_label": "[O]",
            "notes": "Do not reconstruct denominators from secondary reviews",
        },
        {
            "module": "M4",
            "data_need": "Round-1 Hawaii / NZ / US / Japan comparison tables",
            "source_id": "local_round1",
            "access_mode": "existing repo tables + live URL audit",
            "status": "local_tables_present",
            "time_or_data_resolution": "published study tables",
            "ready_for_next_milestone": "yes_as_prior_observations_with_reverification",
            "blocking_issue": "",
            "evidence_label": "[O]",
            "notes": "Prior CSVs remain historical observations; M1 re-audits source URLs rather than copying numbers forward as new results",
        },
    ]
    return rows


def write_feasibility(rows: list[dict]) -> Path:
    TABLES.mkdir(parents=True, exist_ok=True)
    path = TABLES / "m1_module_feasibility.csv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    report = OUTPUTS / "m0_m1_handoff.md"
    lines = [
        "# Milestone 0–1 handoff",
        "",
        "This file records accessibility only. It does not claim causal findings.",
        "",
        "| module | data need | status | ready | blocking issue |",
        "|---|---|---|---|---|",
    ]
    for row in rows:
        lines.append(
            f"| {row['module']} | {row['data_need']} | {row['status']} | {row['ready_for_next_milestone']} | {row['blocking_issue']} |"
        )
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path
