from __future__ import annotations

import csv
from datetime import datetime, timezone
from pathlib import Path

from src.common.paths import DATA_PROCESSED, REGISTRY_PATH, TABLES


REGISTRY_FIELDS = [
    "source_id",
    "module",
    "source_name",
    "query_or_endpoint",
    "url",
    "http_status",
    "access_status",
    "auth_required",
    "retrieved_at_utc",
    "raw_response_path",
    "sha256",
    "n_records",
    "format",
    "evidence_label",
    "notes",
]


def _row(**kwargs) -> dict:
    base = {field: "" for field in REGISTRY_FIELDS}
    base.update(kwargs)
    return base


def build_registry(results: dict) -> list[dict]:
    now = datetime.now(timezone.utc).isoformat()
    rows: list[dict] = []

    env = results["env"]
    for probe in env.get("network", []):
        status = probe.get("status")
        access = "reachable" if status and int(status) < 400 else "blocked_or_error"
        if probe.get("probe") == "opengwas_gwasinfo" and status == 401:
            access = "blocked_auth"
        if probe.get("probe") == "gwas_catalog_v1_legacy" and status == 410:
            access = "legacy_retired"
        if probe.get("probe") == "estat_api_empty_appid":
            access = "blocked_auth"
        rows.append(
            _row(
                source_id=f"m0_net_{probe.get('probe')}",
                module="M0",
                source_name=probe.get("probe"),
                query_or_endpoint="network_probe",
                url=probe.get("url"),
                http_status=status,
                access_status=access,
                auth_required="yes" if access == "blocked_auth" else "no",
                retrieved_at_utc=probe.get("retrieved_at_utc") or now,
                raw_response_path=probe.get("raw_path") or "",
                sha256=probe.get("sha256") or "",
                n_records="",
                format=probe.get("content_type") or "",
                evidence_label="[O]",
                notes=probe.get("error") or "",
            )
        )

    ncbi = results["ncbi"]
    counts = ncbi.get("counts", {})
    rows.append(
        _row(
            source_id="ncbi_geo_kd",
            module="M3",
            source_name="NCBI GEO DataSets",
            query_or_endpoint="geo_kd",
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds",
            http_status=200,
            access_status="api_ok",
            auth_required="optional_api_key",
            retrieved_at_utc=now,
            n_records=counts.get("geo_kd"),
            format="json",
            evidence_label="[O]",
            notes="Live GSE series count for Kawasaki / MCLS query",
        )
    )
    rows.append(
        _row(
            source_id="ncbi_geo_misc",
            module="M3",
            source_name="NCBI GEO DataSets",
            query_or_endpoint="geo_misc",
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds",
            http_status=200,
            access_status="api_ok",
            auth_required="optional_api_key",
            retrieved_at_utc=now,
            n_records=counts.get("geo_misc"),
            format="json",
            evidence_label="[O]",
            notes="Live GSE series count for MIS-C query",
        )
    )
    rows.append(
        _row(
            source_id="ncbi_sra_kd",
            module="M3",
            source_name="NCBI SRA",
            query_or_endpoint="sra_kd",
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra",
            http_status=200,
            access_status="metadata_ok_fastq_not_downloaded",
            auth_required="optional_api_key",
            retrieved_at_utc=now,
            n_records=counts.get("sra_kd"),
            format="json",
            evidence_label="[O]",
            notes="SRA metadata only; FASTQ download deferred",
        )
    )
    rows.append(
        _row(
            source_id="ncbi_sra_misc",
            module="M3",
            source_name="NCBI SRA",
            query_or_endpoint="sra_misc",
            url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra",
            http_status=200,
            access_status="metadata_ok_fastq_not_downloaded",
            auth_required="optional_api_key",
            retrieved_at_utc=now,
            n_records=counts.get("sra_misc"),
            format="json",
            evidence_label="[O]",
            notes="SRA metadata only; FASTQ download deferred",
        )
    )
    for item in ncbi.get("verified_gse", []):
        rows.append(
            _row(
                source_id=f"verify_{item['accession']}",
                module="M3",
                source_name="NCBI GEO accession verification",
                query_or_endpoint=item["accession"],
                url=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={item['accession']}",
                http_status=item.get("status"),
                access_status="verified_live" if item.get("found") else "mentioned_but_not_found",
                auth_required="no",
                retrieved_at_utc=now,
                raw_response_path=item.get("raw_search") or "",
                sha256=item.get("sha256") or "",
                n_records=item.get("n_samples") or item.get("live_count"),
                format="json",
                evidence_label="[O]" if item.get("found") else "[U]",
                notes=item.get("title") or "Accession mentioned in local documents; live NCBI lookup recorded",
            )
        )

    gwas = results["gwas_catalog"]
    rows.append(
        _row(
            source_id="gwas_catalog_v1_legacy",
            module="M1",
            source_name="GWAS Catalog REST v1",
            query_or_endpoint="/gwas/rest/api",
            url="https://www.ebi.ac.uk/gwas/rest/api",
            http_status=gwas.get("legacy_v1", {}).get("status"),
            access_status="legacy_retired",
            auth_required="no",
            retrieved_at_utc=now,
            raw_response_path=gwas.get("legacy_v1", {}).get("raw_path") or "",
            sha256=gwas.get("legacy_v1", {}).get("sha256") or "",
            format="json_or_html",
            evidence_label="[O]",
            notes="Legacy endpoint probed and retained as raw response",
        )
    )
    for label, inv in gwas.get("inventories", {}).items():
        rows.append(
            _row(
                source_id=f"gwas_catalog_{label}",
                module="M1",
                source_name="GWAS Catalog REST v2",
                query_or_endpoint=str(inv.get("params")),
                url="https://www.ebi.ac.uk/gwas/rest/api/v2/studies",
                http_status=200,
                access_status="api_ok",
                auth_required="no",
                retrieved_at_utc=now,
                n_records=inv.get("n_studies"),
                format="json",
                evidence_label="[O]",
                notes=f"full_summary_stats={len(inv.get('full_summary_stats_available') or [])}",
            )
        )

    opengwas = results["opengwas"]
    ginfo = opengwas.get("gwasinfo", {})
    rows.append(
        _row(
            source_id="opengwas_gwasinfo",
            module="M1",
            source_name="OpenGWAS",
            query_or_endpoint="/api/gwasinfo",
            url="https://api.opengwas.io/api/gwasinfo",
            http_status=ginfo.get("http_status"),
            access_status="api_ok" if ginfo.get("http_status") == 200 else "blocked_auth",
            auth_required="yes",
            retrieved_at_utc=now,
            raw_response_path=ginfo.get("raw_path") or "",
            sha256=ginfo.get("sha256") or "",
            n_records=opengwas.get("n_datasets") if opengwas.get("n_datasets") is not None else "",
            format="json",
            evidence_label="[O]" if ginfo.get("http_status") == 200 else "[U]",
            notes="JWT required since 2024-05-01; KD matches recorded only after authenticated retrieval",
        )
    )

    idwr = results["idwr"]
    rows.append(
        _row(
            source_id="jihs_idwr_weekly",
            module="M2",
            source_name="JIHS IDWR weekly surveillance",
            query_or_endpoint="provisional year/week CSV",
            url="https://id-info.jihs.go.jp/surveillance/idwr/index.html",
            http_status=idwr.get("pages", {}).get("idwr_index", {}).get("status"),
            access_status="http_ok" if idwr.get("n_sample_csv_ok") else "partial",
            auth_required="no",
            retrieved_at_utc=now,
            n_records=idwr.get("n_sample_csv_ok"),
            format="csv_cp932",
            evidence_label="[O]",
            notes=(
                "Kawasaki found in sampled IDWR CSVs"
                if idwr.get("kawasaki_found_in_sampled_idwr_csv")
                else "Sampled IDWR CSVs did not contain Kawasaki; pathogen panel is available"
            ),
        )
    )

    estat = results["estat"]
    rows.append(
        _row(
            source_id="estat_api",
            module="M2_M4",
            source_name="e-Stat API",
            query_or_endpoint="getStatsList",
            url="https://api.e-stat.go.jp/rest/3.0/app/json/getStatsList",
            http_status=estat.get("api", {}).get("http_status"),
            access_status="api_ok" if estat.get("api", {}).get("estat_result_status") in (0, "0") else "blocked_auth",
            auth_required="yes",
            retrieved_at_utc=now,
            raw_response_path=estat.get("api", {}).get("raw_path") or "",
            sha256=estat.get("api", {}).get("sha256") or "",
            format="json",
            evidence_label="[O]",
            notes="Application ID required for official API",
        )
    )
    rows.append(
        _row(
            source_id="estat_portal_files",
            module="M2_M4",
            source_name="e-Stat portal",
            query_or_endpoint="population / vital statistics pages",
            url="https://www.e-stat.go.jp/",
            http_status=estat.get("pages", {}).get("portal", {}).get("status"),
            access_status="portal_ok",
            auth_required="no_for_portal",
            retrieved_at_utc=now,
            n_records=estat.get("n_population_page_file_links"),
            format="html",
            evidence_label="[O]",
            notes="Portal reachable; table-level file harvest continues after app ID or manual file IDs",
        )
    )

    jichi = results["jichi"]
    rows.append(
        _row(
            source_id="jichi_kd_national_survey",
            module="M2_M4",
            source_name="Jichi Medical University nationwide KD survey",
            query_or_endpoint="public PDF reports",
            url="https://www.jichi.ac.jp/dph/research/kawasaki/",
            http_status=jichi.get("index_status"),
            access_status="pdf_ok" if jichi.get("n_ok") else "partial",
            auth_required="no",
            retrieved_at_utc=now,
            sha256=jichi.get("index_sha256") or "",
            n_records=jichi.get("n_ok"),
            format="pdf",
            evidence_label="[O]",
            notes="Biennial national survey reports; weekly prefecture series not provided as CSV",
        )
    )

    portals = results["portals"]
    for item in portals.get("portals", []):
        status = item.get("status")
        rows.append(
            _row(
                source_id=f"portal_{item['label']}",
                module="M1_M2_M4",
                source_name=item["label"],
                query_or_endpoint="portal_probe",
                url=item["url"],
                http_status=status,
                access_status="reachable" if status and int(status) < 400 else "blocked_or_error",
                auth_required="unknown",
                retrieved_at_utc=now,
                sha256=item.get("sha256") or "",
                format="",
                evidence_label="[O]" if status == 200 else "[U]",
                notes=item.get("error") or "",
            )
        )
    rows.append(
        _row(
            source_id="round_docs_url_audit",
            module="M1_M4",
            source_name="URLs extracted from local round documents",
            query_or_endpoint="live HTTP audit",
            url="",
            http_status="",
            access_status="audited",
            auth_required="mixed",
            retrieved_at_utc=now,
            n_records=portals.get("n_document_urls"),
            format="mixed",
            evidence_label="[O]",
            notes=f"HTTP 200 count={portals.get('n_document_urls_http_200')}",
        )
    )
    return rows


def write_registry(rows: list[dict]) -> Path:
    REGISTRY_PATH.parent.mkdir(parents=True, exist_ok=True)
    with REGISTRY_PATH.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=REGISTRY_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    table_copy = TABLES / "m1_data_sources_registry.csv"
    table_copy.write_text(REGISTRY_PATH.read_text(encoding="utf-8"), encoding="utf-8")
    return REGISTRY_PATH


def write_inventory_tables(results: dict) -> None:
    import pandas as pd

    processed = DATA_PROCESSED / "m1_discovery"
    TABLES.mkdir(parents=True, exist_ok=True)
    ncbi = results["ncbi"]
    pd.DataFrame(ncbi.get("geo_kd") or []).to_csv(TABLES / "m1_geo_kd_inventory.csv", index=False)
    pd.DataFrame(ncbi.get("geo_misc") or []).to_csv(TABLES / "m1_geo_misc_inventory.csv", index=False)
    pd.DataFrame(ncbi.get("sra_kd") or []).to_csv(TABLES / "m1_sra_kd_inventory.csv", index=False)
    pd.DataFrame(ncbi.get("sra_misc") or []).to_csv(TABLES / "m1_sra_misc_inventory.csv", index=False)
    pd.DataFrame(ncbi.get("verified_gse") or []).to_csv(TABLES / "m1_mentioned_gse_verification.csv", index=False)
    pd.DataFrame(results["gwas_catalog"].get("rows") or []).to_csv(TABLES / "m1_gwas_catalog_inventory.csv", index=False)
    pd.DataFrame(results["idwr"].get("sample_csvs") or []).to_csv(TABLES / "m1_idwr_sample_csv_audit.csv", index=False)
    pd.DataFrame(results["jichi"].get("files") or []).to_csv(TABLES / "m1_jichi_survey_files.csv", index=False)
    pd.DataFrame(results["portals"].get("document_urls") or []).to_csv(TABLES / "m1_document_url_audit.csv", index=False)
    pd.DataFrame(results["opengwas"].get("kd_matches") or []).to_csv(TABLES / "m1_opengwas_kd_matches.csv", index=False)
    _ = processed
