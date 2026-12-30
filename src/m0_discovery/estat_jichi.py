from __future__ import annotations

import json
import os
import re
from pathlib import Path
from urllib.parse import urljoin

from bs4 import BeautifulSoup

from src.common.config import load_config
from src.common.http_client import AuditClient, write_json
from src.common.paths import DATA_PROCESSED, DATA_RAW


def run_estat_discovery() -> dict:
    config = load_config()
    raw_dir = DATA_RAW / "m1_discovery" / "estat"
    client = AuditClient(raw_dir, min_interval=0.3, timeout=int(config["rate_limits"]["request_timeout_seconds"]))
    app_id = os.environ.get("ESTAT_APP_ID", "")
    api_base = config["discovery_queries"]["estat_api_base"]
    api = client.fetch(
        f"{api_base}/getStatsList",
        dest_name="api_getStatsList.json",
        params={"appId": app_id, "statsCode": "00200524", "limit": 5},
        allow_statuses=tuple(range(100, 600)),
    )
    pages = {}
    for label, url in {
        "portal": "https://www.e-stat.go.jp/",
        "api_docs": "https://www.e-stat.go.jp/api/",
        "population_estimates": "https://www.e-stat.go.jp/stat-search?page=1&toukei=00200524",
        "vital_stats": "https://www.e-stat.go.jp/stat-search?page=1&toukei=00450011",
        "census": "https://www.e-stat.go.jp/stat-search?page=1&toukei=00200521",
    }.items():
        pages[label] = client.fetch(url, dest_name=f"{label}.html", allow_statuses=tuple(range(100, 600)))

    file_links = []
    pop_page = pages["population_estimates"]
    if pop_page.get("raw_path"):
        html = Path(pop_page["raw_path"]).read_text(encoding="utf-8", errors="replace")
        soup = BeautifulSoup(html, "lxml")
        for a in soup.find_all("a", href=True):
            href = a["href"]
            text = a.get_text(" ", strip=True)
            if any(token in href.lower() for token in ["file-download", "stat-search/files", "csv", "excel"]) or "ダウンロード" in text:
                file_links.append({"text": text, "href": urljoin(pop_page.get("final_url") or pop_page["url"], href)})

    api_payload = {}
    if api.get("raw_path"):
        try:
            api_payload = json.loads(Path(api["raw_path"]).read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            api_payload = {"parse_error": True}

    result_status = None
    if isinstance(api_payload, dict):
        result_status = (
            api_payload.get("GET_STATS_LIST", {}).get("RESULT", {}).get("STATUS")
            if "GET_STATS_LIST" in api_payload
            else None
        )

    payload = {
        "app_id_present": bool(app_id),
        "api": {
            "http_status": api.get("status"),
            "estat_result_status": result_status,
            "raw_path": api.get("raw_path"),
            "sha256": api.get("sha256"),
        },
        "pages": {k: {"status": v.get("status"), "sha256": v.get("sha256"), "final_url": v.get("final_url")} for k, v in pages.items()},
        "population_page_file_links_sample": file_links[:30],
        "n_population_page_file_links": len(file_links),
    }
    processed = DATA_PROCESSED / "m1_discovery"
    write_json(processed / "estat_inventory.json", payload)
    write_json(raw_dir / "estat_inventory.json", payload)
    return payload


def run_jichi_discovery() -> dict:
    config = load_config()
    raw_dir = DATA_RAW / "m1_discovery" / "jichi"
    client = AuditClient(raw_dir, min_interval=0.25, timeout=int(config["rate_limits"]["request_timeout_seconds"]))
    page_url = config["discovery_queries"]["jichi_kd_survey"]
    page = client.fetch(page_url, dest_name="kawasaki_survey_index.html", allow_statuses=tuple(range(100, 600)))
    pdfs = []
    if page.get("raw_path"):
        html = Path(page["raw_path"]).read_text(encoding="utf-8", errors="replace")
        soup = BeautifulSoup(html, "lxml")
        seen = set()
        for a in soup.find_all("a", href=True):
            href = urljoin(page.get("final_url") or page_url, a["href"])
            text = a.get_text(" ", strip=True)
            if href.lower().endswith(".pdf") or href.lower().endswith(".zip"):
                if href in seen:
                    continue
                seen.add(href)
                pdfs.append({"text": text, "url": href})

    probed = []
    for item in pdfs:
        rec = client.fetch(
            item["url"],
            dest_name="files/" + re.sub(r"[^A-Za-z0-9._-]+", "_", item["url"].split("/")[-1]),
            allow_statuses=tuple(range(100, 600)),
        )
        probed.append(
            {
                "text": item["text"],
                "url": item["url"],
                "status": rec.get("status"),
                "bytes": rec.get("bytes"),
                "sha256": rec.get("sha256"),
                "content_type": rec.get("content_type"),
                "raw_path": rec.get("raw_path"),
            }
        )

    payload = {
        "index_status": page.get("status"),
        "index_sha256": page.get("sha256"),
        "n_files": len(probed),
        "n_ok": sum(1 for row in probed if row.get("status") == 200),
        "files": probed,
        "note": "National KD survey reports are PDF tables, not a weekly prefecture API.",
    }
    processed = DATA_PROCESSED / "m1_discovery"
    write_json(processed / "jichi_inventory.json", payload)
    write_json(raw_dir / "jichi_inventory.json", payload)
    return payload
