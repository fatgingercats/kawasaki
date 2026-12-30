from __future__ import annotations

import csv
import io
import json
import re
from pathlib import Path
from urllib.parse import urljoin

from bs4 import BeautifulSoup

from src.common.config import load_config
from src.common.http_client import AuditClient, write_json
from src.common.paths import DATA_PROCESSED, DATA_RAW


def _decode_csv(raw: bytes) -> str:
    for enc in ("cp932", "shift_jis", "utf-8"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("cp932", errors="replace")


def _parse_diseases(text: str) -> list[str]:
    rows = list(csv.reader(text.splitlines()))
    diseases = []
    if len(rows) >= 3:
        for cell in rows[2]:
            name = (cell or "").strip()
            if name:
                diseases.append(name)
    return diseases


def run_idwr_discovery() -> dict:
    config = load_config()
    base = config["discovery_queries"]["jihs_idwr_base"]
    raw_dir = DATA_RAW / "m1_discovery" / "idwr"
    client = AuditClient(raw_dir, min_interval=0.25, timeout=int(config["rate_limits"]["request_timeout_seconds"]))

    pages = {}
    for label, url in {
        "jihs_home": "https://id-info.jihs.go.jp/",
        "idwr_index": f"{base}/index.html",
        "niid_legacy": "https://www.niid.go.jp/niid/ja/idwr.html",
        "idsc_legacy": "https://idsc.niid.go.jp/idwr/index.html",
        "search": f"{base}/provisional/search.html",
    }.items():
        pages[label] = client.fetch(url, dest_name=f"{label}.html", allow_statuses=tuple(range(100, 600)))

    years = {}
    sample_csvs = []
    kd_hits = []
    for year in range(2015, 2027):
        url = f"{base}/provisional/{year}/index.html"
        rec = client.fetch(url, dest_name=f"year_{year}.html", allow_statuses=tuple(range(100, 600)))
        weeks = []
        if rec.get("status") == 200 and rec.get("raw_path"):
            html = Path(rec["raw_path"]).read_text(encoding="utf-8", errors="replace")
            soup = BeautifulSoup(html, "lxml")
            for a in soup.find_all("a", href=True):
                href = a["href"]
                text = a.get_text(" ", strip=True)
                if re.search(rf"{year}/\d+", href) or "週" in text:
                    weeks.append({"text": text, "href": urljoin(url, href)})
        years[str(year)] = {
            "url": url,
            "status": rec.get("status"),
            "sha256": rec.get("sha256"),
            "raw_path": rec.get("raw_path"),
            "n_week_links": len(weeks),
            "week_links_sample": weeks[:3],
        }

        # Probe one mid-year week page when the year index exists.
        if rec.get("status") == 200:
            week_url = f"{base}/provisional/{year}/20/index.html"
            week_rec = client.fetch(
                week_url, dest_name=f"year_{year}_week20.html", allow_statuses=tuple(range(100, 600))
            )
            if week_rec.get("status") != 200:
                week_url = f"{base}/provisional/{year}/1/index.html"
                week_rec = client.fetch(
                    week_url, dest_name=f"year_{year}_week01.html", allow_statuses=tuple(range(100, 600))
                )
            csv_links = []
            if week_rec.get("status") == 200 and week_rec.get("raw_path"):
                html = Path(week_rec["raw_path"]).read_text(encoding="utf-8", errors="replace")
                soup = BeautifulSoup(html, "lxml")
                for a in soup.find_all("a", href=True):
                    href = a["href"]
                    if href.lower().endswith(".csv"):
                        csv_links.append(urljoin(week_url, href))
            year_sample = {"year": year, "week_url": week_url, "week_status": week_rec.get("status"), "csv_links": csv_links}
            for csv_url in csv_links:
                name = csv_url.rstrip("/").split("/")[-1]
                csv_rec = client.fetch(
                    csv_url,
                    dest_name=f"csv_{year}_{name}",
                    allow_statuses=tuple(range(100, 600)),
                )
                diseases = []
                has_kd = False
                parse_error = None
                if csv_rec.get("status") == 200 and csv_rec.get("raw_path"):
                    text = _decode_csv(Path(csv_rec["raw_path"]).read_bytes())
                    try:
                        diseases = _parse_diseases(text)
                    except csv.Error as exc:
                        parse_error = str(exc)
                    has_kd = ("川崎" in text) or ("Kawasaki" in text)
                    if has_kd:
                        kd_hits.append({"year": year, "csv": csv_url})
                sample_csvs.append(
                    {
                        "year": year,
                        "url": csv_url,
                        "status": csv_rec.get("status"),
                        "sha256": csv_rec.get("sha256"),
                        "bytes": csv_rec.get("bytes"),
                        "diseases": diseases,
                        "contains_kawasaki": has_kd,
                        "parse_error": parse_error,
                    }
                )
            years[str(year)]["sample_week"] = year_sample

    payload = {
        "pages": {k: {"status": v.get("status"), "final_url": v.get("final_url"), "sha256": v.get("sha256")} for k, v in pages.items()},
        "years": years,
        "sample_csvs": sample_csvs,
        "kawasaki_found_in_sampled_idwr_csv": bool(kd_hits),
        "kawasaki_hits": kd_hits,
        "n_sample_csv_ok": sum(1 for row in sample_csvs if row.get("status") == 200),
    }
    processed = DATA_PROCESSED / "m1_discovery"
    write_json(processed / "idwr_inventory.json", payload)
    write_json(raw_dir / "idwr_inventory.json", payload)
    return payload
