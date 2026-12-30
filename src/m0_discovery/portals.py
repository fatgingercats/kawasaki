from __future__ import annotations

import re
from pathlib import Path
from urllib.parse import urlparse

from src.common.http_client import AuditClient, write_json
from src.common.paths import DATA_PROCESSED, DATA_RAW, ROOT


PORTALS = [
    ("bbj_humandbs", "https://humandbs.biosciencedbc.jp/en/"),
    ("bbj_jenger", "http://jenger.riken.jp/en/"),
    ("finngen", "https://www.finngen.fi/en/access_results"),
    ("eqtlgen", "https://www.eqtlgen.org/"),
    ("ukbppp", "https://www.synapse.org/Synapse:syn51364943/wiki/622119"),
    ("ena", "https://www.ebi.ac.uk/ena/browser/home"),
    ("arrayexpress", "https://www.ebi.ac.uk/biostudies/arrayexpress"),
    ("jma", "https://www.jma.go.jp/"),
    ("cds_era5", "https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels"),
    ("stats_nz", "https://www.stats.govt.nz/"),
    ("pmc_hawaii_1996_2006", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3118023/"),
    ("pmc_hawaii_1996_2018", "https://pmc.ncbi.nlm.nih.gov/articles/PMC7260882/"),
    ("pubmed_japan_2017_2018", "https://pubmed.ncbi.nlm.nih.gov/32454114/"),
    ("pubmed_japan_2021_2022", "https://pubmed.ncbi.nlm.nih.gov/40189891/"),
]


def extract_doc_urls() -> list[str]:
    urls = []
    for path in list(ROOT.glob("*.md")) + list((ROOT / "round1").rglob("*.md")) + list((ROOT / "round2").rglob("*.md")):
        text = path.read_text(encoding="utf-8", errors="replace")
        urls.extend(re.findall(r"https?://[^\s)>\]]+", text))
    cleaned = []
    seen = set()
    for url in urls:
        url = url.rstrip(".,;]")
        if url not in seen:
            seen.add(url)
            cleaned.append(url)
    return cleaned


def run_portal_and_literature_audit() -> dict:
    raw_dir = DATA_RAW / "m1_discovery" / "portals"
    client = AuditClient(raw_dir, min_interval=0.25, timeout=45)
    portal_rows = []
    for label, url in PORTALS:
        rec = client.fetch(url, dest_name=f"{label}.bin", allow_statuses=tuple(range(100, 600)))
        portal_rows.append(
            {
                "label": label,
                "url": url,
                "status": rec.get("status"),
                "final_url": rec.get("final_url"),
                "sha256": rec.get("sha256"),
                "bytes": rec.get("bytes"),
                "error": rec.get("error"),
            }
        )

    doc_urls = extract_doc_urls()
    literature_rows = []
    for i, url in enumerate(doc_urls, start=1):
        host = urlparse(url).netloc.replace(":", "_")
        rec = client.fetch(
            url,
            dest_name=f"doc_urls/{i:03d}_{host}.bin",
            allow_statuses=tuple(range(100, 600)),
        )
        literature_rows.append(
            {
                "url": url,
                "status": rec.get("status"),
                "final_url": rec.get("final_url"),
                "sha256": rec.get("sha256"),
                "bytes": rec.get("bytes"),
                "error": rec.get("error"),
            }
        )

    payload = {
        "portals": portal_rows,
        "document_urls": literature_rows,
        "n_document_urls": len(literature_rows),
        "n_document_urls_http_200": sum(1 for row in literature_rows if row.get("status") == 200),
    }
    processed = DATA_PROCESSED / "m1_discovery"
    write_json(processed / "portal_literature_audit.json", payload)
    write_json(raw_dir / "portal_literature_audit.json", payload)
    return payload
