from __future__ import annotations

import json
import os
import re
import time
from pathlib import Path
from typing import Any
from xml.etree import ElementTree as ET

from src.common.config import load_config
from src.common.http_client import AuditClient, write_json
from src.common.paths import DATA_PROCESSED, DATA_RAW, ROOT


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def _ncbi_params(extra: dict[str, Any]) -> dict[str, Any]:
    params = {"retmode": "json", "tool": "kawasaki_causal_discovery", "email": "audit@localhost"}
    key = os.environ.get("NCBI_API_KEY")
    if key:
        params["api_key"] = key
    params.update(extra)
    return params


def _read_json(path: str | None) -> dict:
    if not path:
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def esearch(client: AuditClient, db: str, term: str, dest_prefix: str, retmax: int = 0, retstart: int = 0) -> dict:
    rec = client.fetch(
        f"{EUTILS}/esearch.fcgi",
        dest_name=f"{dest_prefix}.json",
        params=_ncbi_params(
            {"db": db, "term": term, "retmax": retmax, "retstart": retstart, "usehistory": "n"}
        ),
    )
    payload = _read_json(rec.get("raw_path")) if rec.get("raw_path") else {}
    result = payload.get("esearchresult", {})
    rec["count"] = int(result.get("count", 0) or 0)
    rec["idlist"] = result.get("idlist", [])
    rec["query_translation"] = result.get("querytranslation")
    rec["db"] = db
    rec["term"] = term
    return rec


def esummary_batches(client: AuditClient, db: str, ids: list[str], dest_prefix: str, batch_size: int = 100) -> list[dict]:
    summaries = []
    for i in range(0, len(ids), batch_size):
        chunk = ids[i : i + batch_size]
        rec = client.fetch(
            f"{EUTILS}/esummary.fcgi",
            dest_name=f"{dest_prefix}_{i:05d}.json",
            params=_ncbi_params({"db": db, "id": ",".join(chunk)}),
        )
        payload = _read_json(rec.get("raw_path")) if rec.get("raw_path") else {}
        result = payload.get("result", {})
        uids = result.get("uids", [])
        for uid in uids:
            item = result.get(uid, {})
            item["_uid"] = uid
            summaries.append(item)
    return summaries


def collect_ids(client: AuditClient, db: str, term: str, dest_prefix: str, page: int = 200) -> tuple[int, list[str]]:
    first = esearch(client, db, term, f"{dest_prefix}_count", retmax=0)
    count = first["count"]
    ids: list[str] = []
    for start in range(0, count, page):
        page_rec = esearch(
            client,
            db,
            term,
            f"{dest_prefix}_ids_{start:05d}",
            retmax=page,
            retstart=start,
        )
        ids.extend(page_rec.get("idlist") or [])
    # preserve order, drop accidental duplicates
    seen = set()
    ordered = []
    for item in ids:
        if item not in seen:
            seen.add(item)
            ordered.append(item)
    return count, ordered


def extract_mentioned_accessions() -> dict[str, list[str]]:
    texts = []
    for path in ROOT.glob("*.md"):
        texts.append(path.read_text(encoding="utf-8", errors="replace"))
    catalog = ROOT / "round2" / "data" / "kd_public_omics_catalog.csv"
    if catalog.exists():
        texts.append(catalog.read_text(encoding="utf-8", errors="replace"))
    blob = "\n".join(texts)
    return {
        "gse": sorted(set(re.findall(r"\bGSE\d+\b", blob))),
        "gsm": sorted(set(re.findall(r"\bGSM\d+\b", blob))),
        "srp": sorted(set(re.findall(r"\bSRP\d+\b", blob))),
        "prj": sorted(set(re.findall(r"\bPRJ[A-Z]{1,2}\d+\b", blob))),
    }


def verify_gse_accessions(client: AuditClient, accessions: list[str]) -> list[dict]:
    verified = []
    for acc in accessions:
        rec = esearch(client, "gds", f"{acc}[ACCN] AND GSE[ETYP]", f"verify_{acc}", retmax=5)
        summaries = esummary_batches(client, "gds", rec.get("idlist") or [], f"verify_{acc}_summary") if rec.get("idlist") else []
        hit = None
        for item in summaries:
            if str(item.get("accession", "")).upper() == acc.upper():
                hit = item
                break
        verified.append(
            {
                "accession": acc,
                "live_count": rec.get("count", 0),
                "found": hit is not None,
                "title": None if hit is None else hit.get("title"),
                "n_samples": None if hit is None else hit.get("n_samples"),
                "gdstype": None if hit is None else hit.get("gdstype") or hit.get("entrytype"),
                "taxon": None if hit is None else hit.get("taxon"),
                "pdat": None if hit is None else hit.get("pdat"),
                "raw_search": rec.get("raw_path"),
                "sha256": rec.get("sha256"),
                "status": rec.get("status"),
            }
        )
    return verified


def flatten_geo(item: dict) -> dict:
    return {
        "uid": item.get("_uid"),
        "accession": item.get("accession"),
        "title": item.get("title"),
        "gse": item.get("gse"),
        "taxon": item.get("taxon"),
        "n_samples": item.get("n_samples"),
        "gdstype": item.get("gdstype"),
        "entrytype": item.get("entrytype"),
        "ptechtype": item.get("ptechtype"),
        "pdat": item.get("pdat"),
        "suppfile": item.get("suppfile"),
        "ftplink": item.get("ftplink"),
        "pubmedids": ";".join(str(x) for x in (item.get("pubmedids") or [])),
        "summary": item.get("summary"),
    }


def flatten_sra(item: dict) -> dict:
    exp = item.get("expxml") or ""
    runs = item.get("runs") or ""
    title = None
    organism = None
    library_strategy = None
    library_source = None
    library_selection = None
    platform = None
    try:
        if exp:
            root = ET.fromstring(f"<root>{exp}</root>")
            title_el = root.find(".//Title")
            org_el = root.find(".//Organism")
            lib = root.find(".//LIBRARY_DESCRIPTOR")
            plat = root.find(".//PLATFORM")
            title = None if title_el is None else title_el.text
            organism = None if org_el is None else (org_el.get("ScientificName") or org_el.text)
            if lib is not None:
                ls = lib.find("LIBRARY_STRATEGY")
                lso = lib.find("LIBRARY_SOURCE")
                lsel = lib.find("LIBRARY_SELECTION")
                library_strategy = None if ls is None else ls.text
                library_source = None if lso is None else lso.text
                library_selection = None if lsel is None else lsel.text
            if plat is not None and len(plat):
                platform = plat[0].tag
    except ET.ParseError:
        pass
    run_acc = ";".join(re.findall(r'acc="(SRR\d+|ERR\d+|DRR\d+)"', runs))
    return {
        "uid": item.get("_uid"),
        "title": title,
        "organism": organism,
        "library_strategy": library_strategy,
        "library_source": library_source,
        "library_selection": library_selection,
        "platform": platform,
        "runs": run_acc,
        "createdate": item.get("createdate"),
        "updatedate": item.get("updatedate"),
    }


def run_ncbi_discovery() -> dict:
    config = load_config()
    interval = 0.12 if os.environ.get("NCBI_API_KEY") else float(
        config["rate_limits"]["ncbi_seconds_between_calls_without_key"]
    )
    raw_dir = DATA_RAW / "m1_discovery" / "ncbi"
    client = AuditClient(raw_dir, min_interval=interval, timeout=int(config["rate_limits"]["request_timeout_seconds"]))
    queries = config["discovery_queries"]["ncbi"]

    geo_kd_count, geo_kd_ids = collect_ids(client, "gds", queries["geo_kd"], "geo_kd")
    geo_misc_count, geo_misc_ids = collect_ids(client, "gds", queries["geo_misc"], "geo_misc")
    sra_kd_count, sra_kd_ids = collect_ids(client, "sra", queries["sra_kd"], "sra_kd")
    sra_misc_count, sra_misc_ids = collect_ids(client, "sra", queries["sra_misc"], "sra_misc")
    pubmed = esearch(client, "pubmed", queries["pubmed_kd_gwas"], "pubmed_kd_gwas_count", retmax=0)

    geo_kd = [flatten_geo(x) for x in esummary_batches(client, "gds", geo_kd_ids, "geo_kd_summary")]
    geo_misc = [flatten_geo(x) for x in esummary_batches(client, "gds", geo_misc_ids, "geo_misc_summary")]
    sra_kd = [flatten_sra(x) for x in esummary_batches(client, "sra", sra_kd_ids, "sra_kd_summary")]
    sra_misc = [flatten_sra(x) for x in esummary_batches(client, "sra", sra_misc_ids, "sra_misc_summary")]

    mentioned = extract_mentioned_accessions()
    verified_gse = verify_gse_accessions(client, mentioned["gse"])

    processed = DATA_PROCESSED / "m1_discovery"
    processed.mkdir(parents=True, exist_ok=True)
    outputs = {
        "geo_kd": geo_kd,
        "geo_misc": geo_misc,
        "sra_kd": sra_kd,
        "sra_misc": sra_misc,
        "mentioned_accessions": mentioned,
        "verified_gse": verified_gse,
        "counts": {
            "geo_kd": geo_kd_count,
            "geo_misc": geo_misc_count,
            "sra_kd": sra_kd_count,
            "sra_misc": sra_misc_count,
            "pubmed_kd_gwas": pubmed.get("count"),
        },
        "pubmed_raw": pubmed.get("raw_path"),
        "pubmed_sha256": pubmed.get("sha256"),
        "pubmed_status": pubmed.get("status"),
    }
    write_json(processed / "ncbi_inventory.json", outputs)
    write_json(raw_dir / "ncbi_inventory.json", outputs)
    time.sleep(0)
    return outputs
