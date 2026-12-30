from __future__ import annotations

import json
from pathlib import Path
from urllib.parse import quote

from src.common.config import load_config
from src.common.http_client import AuditClient, write_json
from src.common.paths import DATA_PROCESSED, DATA_RAW


def _read_json(path: str | None) -> dict:
    if not path:
        return {}
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return {}


def paginate_studies(client: AuditClient, base: str, params: dict, dest_prefix: str) -> list[dict]:
    studies: list[dict] = []
    page = 0
    while True:
        query = "&".join(f"{k}={quote(str(v))}" for k, v in {**params, "page": page, "size": 50}.items())
        rec = client.fetch(f"{base}/studies?{query}", dest_name=f"{dest_prefix}_p{page:03d}.json")
        payload = _read_json(rec.get("raw_path"))
        batch = payload.get("_embedded", {}).get("studies", [])
        studies.extend(batch)
        page_info = payload.get("page") or {}
        total_pages = int(page_info.get("totalPages") or 0)
        page += 1
        if page >= total_pages or not batch:
            break
    return studies


def flatten_study(item: dict, query_label: str) -> dict:
    efo = item.get("efo_traits") or []
    efo_labels = []
    if isinstance(efo, list):
        for trait in efo:
            if isinstance(trait, dict):
                efo_labels.append(trait.get("efo_trait") or trait.get("trait") or "")
            else:
                efo_labels.append(str(trait))
    return {
        "query_label": query_label,
        "accession_id": item.get("accession_id"),
        "disease_trait": item.get("disease_trait"),
        "pubmed_id": item.get("pubmed_id"),
        "initial_sample_size": item.get("initial_sample_size"),
        "replication_sample_size": item.get("replication_sample_size"),
        "snp_count": item.get("snp_count"),
        "full_summary_stats_available": item.get("full_summary_stats_available"),
        "cohort": item.get("cohort"),
        "efo_traits": "; ".join(x for x in efo_labels if x),
    }


def run_gwas_catalog_discovery() -> dict:
    config = load_config()
    base = config["discovery_queries"]["gwas_catalog_api"]
    raw_dir = DATA_RAW / "m1_discovery" / "gwas_catalog"
    client = AuditClient(
        raw_dir,
        min_interval=float(config["rate_limits"]["gwas_catalog_seconds_between_calls"]),
        timeout=int(config["rate_limits"]["request_timeout_seconds"]),
    )
    legacy = client.fetch(
        "https://www.ebi.ac.uk/gwas/rest/api",
        dest_name="legacy_v1_root.json",
        allow_statuses=tuple(range(100, 600)),
    )
    metadata = client.fetch(f"{base}/metadata", dest_name="v2_metadata.json", allow_statuses=tuple(range(100, 600)))

    search_map = {
        "kd_disease_trait": {"disease_trait": "Kawasaki disease"},
        "kd_efo_trait": {"efo_trait": "Kawasaki disease", "show_child_traits": "true"},
        "misc": {"disease_trait": "multisystem inflammatory syndrome in children"},
        "iga_vasculitis": {"disease_trait": "IgA vasculitis"},
        "hsp": {"disease_trait": "Henoch-Schonlein purpura"},
        "sepsis": {"disease_trait": "sepsis"},
        "covid": {"disease_trait": "COVID-19"},
        "jia": {"disease_trait": "juvenile idiopathic arthritis"},
        "caa": {"disease_trait": "coronary artery aneurysm"},
        "nc_bmd": {"disease_trait": "bone mineral density"},
        "nc_myopia": {"disease_trait": "myopia"},
        "nc_fracture": {"disease_trait": "fracture"},
        "exp_crp": {"disease_trait": "C-reactive protein"},
        "exp_vitd": {"disease_trait": "vitamin D"},
        "exp_ldl": {"disease_trait": "LDL cholesterol"},
    }
    inventories = {}
    flat_rows = []
    for label, params in search_map.items():
        studies = paginate_studies(client, base, params, label)
        inventories[label] = {
            "params": params,
            "n_studies": len(studies),
            "accession_ids": [s.get("accession_id") for s in studies],
            "full_summary_stats_available": [
                s.get("accession_id") for s in studies if s.get("full_summary_stats_available")
            ],
        }
        flat_rows.extend(flatten_study(s, label) for s in studies)

    payload = {
        "legacy_v1": {"status": legacy.get("status"), "raw_path": legacy.get("raw_path"), "sha256": legacy.get("sha256")},
        "v2_metadata": {
            "status": metadata.get("status"),
            "raw_path": metadata.get("raw_path"),
            "sha256": metadata.get("sha256"),
        },
        "inventories": inventories,
        "rows": flat_rows,
    }
    processed = DATA_PROCESSED / "m1_discovery"
    write_json(processed / "gwas_catalog_inventory.json", payload)
    write_json(raw_dir / "gwas_catalog_inventory.json", payload)
    return payload


def run_opengwas_discovery() -> dict:
    import os

    config = load_config()
    base = config["discovery_queries"]["opengwas_api"]
    raw_dir = DATA_RAW / "m1_discovery" / "opengwas"
    client = AuditClient(raw_dir, min_interval=0.3, timeout=int(config["rate_limits"]["request_timeout_seconds"]))
    status = client.fetch(f"{base}/status", dest_name="status.json", allow_statuses=tuple(range(100, 600)))
    token = os.environ.get("OPENGWAS_JWT")
    headers = {"Authorization": f"Bearer {token}"} if token else None
    gwasinfo = client.fetch(
        f"{base}/gwasinfo",
        dest_name="gwasinfo.json",
        headers=headers,
        allow_statuses=tuple(range(100, 600)),
    )
    payload = {
        "jwt_present": bool(token),
        "status": status,
        "gwasinfo": {
            "http_status": gwasinfo.get("status"),
            "raw_path": gwasinfo.get("raw_path"),
            "sha256": gwasinfo.get("sha256"),
            "ok": gwasinfo.get("ok"),
        },
        "n_datasets": None,
        "kd_matches": [],
    }
    if gwasinfo.get("status") == 200 and gwasinfo.get("raw_path"):
        data = _read_json(gwasinfo.get("raw_path"))
        if isinstance(data, dict):
            payload["n_datasets"] = len(data)
            for gwas_id, meta in data.items():
                trait = str((meta or {}).get("trait") or "")
                if any(k.lower() in trait.lower() for k in ["kawasaki", "mucocutaneous lymph"]):
                    payload["kd_matches"].append(
                        {
                            "id": gwas_id,
                            "trait": trait,
                            "sample_size": (meta or {}).get("sample_size"),
                            "population": (meta or {}).get("population"),
                            "year": (meta or {}).get("year"),
                            "author": (meta or {}).get("author"),
                        }
                    )
        elif isinstance(data, list):
            payload["n_datasets"] = len(data)
    processed = DATA_PROCESSED / "m1_discovery"
    write_json(processed / "opengwas_inventory.json", payload)
    write_json(raw_dir / "opengwas_inventory.json", payload)
    return payload
