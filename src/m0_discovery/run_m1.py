from __future__ import annotations

from datetime import datetime, timezone

import json
from pathlib import Path

from src.common.config import load_config, verify_config_lock
from src.common.http_client import write_json
from src.common.paths import DATA_PROCESSED, TABLES, ensure_directories
from src.m0_discovery.env_audit import run_env_audit
from src.m0_discovery.estat_jichi import run_estat_discovery, run_jichi_discovery
from src.m0_discovery.feasibility import build_feasibility, write_feasibility
from src.m0_discovery.gwas import run_gwas_catalog_discovery, run_opengwas_discovery
from src.m0_discovery.idwr import run_idwr_discovery
from src.m0_discovery.ncbi import run_ncbi_discovery
from src.m0_discovery.portals import run_portal_and_literature_audit
from src.m0_discovery.registry import build_registry, write_inventory_tables, write_registry


def _load_or_run(name: str, runner):
    path = DATA_PROCESSED / "m1_discovery" / name
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    return runner()


def main() -> None:
    ensure_directories()
    verify_config_lock()
    load_config()
    results = {
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "env": run_env_audit(),
        "ncbi": _load_or_run("ncbi_inventory.json", run_ncbi_discovery),
        "gwas_catalog": _load_or_run("gwas_catalog_inventory.json", run_gwas_catalog_discovery),
        "opengwas": _load_or_run("opengwas_inventory.json", run_opengwas_discovery),
        "idwr": run_idwr_discovery(),
        "estat": run_estat_discovery(),
        "jichi": run_jichi_discovery(),
        "portals": run_portal_and_literature_audit(),
    }
    rows = build_registry(results)
    write_registry(rows)
    write_inventory_tables(results)
    feasibility = build_feasibility(results)
    write_feasibility(feasibility)
    summary = {
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "registry_rows": len(rows),
        "ncbi_counts": results["ncbi"].get("counts"),
        "gwas_kd_studies": results["gwas_catalog"]["inventories"]["kd_disease_trait"]["n_studies"],
        "opengwas_http": results["opengwas"]["gwasinfo"]["http_status"],
        "idwr_sample_csv_ok": results["idwr"]["n_sample_csv_ok"],
        "idwr_kawasaki_found": results["idwr"]["kawasaki_found_in_sampled_idwr_csv"],
        "jichi_files_ok": results["jichi"]["n_ok"],
        "estat_app_id_present": results["estat"]["app_id_present"],
    }
    write_json(TABLES / "m1_run_summary.json", summary)
    write_json(DATA_PROCESSED / "m1_discovery" / "m1_run_summary.json", summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
