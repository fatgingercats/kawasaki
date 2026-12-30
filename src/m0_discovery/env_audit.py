from __future__ import annotations

import json
import os
import platform
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

from src.common.http_client import AuditClient, write_json
from src.common.paths import DATA_RAW, ROOT, TABLES, ensure_directories


PYTHON_MODULES = [
    "yaml",
    "requests",
    "pandas",
    "numpy",
    "scipy",
    "statsmodels",
    "pytest",
    "Bio",
    "pysradb",
]
R_PACKAGES = [
    "TwoSampleMR",
    "coloc",
    "dlnm",
    "Epi",
    "MendelianRandomization",
    "ieugwasr",
    "data.table",
    "jsonlite",
    "httr",
    "yaml",
    "testthat",
]
BINARIES = [
    "R",
    "Rscript",
    "conda",
    "mamba",
    "esearch",
    "efetch",
    "prefetch",
    "fastq-dump",
    "fasterq-dump",
    "pysradb",
    "kraken2",
    "STAR",
    "samtools",
    "bcftools",
]
NETWORK_PROBES = [
    ("ncbi_eutils", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json"),
    ("gwas_catalog_v2", "https://www.ebi.ac.uk/gwas/rest/api/v2/studies?size=1"),
    ("gwas_catalog_v1_legacy", "https://www.ebi.ac.uk/gwas/rest/api"),
    ("opengwas_status", "https://api.opengwas.io/api/status"),
    ("opengwas_gwasinfo", "https://api.opengwas.io/api/gwasinfo"),
    ("jihs_home", "https://id-info.jihs.go.jp/"),
    ("niid_legacy_idwr", "https://www.niid.go.jp/niid/ja/idwr.html"),
    ("estat_portal", "https://www.e-stat.go.jp/"),
    ("estat_api_empty_appid", "https://api.e-stat.go.jp/rest/3.0/app/json/getStatsList?appId="),
    ("jichi_kd", "https://www.jichi.ac.jp/dph/research/kawasaki/"),
    ("jma", "https://www.jma.go.jp/"),
]


def _run(cmd: list[str]) -> dict:
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30, check=False)
        return {
            "cmd": cmd,
            "returncode": proc.returncode,
            "stdout": proc.stdout.strip(),
            "stderr": proc.stderr.strip(),
        }
    except Exception as exc:  # noqa: BLE001 - audit must record any failure
        return {"cmd": cmd, "returncode": None, "stdout": "", "stderr": str(exc)}


def _python_modules() -> dict[str, str]:
    result = {}
    for name in PYTHON_MODULES:
        try:
            module = __import__(name)
            result[name] = getattr(module, "__version__", "installed")
        except Exception:
            result[name] = "MISSING"
    return result


def _r_packages() -> dict[str, str]:
    if shutil.which("Rscript") is None:
        return {name: "R_MISSING" for name in R_PACKAGES}
    script = (
        "pkgs <- c(%s); "
        "for (p in pkgs) { "
        "ok <- requireNamespace(p, quietly=TRUE); "
        "cat(p, '\t', if (ok) as.character(packageVersion(p)) else 'MISSING', '\n', sep='') "
        "}"
    ) % (", ".join(f'"{p}"' for p in R_PACKAGES))
    ran = _run(["Rscript", "-e", script])
    parsed = {name: "MISSING" for name in R_PACKAGES}
    for line in ran.get("stdout", "").splitlines():
        if "\t" in line:
            name, version = line.split("\t", 1)
            parsed[name] = version
    parsed["_rscript"] = ran
    return parsed


def run_env_audit() -> dict:
    ensure_directories()
    raw_dir = DATA_RAW / "m0_env"
    client = AuditClient(raw_dir, min_interval=0.2)
    disk = shutil.disk_usage(ROOT)
    mem_bytes = None
    try:
        mem_bytes = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        mem_bytes = None

    network = []
    for name, url in NETWORK_PROBES:
        rec = client.fetch(url, dest_name=f"network_{name}.bin", allow_statuses=tuple(range(100, 600)))
        rec["probe"] = name
        network.append(rec)

    report = {
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "workspace": str(ROOT),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": {
            "executable": sys.executable,
            "version": sys.version,
            "modules": _python_modules(),
        },
        "binaries": {name: shutil.which(name) or "MISSING" for name in BINARIES},
        "r": {
            "version": _run(["R", "--version"]) if shutil.which("R") else {"stderr": "MISSING"},
            "packages": _r_packages(),
        },
        "disk": {
            "total_bytes": disk.total,
            "used_bytes": disk.used,
            "free_bytes": disk.free,
        },
        "memory_bytes": mem_bytes,
        "cpu_count": os.cpu_count(),
        "credentials_present": {
            "OPENGWAS_JWT": bool(os.environ.get("OPENGWAS_JWT")),
            "ESTAT_APP_ID": bool(os.environ.get("ESTAT_APP_ID")),
            "NCBI_API_KEY": bool(os.environ.get("NCBI_API_KEY")),
        },
        "network": network,
    }
    out = TABLES / "m0_environment_audit.json"
    write_json(out, report)
    write_json(raw_dir / "m0_environment_audit.json", report)
    return report


if __name__ == "__main__":
    print(json.dumps(run_env_audit(), indent=2, ensure_ascii=False))
