from __future__ import annotations

import json

from src.common.config import lock_config, verify_config_lock
from src.common.paths import CONFIG_LOCK_PATH, ensure_directories
from src.m0_discovery.env_audit import run_env_audit


def main() -> None:
    ensure_directories()
    if CONFIG_LOCK_PATH.exists():
        verify_config_lock()
        lock = {"sha256": "unchanged_existing_lock"}
    else:
        lock = lock_config()
    report = run_env_audit()
    print(json.dumps({"config_lock": lock, "python": report["python"]["version"].split()[0], "network_probes": len(report["network"])}, ensure_ascii=False))


if __name__ == "__main__":
    main()
