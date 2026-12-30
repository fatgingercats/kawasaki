from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import yaml

from src.common.checksum import sha256_file
from src.common.paths import CONFIG_LOCK_PATH, CONFIG_PATH


def load_config(path: Path = CONFIG_PATH) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError("analysis_config.yaml must parse to a mapping")
    return config


def lock_config(path: Path = CONFIG_PATH, lock_path: Path = CONFIG_LOCK_PATH) -> dict:
    digest = sha256_file(path)
    payload = {
        "config_path": str(path.relative_to(path.parents[1])),
        "sha256": digest,
        "locked_at_utc": datetime.now(timezone.utc).isoformat(),
        "note": "Milestone 0 preregistration lock. Changing the YAML invalidates this hash.",
    }
    lock_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return payload


def verify_config_lock(path: Path = CONFIG_PATH, lock_path: Path = CONFIG_LOCK_PATH) -> None:
    if not lock_path.exists():
        raise FileNotFoundError(f"missing config lock: {lock_path}")
    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    digest = sha256_file(path)
    if lock.get("sha256") != digest:
        raise ValueError("analysis_config.yaml no longer matches the Milestone 0 lock hash")
