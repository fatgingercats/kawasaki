from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

from src.common.checksum import sha256_bytes, sha256_file


class AuditClient:
    """HTTP client that persists every raw response for audit."""

    def __init__(
        self,
        raw_dir: Path,
        user_agent: str = "kawasaki-causal-discovery/0.1 (public-data audit)",
        timeout: int = 45,
        min_interval: float = 0.25,
        max_retries: int = 3,
    ) -> None:
        self.raw_dir = raw_dir
        self.raw_dir.mkdir(parents=True, exist_ok=True)
        self.timeout = timeout
        self.min_interval = min_interval
        self.max_retries = max_retries
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": user_agent})
        self._last_call = 0.0
        self.log_path = self.raw_dir / "http_audit_log.jsonl"

    def _throttle(self) -> None:
        elapsed = time.monotonic() - self._last_call
        if elapsed < self.min_interval:
            time.sleep(self.min_interval - elapsed)

    def fetch(
        self,
        url: str,
        *,
        dest_name: str,
        method: str = "GET",
        headers: dict[str, str] | None = None,
        params: dict[str, Any] | None = None,
        allow_statuses: tuple[int, ...] | None = None,
    ) -> dict[str, Any]:
        dest = self.raw_dir / dest_name
        dest.parent.mkdir(parents=True, exist_ok=True)
        last_error = None
        response = None
        for attempt in range(1, self.max_retries + 1):
            self._throttle()
            try:
                response = self.session.request(
                    method=method,
                    url=url,
                    headers=headers,
                    params=params,
                    timeout=self.timeout,
                    allow_redirects=True,
                )
                self._last_call = time.monotonic()
                if response.status_code >= 500 and attempt < self.max_retries:
                    time.sleep(attempt)
                    continue
                break
            except requests.RequestException as exc:
                last_error = str(exc)
                self._last_call = time.monotonic()
                if attempt >= self.max_retries:
                    record = {
                        "url": url,
                        "final_url": None,
                        "method": method,
                        "status": None,
                        "ok": False,
                        "error": last_error,
                        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                        "raw_path": None,
                        "sha256": None,
                        "bytes": 0,
                        "content_type": None,
                    }
                    self._append_log(record)
                    return record
                time.sleep(attempt)

        assert response is not None
        dest.write_bytes(response.content)
        meta_path = dest.with_suffix(dest.suffix + ".meta.json")
        record = {
            "url": url,
            "final_url": str(response.url),
            "method": method,
            "status": response.status_code,
            "ok": response.ok if allow_statuses is None else response.status_code in allow_statuses,
            "error": None,
            "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
            "raw_path": str(dest),
            "sha256": sha256_file(dest),
            "bytes": dest.stat().st_size,
            "content_type": response.headers.get("Content-Type"),
            "history": [str(item.url) for item in response.history],
        }
        meta_path.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        self._append_log(record)
        return record

    def _append_log(self, record: dict[str, Any]) -> None:
        with self.log_path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")


def write_json(path: Path, payload: Any) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(payload, indent=2, ensure_ascii=False).encode("utf-8")
    path.write_bytes(data)
    return sha256_bytes(data)
