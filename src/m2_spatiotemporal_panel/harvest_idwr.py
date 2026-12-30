from __future__ import annotations

import json
from pathlib import Path

from src.common.http_client import AuditClient, write_json
from src.common.paths import DATA_PROCESSED, DATA_RAW
from src.m2_spatiotemporal_panel.idwr_parse import parse_teiten_csv


def candidate_teiten_urls(year: int, week: int) -> list[str]:
    week2 = f"{week:02d}"
    return [
        f"https://id-info.jihs.go.jp/surveillance/idwr/provisional/{year}/{week2}/{year}-{week2}-teiten.csv",
        f"https://id-info.jihs.go.jp/surveillance/idwr/provisional/{year}/{week}/{year}-{week2}-teiten.csv",
        f"https://id-info.jihs.go.jp/surveillance/idwr/provisional/{year}/{week}/{year}-{week}-teiten.csv",
        f"https://id-info.jihs.go.jp/niid/images/idwr/sokuho/idwr-{year}/{year}{week2}/{year}-{week2}-teiten.csv",
        f"https://id-info.jihs.go.jp/niid/images/idwr/sokuho/idwr-{year}/{year}{week2}/{year}-{week}-teiten.csv",
    ]


def harvest_idwr_panel(years: range | None = None) -> dict:
    years = years or range(2018, 2027)
    raw_dir = DATA_RAW / "m2_idwr"
    client = AuditClient(raw_dir, min_interval=0.2, timeout=30, max_retries=3)
    frames = []
    audit = []
    for year in years:
        for week in range(1, 54):
            chosen = None
            for url in candidate_teiten_urls(year, week):
                dest = f"{year}/{year}-{week:02d}-teiten.csv"
                rec = client.fetch(url, dest_name=dest, allow_statuses=tuple(range(100, 600)))
                audit.append(
                    {
                        "year": year,
                        "week": week,
                        "url": url,
                        "status": rec.get("status"),
                        "sha256": rec.get("sha256"),
                        "bytes": rec.get("bytes"),
                    }
                )
                if rec.get("status") == 200 and rec.get("raw_path") and (rec.get("bytes") or 0) > 500:
                    chosen = rec
                    break
            if not chosen:
                continue
            raw = Path(chosen["raw_path"]).read_bytes()
            try:
                df = parse_teiten_csv(raw, year=year, week=week, source_url=chosen["url"])
                frames.append(df)
            except Exception as exc:  # noqa: BLE001
                audit.append({"year": year, "week": week, "parse_error": str(exc), "url": chosen.get("url")})
    panel = __import__("pandas").concat(frames, ignore_index=True) if frames else __import__("pandas").DataFrame()
    processed = DATA_PROCESSED / "m2_panel"
    processed.mkdir(parents=True, exist_ok=True)
    if not panel.empty:
        panel.to_csv(processed / "idwr_teiten_panel_long.csv", index=False)
    write_json(raw_dir / "harvest_audit.json", {"n_files_ok": len(frames), "audit_tail": audit[-20:], "n_audit": len(audit)})
    write_json(
        processed / "harvest_summary.json",
        {
            "n_week_files": len(frames),
            "n_rows": int(len(panel)),
            "years": sorted(panel["year"].unique().tolist()) if not panel.empty else [],
            "diseases": sorted(panel["disease"].unique().tolist()) if not panel.empty else [],
            "contains_kawasaki": bool((panel["disease"].astype(str).str.contains("川崎")).any()) if not panel.empty else False,
        },
    )
    return {"panel": panel, "n_week_files": len(frames)}
