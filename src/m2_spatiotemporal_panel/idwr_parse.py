from __future__ import annotations

import csv
import re

import pandas as pd

PREFECTURES = [
    "北海道",
    "青森県",
    "岩手県",
    "宮城県",
    "秋田県",
    "山形県",
    "福島県",
    "茨城県",
    "栃木県",
    "群馬県",
    "埼玉県",
    "千葉県",
    "東京都",
    "神奈川県",
    "新潟県",
    "富山県",
    "石川県",
    "福井県",
    "山梨県",
    "長野県",
    "岐阜県",
    "静岡県",
    "愛知県",
    "三重県",
    "滋賀県",
    "京都府",
    "大阪府",
    "兵庫県",
    "奈良県",
    "和歌山県",
    "鳥取県",
    "島根県",
    "岡山県",
    "広島県",
    "山口県",
    "徳島県",
    "香川県",
    "愛媛県",
    "高知県",
    "福岡県",
    "佐賀県",
    "長崎県",
    "熊本県",
    "大分県",
    "宮崎県",
    "鹿児島県",
    "沖縄県",
]


def decode_idwr_bytes(raw: bytes) -> str:
    for enc in ("cp932", "shift_jis", "utf-8"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("cp932", errors="replace")


def _to_number(value: str):
    text = (value or "").strip()
    if text in {"", "-", "－", "―"}:
        return None
    try:
        return int(text)
    except ValueError:
        try:
            return float(text)
        except ValueError:
            return None


def parse_teiten_csv(raw: bytes, *, year: int, week: int, source_url: str) -> pd.DataFrame:
    text = decode_idwr_bytes(raw)
    rows = list(csv.reader(text.splitlines()))
    if len(rows) < 5:
        raise ValueError("teiten CSV is shorter than the expected header block")
    disease_row = rows[2]
    diseases = []
    for idx, cell in enumerate(disease_row):
        name = (cell or "").strip()
        if name:
            diseases.append((idx, name))
    records = []
    for row in rows[4:]:
        if not row:
            continue
        pref = (row[0] or "").strip()
        if pref not in PREFECTURES and pref != "総数":
            continue
        for col, disease in diseases:
            reports = _to_number(row[col] if col < len(row) else "")
            rate = _to_number(row[col + 1] if col + 1 < len(row) else "")
            records.append(
                {
                    "year": year,
                    "week": week,
                    "prefecture": pref,
                    "disease": disease,
                    "reports": reports,
                    "reports_per_sentinel": rate,
                    "source_url": source_url,
                    "evidence_label": "[O]",
                }
            )
    return pd.DataFrame(records)


def parse_year_week_from_name(name: str) -> tuple[int, int] | None:
    match = re.search(r"(20\d{2})-(\d{1,2})-teiten\.csv$", name)
    if not match:
        return None
    return int(match.group(1)), int(match.group(2))
