from __future__ import annotations

import re
import unicodedata

import pandas as pd

PREFECTURE_NAMES = {
    1: "北海道",
    2: "青森県",
    3: "岩手県",
    4: "宮城県",
    5: "秋田県",
    6: "山形県",
    7: "福島県",
    8: "茨城県",
    9: "栃木県",
    10: "群馬県",
    11: "埼玉県",
    12: "千葉県",
    13: "東京都",
    14: "神奈川県",
    15: "新潟県",
    16: "富山県",
    17: "石川県",
    18: "福井県",
    19: "山梨県",
    20: "長野県",
    21: "岐阜県",
    22: "静岡県",
    23: "愛知県",
    24: "三重県",
    25: "滋賀県",
    26: "京都府",
    27: "大阪府",
    28: "兵庫県",
    29: "奈良県",
    30: "和歌山県",
    31: "鳥取県",
    32: "島根県",
    33: "岡山県",
    34: "広島県",
    35: "山口県",
    36: "徳島県",
    37: "香川県",
    38: "愛媛県",
    39: "高知県",
    40: "福岡県",
    41: "佐賀県",
    42: "長崎県",
    43: "熊本県",
    44: "大分県",
    45: "宮崎県",
    46: "鹿児島県",
    47: "沖縄県",
}


def _norm(text: str) -> str:
    text = unicodedata.normalize("NFKC", text)
    return text.replace("\u3000", " ").replace(",", "")


def parse_jnskd_2023_24_annual(text: str) -> pd.DataFrame:
    rows = []
    for line in _norm(text).splitlines():
        match = re.match(
            r"^\s*(?:－)?(\d{4})\s+([\d]+)\s+([\d]+)\s+([\d]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)",
            line,
        )
        if not match:
            continue
        year = int(match.group(1))
        if year < 1965 or year > 2024:
            continue
        rows.append(
            {
                "year": year,
                "cases_total": int(match.group(2)),
                "cases_male": int(match.group(3)),
                "cases_female": int(match.group(4)),
                "incidence_0_4_per_100k": float(match.group(5)),
                "incidence_male": float(match.group(6)),
                "incidence_female": float(match.group(7)),
                "source_table": "JNSKD_2023-24_table2",
                "evidence_label": "[O]",
            }
        )
    return pd.DataFrame(rows)


def parse_jnskd_2023_24_prefecture(text: str) -> pd.DataFrame:
    rows = []
    for line in _norm(text).splitlines():
        match = re.match(
            r"^\s*(\d{2})\s+(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)",
            line,
        )
        if not match:
            continue
        code = int(match.group(1))
        if code < 1 or code > 47:
            continue
        rows.append(
            {
                "prefecture_code": code,
                "prefecture": match.group(2),
                "year": 2023,
                "cases_total": int(match.group(3)),
                "cases_male": int(match.group(4)),
                "cases_female": int(match.group(5)),
                "incidence_0_4_per_100k": float(match.group(6)),
                "source_table": "JNSKD_2023-24_table3-1",
                "evidence_label": "[O]",
            }
        )
        rows.append(
            {
                "prefecture_code": code,
                "prefecture": match.group(2),
                "year": 2024,
                "cases_total": int(match.group(7)),
                "cases_male": int(match.group(8)),
                "cases_female": int(match.group(9)),
                "incidence_0_4_per_100k": float(match.group(10)),
                "source_table": "JNSKD_2023-24_table3-1",
                "evidence_label": "[O]",
            }
        )
    return pd.DataFrame(rows)


def parse_wave27_prefecture(text: str) -> pd.DataFrame:
    rows = []
    for line in _norm(text).splitlines():
        match = re.match(
            r"^\s*(\d{1,2}):(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)",
            line,
        )
        if not match:
            continue
        code = int(match.group(1))
        if code < 1 or code > 47:
            continue
        year_blocks = [
            (2019, 3, 6),
            (2020, 7, 10),
            (2021, 11, 14),
            (2022, 15, 18),
        ]
        for year, case_i, inc_i in year_blocks:
            rows.append(
                {
                    "prefecture_code": code,
                    "prefecture": match.group(2),
                    "year": year,
                    "cases_total": int(match.group(case_i)),
                    "cases_male": int(match.group(case_i + 1)),
                    "cases_female": int(match.group(case_i + 2)),
                    "incidence_0_4_per_100k": float(match.group(inc_i)),
                    "source_table": "wave27_table3",
                    "evidence_label": "[O]",
                }
            )
    return pd.DataFrame(rows)


def monthly_kd_status(text: str) -> dict:
    norm = _norm(text)
    has_month_header = bool(re.search(r"月次推移|月別患者数", norm))
    numeric_month_table = bool(re.search(r"表\s*\d+[^\n]{0,40}月", norm)) and bool(
        re.search(r"(?:1|１)\s*月\s+\d{2,}", norm)
    )
    return {
        "monthly_section_mentioned": has_month_header,
        "monthly_numeric_table_found": numeric_month_table,
        "digitized_from_figure": False,
        "evidence_label": "[O]" if numeric_month_table else "[U]",
        "reason": None
        if numeric_month_table
        else "official reports present monthly KD only as figures; figure digitization is excluded",
    }
