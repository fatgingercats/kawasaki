from pathlib import Path

import pandas as pd

from src.common.stats import benjamini_hochberg
from src.m1_genetic_mr.catalog_meta import parse_sample_counts
from src.m1_genetic_mr.gwas_io import extract_windows, read_sumstats, reconstruct_kd_meta_effects
from src.m1_genetic_mr.mr_methods import run_mr_battery
from src.m2_spatiotemporal_panel.harvest_idwr import candidate_teiten_urls
from src.m2_spatiotemporal_panel.idwr_parse import parse_teiten_csv
from src.m2_spatiotemporal_panel.lags import locked_lag_weeks, scan_lags
from src.m4_secular_apc.pdf_tables import (
    parse_jnskd_2023_24_annual,
    parse_jnskd_2023_24_prefecture,
    parse_wave27_prefecture,
    monthly_kd_status,
)


ANNUAL_FIXTURE = """
表2 患者数、罹患率、死亡数（致命率）の年次推移（N=475,529）
年 次
患者数 罹患率（0-4 歳人口10 万対）*
死亡数（致命率％）
合 計 男 女 合 計 男 女
2022 10,333 6,005 4,328 248.2 281.8 213.0 1 (0.01)
2023 15,032 8,605 6,427 375.7 420.0 329.1 1 (0.01)
2024 14,809 8,506 6,303 385.5 432.5 336.2 1 (0.01)
総 数 475,529 274,103 201,426 ― ― ― 461 (0.10)
"""

PREF_2023_FIXTURE = """
表3-1 都道府県別の患者数と罹患率（0-4 歳人口 10 万対）
都道府県
2023 年 2024 年
2023－24 年
罹患率†
患者数*
罹患率†
患者数
罹患率†
合 計 男 女 合 計 男 女
01 北海道 563 320 243 377.7 502 302 200 356.0 367.1
13 東京都 1,717 958 759 353.9 1,723 980 743 369.2 361.4
47 沖縄県 197 113 84 265.5 167 104 63 235.1 250.7
 全 国 15,030 8,603 6,427 351.2 14,809 8,506 6,303 361.6 356.3
"""

WAVE27_FIXTURE = """
全国** 17,347 9,830 7,517 370.7 11,173 6,406 4,767 250.6 11,597 6,644 4,953 269.3 10,333 6,005 4,328 239.9
 1:北海道 654 355 299 387.0 391 232 159 231.4 362 214 148 232.1 312 175 137 200.0
13:東京 2,010 1,174 836 382.1 1,262 739 523 239.9 1,274 745 529 260.5 1,110 656 454 227.0
47:沖縄 204 109 95 255.0 156 95 61 195.0 135 74 61 177.6 147 78 69 193.4
"""

MONTHLY_FIGURE_ONLY = """
（3）患者数の月次推移（季節性）2021‒24 年の各年比較
図5 患者数の月次推移（季節性）2021ー24 年の各年比較
"""


def test_benjamini_hochberg_orders_and_caps():
    p = [0.001, 0.04, 0.03, 0.80]
    q = benjamini_hochberg(p)
    assert len(q) == 4
    assert q[0] <= q[2] or q[0] < 0.01
    assert all(0 <= x <= 1 for x in q)
    assert q[3] > 0.05


def test_parse_annual_table_keeps_published_counts():
    df = parse_jnskd_2023_24_annual(ANNUAL_FIXTURE)
    row = df.loc[df["year"] == 2024].iloc[0]
    assert int(row["cases_total"]) == 14809
    assert int(row["cases_male"]) == 8506
    assert float(row["incidence_0_4_per_100k"]) == 385.5
    assert set(df["evidence_label"]) == {"[O]"}


def test_parse_prefecture_table_requires_official_codes():
    df = parse_jnskd_2023_24_prefecture(PREF_2023_FIXTURE)
    tokyo = df.loc[(df["prefecture_code"] == 13) & (df["year"] == 2023)].iloc[0]
    assert int(tokyo["cases_total"]) == 1717
    hokkaido = df.loc[(df["prefecture_code"] == 1) & (df["year"] == 2024)].iloc[0]
    assert int(hokkaido["cases_total"]) == 502


def test_parse_wave27_prefecture_years_2019_2022():
    df = parse_wave27_prefecture(WAVE27_FIXTURE)
    tokyo_2019 = df.loc[(df["prefecture_code"] == 13) & (df["year"] == 2019)].iloc[0]
    assert int(tokyo_2019["cases_total"]) == 2010
    okinawa_2022 = df.loc[(df["prefecture_code"] == 47) & (df["year"] == 2022)].iloc[0]
    assert int(okinawa_2022["cases_total"]) == 147


def test_monthly_kd_figure_is_not_digitized():
    status = monthly_kd_status(MONTHLY_FIGURE_ONLY)
    assert status["monthly_numeric_table_found"] is False
    assert status["digitized_from_figure"] is False
    assert status["evidence_label"] == "[U]"


def test_idwr_parser_emits_prefecture_pathogen_counts():
    raw = Path("data/raw/m1_discovery/idwr/csv_2023_2023-20-teiten.csv").read_bytes()
    df = parse_teiten_csv(raw, year=2023, week=20, source_url="fixture")
    assert "川崎" not in set(df["disease"])
    flu = df.loc[(df["prefecture"] == "北海道") & (df["disease"] == "インフルエンザ")].iloc[0]
    assert int(flu["reports"]) == 437
    assert set(df["evidence_label"]) == {"[O]"}


def test_locked_lags_are_preregistered_weeks():
    assert locked_lag_weeks() == [0, 1, 2, 3, 4, 5, 6, 7, 8]


def test_lag_scan_without_weekly_kd_is_unidentifiable():
    pathogen = pd.DataFrame(
        {
            "year": [2023, 2023],
            "week": [1, 2],
            "prefecture": ["北海道", "北海道"],
            "disease": ["インフルエンザ", "インフルエンザ"],
            "reports": [10, 12],
        }
    )
    result = scan_lags(pathogen_panel=pathogen, kd_weekly=None)
    assert result["status"] == "unidentifiable"
    assert result["evidence_label"] == "[U]"
    assert result["lags_tested"] == [0, 1, 2, 3, 4, 5, 6, 7, 8]


def test_mr_battery_returns_all_preregistered_methods():
    exposure = pd.DataFrame(
        {
            "snp": [f"rs{i}" for i in range(12)],
            "beta": [0.10, 0.12, 0.09, 0.11, 0.08, 0.13, 0.07, 0.10, 0.09, 0.11, 0.08, 0.12],
            "se": [0.02] * 12,
            "effect_allele": ["A"] * 12,
            "other_allele": ["G"] * 12,
            "eaf": [0.3] * 12,
            "pval": [1e-10] * 12,
        }
    )
    outcome = exposure.copy()
    outcome["beta"] = [0.01, -0.02, 0.00, 0.03, -0.01, 0.02, 0.01, -0.01, 0.00, 0.02, -0.02, 0.01]
    outcome["se"] = [0.05] * 12
    result = run_mr_battery(exposure, outcome)
    methods = {row["method"] for row in result["methods"]}
    assert methods >= {"IVW", "MR_Egger", "Weighted_Median", "MR_PRESSO", "Steiger_directionality"}
    assert "n_instruments" in result
    assert result["n_instruments"] == 12
    small = run_mr_battery(exposure.iloc[:2], outcome.iloc[:2])
    egger = next(row for row in small["methods"] if row["method"] == "MR_Egger")
    assert egger["pval"] is None
    assert egger["error"] == "egger_requires_at_least_3_instruments"


def test_idwr_candidate_urls_try_zero_padded_week_directory_first():
    urls = candidate_teiten_urls(2024, 3)
    assert urls[0].endswith("/provisional/2024/03/2024-03-teiten.csv")
    assert any("/provisional/2024/3/2024-03-teiten.csv" in url for url in urls)


def test_sumstats_reader_falls_back_when_harmonised_beta_is_missing(tmp_path):
    path = tmp_path / "fallback.tsv"
    path.write_text(
        "hm_rsid\thm_chrom\thm_pos\thm_effect_allele\thm_other_allele\thm_beta\thm_odds_ratio\tbeta\tstandard_error\todds_ratio\tp_value\n"
        "rs1\t1\t100\tA\tG\tNA\tNA\t0.20\t0.05\tNA\t1e-8\n"
        "rs2\t1\t200\tC\tT\tNA\t1.50\tNA\t0.10\tNA\t1e-9\n",
        encoding="utf-8",
    )
    df = read_sumstats(path)
    assert set(df["snp"]) == {"rs1", "rs2"}
    row1 = df.loc[df["snp"] == "rs1"].iloc[0]
    row2 = df.loc[df["snp"] == "rs2"].iloc[0]
    assert abs(float(row1["beta"]) - 0.20) < 1e-12
    assert abs(float(row2["beta"]) - __import__("math").log(1.50)) < 1e-12


def test_kd_meta_reconstruction_uses_deposited_component_effects():
    rec = reconstruct_kd_meta_effects(or_khor=1.5, se_khor=0.1, score_new=10.0, info_new=100.0)
    assert rec is not None
    assert rec["beta"] == rec["beta"]
    assert rec["se"] > 0
    # Khor log-OR and new score/info are inverse-variance combined; neither component is dropped.
    assert rec["n_components"] == 2


def test_catalog_sample_counts_sum_discovery_and_replication():
    kd = parse_sample_counts(
        "400 European ancestry cases, 6,101 European ancestry controls",
        "346 European ancestry cases, 1,609 European ancestry controls",
    )
    assert kd["n"] == 8456
    assert kd["n_cases"] == 746
    crp = parse_sample_counts("353,466 European ancestry individuals, 83,025 East Asian ancestry individuals", "NA")
    assert crp["n"] == 436491
    vitd = parse_sample_counts("338,977 British ancestry individuals", "up to 26,659 European ancestry individuals")
    assert vitd["n"] == 338977


def test_extract_windows_reads_both_regions_in_one_pass(tmp_path):
    path = tmp_path / "ss.tsv"
    path.write_text(
        "rsid\tchromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\tp_value\n"
        "rs1\t1\t100\tA\tG\t0.1\t0.02\t1e-8\n"
        "rs2\t1\t150\tC\tT\t0.2\t0.03\t1e-4\n"
        "rs3\t2\t100\tA\tG\t0.3\t0.04\t1e-9\n",
        encoding="utf-8",
    )
    got = extract_windows(path, [("a", "1", 90, 120), ("b", "2", 1, 200)])
    assert set(got["a"]["snp"]) == {"rs1"}
    assert set(got["b"]["snp"]) == {"rs3"}
