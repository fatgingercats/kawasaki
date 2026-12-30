from __future__ import annotations

import re
import unicodedata

import pandas as pd

WAVE26_OFFSET = 0x3EAC
AGE_GROUPS = ["0-5か月", "6-11か月", "0歳", "1歳", "2歳", "3歳", "4歳", "5-9歳"]
PUBLISHED_ANCHORS = [
    "17,347",
    "9,830",
    "7,517",
    "11,173",
    "6,406",
    "4,767",
    "28,520",
    "16,236",
    "12,284",
    "370.8",
    "410.1",
    "329.4",
    "238.8",
    "267.3",
    "208.9",
    "600.5",
    "388.5",
]
WAVE26_BIN_ORDER = [
    "0-2か月",
    "3-5か月",
    "6-8か月",
    "9-11か月",
    "12-14か月",
    "15-17か月",
    "18-20か月",
    "21-23か月",
    "24-29か月",
    "30-35か月",
    "36-41か月",
    "42-47か月",
    "4歳",
    "5歳",
    "6歳",
    "7歳",
    "8歳",
    "9歳",
    "10歳以上",
]
GROUP_BINS = {
    "0-5か月": ["0-2か月", "3-5か月"],
    "6-11か月": ["6-8か月", "9-11か月"],
    "0歳": ["0-2か月", "3-5か月", "6-8か月", "9-11か月"],
    "1歳": ["12-14か月", "15-17か月", "18-20か月", "21-23か月"],
    "2歳": ["24-29か月", "30-35か月"],
    "3歳": ["36-41か月", "42-47か月"],
    "4歳": ["4歳"],
    "5-9歳": ["5歳", "6歳", "7歳", "8歳", "9歳"],
}


def decode_wave26_text(text: str) -> str:
    decoded = []
    for char in text:
        code = ord(char)
        mapped = code - WAVE26_OFFSET
        if WAVE26_OFFSET <= code <= WAVE26_OFFSET + 94 and 32 <= mapped < 127:
            decoded.append(chr(mapped))
        else:
            decoded.append(char)
    return "".join(decoded)


def verify_wave26_mapping(decoded: str, anchors: list[str] | None = None) -> dict:
    anchors = PUBLISHED_ANCHORS if anchors is None else anchors
    missing = [anchor for anchor in anchors if anchor not in decoded]
    if missing:
        raise ValueError("wave26 mapping failed anchor check: " + ", ".join(missing))
    return {"anchors_checked": len(anchors), "anchors_matched": len(anchors), "status": "pass"}


def combine_bins(bins: pd.DataFrame) -> dict:
    cases = float(bins["cases"].sum())
    denominator = float((bins["cases"] / bins["incidence"] * 100000).sum())
    if denominator <= 0:
        raise ValueError("recovered denominator must be positive")
    return {
        "cases": int(cases) if cases.is_integer() else cases,
        "recovered_denominator": denominator,
        "incidence": cases / denominator * 100000,
    }


def overshoot_class(later_mean: float, baseline_2019: float) -> str:
    if later_mean > baseline_2019:
        return "exceeds_2019"
    return "at_or_below_2019"


def _norm_label(text: str) -> str:
    text = unicodedata.normalize("NFKC", text)
    text = text.replace("\u3000", " ").replace(" ", "")
    text = text.replace("－", "-").replace("–", "-").replace("—", "-")
    text = text.replace("か月", "か月").replace("カ月", "か月")
    return text


def _parse_number(token: str) -> float:
    return float(token.replace(",", ""))


def parse_wave26_table3(decoded: str) -> pd.DataFrame:
    rows = []
    in_table = False
    for raw in decoded.splitlines():
        line = raw.strip()
        if line.startswith("総 数") and "罹患率" in line:
            in_table = True
            continue
        if not in_table:
            continue
        if line.startswith("*罹患率") or line.startswith("［表3］"):
            break
        label = None
        rest = line
        if line.startswith("総 数"):
            label = "総数"
            rest = re.sub(r"^総\s*数\**", "", line).strip()
        else:
            match = re.match(r"^(\S+)\s+(.*)$", line)
            if not match:
                continue
            label = _norm_label(match.group(1))
            rest = match.group(2)
        numbers = re.findall(r"\d[\d,]*(?:\.\d+)?", rest)
        if len(numbers) < 12:
            continue
        values = [_parse_number(token) for token in numbers[:12]]
        rows.append(
            {
                "age_bin": label,
                "cases_both": values[0],
                "incidence_both": values[1],
                "male_both": values[2],
                "female_both": values[3],
                "cases_2019": values[4],
                "incidence_2019": values[5],
                "male_2019": values[6],
                "female_2019": values[7],
                "cases_2020": values[8],
                "incidence_2020": values[9],
                "male_2020": values[10],
                "female_2020": values[11],
            }
        )
    frame = pd.DataFrame(rows)
    if frame.empty:
        raise ValueError("wave26 table 3 was not parsed")
    return frame


def verify_wave26_table(frame: pd.DataFrame) -> dict:
    checks = []
    expected_bins = ["総数", *WAVE26_BIN_ORDER]
    observed = frame["age_bin"].tolist()
    if observed != expected_bins:
        raise ValueError(f"wave26 table 3 bin order mismatch: {observed}")
    for row in frame.itertuples(index=False):
        for year, cases, male, female, incidence in (
            ("both", row.cases_both, row.male_both, row.female_both, row.incidence_both),
            ("2019", row.cases_2019, row.male_2019, row.female_2019, row.incidence_2019),
            ("2020", row.cases_2020, row.male_2020, row.female_2020, row.incidence_2020),
        ):
            sex_ok = abs((male + female) - cases) < 1e-9
            checks.append({"check": f"sex_sum_{row.age_bin}_{year}", "passed": sex_ok})
            if not sex_ok:
                raise ValueError(f"sex counts do not sum to total for {row.age_bin} {year}")
            if incidence <= 0:
                raise ValueError(f"non-positive incidence for {row.age_bin} {year}")
        year_ok = abs((row.cases_2019 + row.cases_2020) - row.cases_both) < 1e-9
        checks.append({"check": f"year_sum_{row.age_bin}", "passed": year_ok})
        if not year_ok:
            raise ValueError(f"2019 and 2020 cases do not sum to combined total for {row.age_bin}")
    bins = frame.loc[frame["age_bin"] != "総数"]
    total = frame.loc[frame["age_bin"] == "総数"].iloc[0]
    for year, column in (("both", "cases_both"), ("2019", "cases_2019"), ("2020", "cases_2020")):
        summed = float(bins[column].sum())
        published = float(total[column])
        ok = abs(summed - published) < 1e-9
        checks.append({"check": f"bin_case_sum_{year}", "passed": ok, "observed": summed, "expected": published})
        if not ok:
            raise ValueError(f"age-bin cases sum to {summed}, published total is {published} for {year}")
    total_anchors = {
        "cases_2019": 17347,
        "incidence_2019": 370.8,
        "male_2019": 9830,
        "female_2019": 7517,
        "cases_2020": 11173,
        "incidence_2020": 238.8,
        "male_2020": 6406,
        "female_2020": 4767,
        "cases_both": 28520,
        "incidence_both": 304.8,
    }
    for column, expected in total_anchors.items():
        observed_value = float(total[column])
        ok = abs(observed_value - expected) < 1e-9
        checks.append({"check": f"total_{column}", "passed": ok, "observed": observed_value, "expected": expected})
        if not ok:
            raise ValueError(f"decoded total {column}={observed_value} does not match published {expected}")
    peak = bins.loc[bins["age_bin"] == "9-11か月"].iloc[0]
    for column, expected in (("incidence_2019", 600.5), ("incidence_2020", 388.5)):
        observed_value = float(peak[column])
        ok = abs(observed_value - expected) < 1e-9
        checks.append({"check": column, "passed": ok, "observed": observed_value, "expected": expected})
        if not ok:
            raise ValueError(f"decoded {column}={observed_value} does not match published {expected}")
    return {
        "n_checks": len(checks),
        "n_passed": int(sum(item["passed"] for item in checks)),
        "status": "pass",
        "checks": checks,
    }


def _rounding_bounds(cases: float, incidence: float) -> tuple[float, float]:
    half = 0.05
    low_rate = max(incidence - half, 1e-9)
    high_rate = incidence + half
    denom_high = cases / low_rate * 100000
    denom_low = cases / high_rate * 100000
    return denom_low, denom_high


def derive_age_groups(frame: pd.DataFrame, year: int) -> pd.DataFrame:
    case_col = f"cases_{year}"
    rate_col = f"incidence_{year}"
    male_col = f"male_{year}"
    female_col = f"female_{year}"
    indexed = frame.set_index("age_bin")
    rows = []
    for age_group, bins in GROUP_BINS.items():
        block = indexed.loc[bins]
        cases = float(block[case_col].sum())
        male = float(block[male_col].sum())
        female = float(block[female_col].sum())
        if len(bins) == 1:
            incidence = float(block[rate_col].iloc[0])
            source = "published_table_cell"
            denom = cases / incidence * 100000
            low = incidence - 0.05
            high = incidence + 0.05
        else:
            combined = combine_bins(
                pd.DataFrame({"cases": block[case_col].to_numpy(), "incidence": block[rate_col].to_numpy()})
            )
            incidence = float(combined["incidence"])
            denom = float(combined["recovered_denominator"])
            source = "derived_from_cases_and_recovered_denominator"
            denom_low = 0.0
            denom_high = 0.0
            for case_count, rate in zip(block[case_col], block[rate_col]):
                bound_low, bound_high = _rounding_bounds(float(case_count), float(rate))
                denom_low += bound_low
                denom_high += bound_high
            low = cases / denom_high * 100000
            high = cases / denom_low * 100000
        rows.append(
            {
                "year": year,
                "age_group": age_group,
                "cases_total": int(cases),
                "cases_male": int(male),
                "cases_female": int(female),
                "incidence_total": incidence,
                "incidence_rounding_low": low,
                "incidence_rounding_high": high,
                "incidence_male": pd.NA,
                "incidence_female": pd.NA,
                "recovered_denominator": denom,
                "incidence_source": source,
                "denominator_year": 2019,
                "source_table": "JNSKD_wave26_table3",
                "evidence_label": "[O]",
                "notes": "2019 and 2020 age rates in wave 26 table 3 both use the 2019 population denominator. Sex-specific incidence is not published in this table.",
            }
        )
    return pd.DataFrame(rows)


def parse_wave27_table2(text: str) -> pd.DataFrame:
    normalized = unicodedata.normalize("NFKC", text).replace("\u3000", " ")
    rows = []
    in_table = False
    for raw in normalized.splitlines():
        line = raw.strip()
        if line.startswith("総数") and "罹患率" in line and "男" in line:
            in_table = True
            continue
        if not in_table:
            continue
        if line.startswith("*罹患率") or line.startswith("［表２］") or line.startswith("［表2］"):
            break
        label = None
        rest = line
        if line.startswith("総数"):
            label = "総数"
            rest = re.sub(r"^総数\**", "", line).strip()
        else:
            match = re.match(r"^(\S+)\s+(.*)$", line)
            if not match:
                continue
            label = _norm_label(match.group(1))
            rest = match.group(2)
        numbers = re.findall(r"\d[\d,]*(?:\.\d+)?", rest)
        if len(numbers) < 12:
            continue
        values = [_parse_number(token) for token in numbers[:12]]
        rows.append(
            {
                "age_bin": label,
                "cases_both": values[0],
                "incidence_both": values[1],
                "male_both": values[2],
                "female_both": values[3],
                "cases_2021": values[4],
                "incidence_2021": values[5],
                "male_2021": values[6],
                "female_2021": values[7],
                "cases_2022": values[8],
                "incidence_2022": values[9],
                "male_2022": values[10],
                "female_2022": values[11],
            }
        )
    frame = pd.DataFrame(rows)
    if frame.empty:
        raise ValueError("wave27 table 2 was not parsed")
    return frame


WAVE27_BIN_MAP = {
    "0-2か月": "0-2か月",
    "3-5か月": "3-5か月",
    "6-8か月": "6-8か月",
    "9-11か月": "9-11か月",
    "12-14か月": "12-14か月",
    "15-17か月": "15-17か月",
    "18-20か月": "18-20か月",
    "21-23か月": "21-23か月",
    "2歳-2歳5か月": "24-29か月",
    "2歳6か月-11か月": "30-35か月",
    "3歳-3歳5か月": "36-41か月",
    "3歳6か月-11か月": "42-47か月",
    "4歳": "4歳",
    "5歳": "5歳",
    "6歳": "6歳",
    "7歳": "7歳",
    "8歳": "8歳",
    "9歳": "9歳",
    "10歳以上": "10歳以上",
}


def verify_wave27_table(frame: pd.DataFrame) -> dict:
    mapped = frame.copy()
    mapped["age_bin"] = mapped["age_bin"].map(lambda label: "総数" if label == "総数" else WAVE27_BIN_MAP.get(label, label))
    checks = []
    for row in mapped.itertuples(index=False):
        for year, cases, male, female in (
            ("both", row.cases_both, row.male_both, row.female_both),
            ("2021", row.cases_2021, row.male_2021, row.female_2021),
            ("2022", row.cases_2022, row.male_2022, row.female_2022),
        ):
            ok = abs((male + female) - cases) < 1e-9
            checks.append({"check": f"wave27_sex_sum_{row.age_bin}_{year}", "passed": ok})
            if not ok:
                raise ValueError(f"wave27 sex counts do not sum for {row.age_bin} {year}")
        ok = abs((row.cases_2021 + row.cases_2022) - row.cases_both) < 1e-9
        if not ok:
            raise ValueError(f"wave27 year cases do not sum for {row.age_bin}")
    bins = mapped.loc[mapped["age_bin"] != "総数"]
    total = mapped.loc[mapped["age_bin"] == "総数"].iloc[0]
    for column, expected in (("cases_2021", 11597), ("cases_2022", 10333), ("cases_both", 21930)):
        observed = float(total[column])
        if abs(observed - expected) > 1e-9 or abs(float(bins[column].sum()) - expected) > 1e-9:
            raise ValueError(f"wave27 {column} failed total check")
        checks.append({"check": f"wave27_{column}", "passed": True})
    peak = bins.loc[bins["age_bin"] == "9-11か月"].iloc[0]
    if abs(float(peak["incidence_2022"]) - 364.0) > 1e-9:
        raise ValueError("wave27 2022 9-11 month incidence does not match the published table anchor 364.0")
    narrative_2021 = 445.2
    table_2021 = float(peak["incidence_2021"])
    checks.append(
        {
            "check": "wave27_2021_9_11_narrative_vs_table",
            "passed": abs(table_2021 - narrative_2021) < 1e-9,
            "observed": table_2021,
            "expected_narrative": narrative_2021,
        }
    )
    return {"n_checks": len(checks), "status": "pass_with_recorded_discrepancy" if abs(table_2021 - 445.2) > 1e-9 else "pass", "checks": checks, "table": mapped}


def derive_wave27_infant_rows(frame: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for year in (2021, 2022):
        renamed = frame.rename(
            columns={
                f"cases_{year}": "cases_2019",
                f"incidence_{year}": "incidence_2019",
                f"male_{year}": "male_2019",
                f"female_{year}": "female_2019",
            }
        )
        derived = derive_age_groups(renamed, 2019)
        derived = derived.loc[derived["age_group"].isin(["0-5か月", "6-11か月"])].copy()
        derived["year"] = year
        derived["denominator_year"] = 2021
        derived["source_table"] = "JNSKD_wave27_table2"
        derived["notes"] = (
            "Wave 27 table 2 uses the 2021 population denominator for both 2021 and 2022. "
            "The narrative states the 2021 9-11 month rate is 445.2, while table 2 prints 445.8; the table cell is retained."
        )
        rows.append(derived)
    return pd.concat(rows, ignore_index=True)


def later_year_rows(age_2021_2024: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for row in age_2021_2024.itertuples(index=False):
        if row.age_group not in AGE_GROUPS and row.age_group != "全体(0-9歳)":
            continue
        rows.append(
            {
                "year": int(row.year),
                "age_group": row.age_group,
                "cases_total": pd.NA,
                "cases_male": pd.NA,
                "cases_female": pd.NA,
                "incidence_total": float(row.incidence_total),
                "incidence_rounding_low": float(row.incidence_total) - 0.05,
                "incidence_rounding_high": float(row.incidence_total) + 0.05,
                "incidence_male": float(row.incidence_male),
                "incidence_female": float(row.incidence_female),
                "recovered_denominator": pd.NA,
                "incidence_source": "published_table_cell",
                "denominator_year": pd.NA,
                "source_table": row.source_table,
                "evidence_label": row.evidence_label,
                "notes": "Published age-specific incidence from the 2023-24 survey table 6.",
            }
        )
    for year in (2023, 2024):
        for age_group in ("0-5か月", "6-11か月"):
            rows.append(
                {
                    "year": year,
                    "age_group": age_group,
                    "cases_total": pd.NA,
                    "cases_male": pd.NA,
                    "cases_female": pd.NA,
                    "incidence_total": pd.NA,
                    "incidence_rounding_low": pd.NA,
                    "incidence_rounding_high": pd.NA,
                    "incidence_male": pd.NA,
                    "incidence_female": pd.NA,
                    "recovered_denominator": pd.NA,
                    "incidence_source": "unidentifiable",
                    "denominator_year": pd.NA,
                    "source_table": "JNSKD_2023-24_table4",
                    "evidence_label": "[U]",
                    "notes": "The 2023-24 survey publishes month-age case counts for the combined two years, but not year-specific month-age incidence or denominators.",
                }
            )
    return pd.DataFrame(rows)


def build_overshoot_table(complete: pd.DataFrame, prior_rebound: pd.DataFrame) -> pd.DataFrame:
    prior = prior_rebound.loc[prior_rebound["age_group"] != "gradient_spearman"].set_index("age_group")
    rows = []
    for age_group in ["0歳", "1歳", "2歳", "3歳", "4歳", "5-9歳", "0-5か月", "6-11か月"]:
        base = complete.loc[(complete["year"] == 2019) & (complete["age_group"] == age_group)]
        later = complete.loc[(complete["year"].isin([2023, 2024])) & (complete["age_group"] == age_group)]
        baseline = float(base["incidence_total"].iloc[0]) if not base.empty else pd.NA
        low = float(base["incidence_rounding_low"].iloc[0]) if not base.empty else pd.NA
        high = float(base["incidence_rounding_high"].iloc[0]) if not base.empty else pd.NA
        declines = {}
        for year in (2020, 2021, 2022):
            year_row = complete.loc[(complete["year"] == year) & (complete["age_group"] == age_group)]
            if base.empty or year_row.empty or pd.isna(year_row["incidence_total"].iloc[0]):
                declines[year] = pd.NA
            else:
                declines[year] = (float(baseline) - float(year_row["incidence_total"].iloc[0])) / float(baseline)
        if base.empty or later["incidence_total"].isna().any() or len(later) != 2:
            rows.append(
                {
                    "age_group": age_group,
                    "incidence_2019": baseline,
                    "incidence_2019_rounding_low": low,
                    "incidence_2019_rounding_high": high,
                    "mean_2023_2024": pd.NA,
                    "overshoot_ratio": pd.NA,
                    "overshoot_class": "unidentifiable",
                    "rounding_robust": False,
                    "decline_2020": declines[2020],
                    "decline_2021": declines[2021],
                    "decline_2022": declines[2022],
                    "rebound_ratio_vs_2021_2022": pd.NA,
                    "judgment": "2023-2024 incidence for this age bin is unidentifiable from the published tables.",
                    "evidence_label": "[U]",
                    "notes": "Month-age incidence for 2023 and 2024 is not published. Declines versus 2019 are retained where 2020-2022 rates exist.",
                }
            )
            continue
        later_mean = float(later["incidence_total"].mean())
        ratio = later_mean / float(baseline)
        klass = overshoot_class(later_mean, float(baseline))
        robust = (later_mean > float(high)) or (later_mean <= float(low))
        prior_ratio = float(prior.loc[age_group, "rebound_ratio"]) if age_group in prior.index else pd.NA
        if klass == "exceeds_2019" and pd.notna(prior_ratio) and ratio < float(prior_ratio):
            judgment = (
                "2023-2024 mean exceeds the 2019 baseline, and the ratio versus 2019 is smaller than the rebound ratio versus 2021-2022."
            )
        elif klass == "exceeds_2019":
            judgment = "2023-2024 mean exceeds the 2019 baseline."
        else:
            judgment = "2023-2024 mean does not exceed the 2019 baseline."
        rows.append(
            {
                "age_group": age_group,
                "incidence_2019": baseline,
                "incidence_2019_rounding_low": low,
                "incidence_2019_rounding_high": high,
                "mean_2023_2024": later_mean,
                "overshoot_ratio": ratio,
                "overshoot_class": klass,
                "rounding_robust": bool(robust),
                "decline_2020": declines[2020],
                "decline_2021": declines[2021],
                "decline_2022": declines[2022],
                "rebound_ratio_vs_2021_2022": prior_ratio,
                "judgment": judgment,
                "evidence_label": "[O]",
                "notes": (
                    "Overshoot ratio is mean(2023, 2024) / 2019. Decline is (2019 - year) / 2019. "
                    "2020 age rates use the 2019 population. 2021-2024 year-group rates come from the later survey table and may use a different population year."
                ),
            }
        )
    return pd.DataFrame(rows)
