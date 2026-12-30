import pandas as pd
import pytest

from src.m3_omics_forensics.confounder_audit import (
    age_adjusted_contrast,
    paired_axis_change,
)
from src.m4_secular_apc.wave26_age_baseline import (
    WAVE26_OFFSET,
    combine_bins,
    decode_wave26_text,
    overshoot_class,
    verify_wave26_mapping,
)


def _encode(text: str) -> str:
    return "".join(chr(ord(ch) + WAVE26_OFFSET) if 32 <= ord(ch) < 127 else ch for ch in text)


def test_wave26_offset_decodes_known_2019_tokens():
    encoded = _encode("2019 17,347 370.8")
    assert decode_wave26_text(encoded) == "2019 17,347 370.8"


def test_mapping_verification_rejects_anchor_mismatch():
    decoded = "2019 17,000 370.8\n2020 11,173 238.8\n"
    with pytest.raises(ValueError, match="anchor"):
        verify_wave26_mapping(decoded, anchors=["17,347", "370.8", "11,173", "238.8"])


def test_combined_incidence_uses_recovered_denominators_not_rate_average():
    bins = pd.DataFrame(
        [
            {"cases": 100, "incidence": 200.0},
            {"cases": 100, "incidence": 100.0},
        ]
    )
    combined = combine_bins(bins)
    assert combined["cases"] == 200
    assert combined["incidence"] == pytest.approx(200 / 1500 * 1000)
    assert combined["incidence"] != pytest.approx(150.0)


def test_overshoot_class_compares_with_2019_not_the_2021_trough():
    assert overshoot_class(later_mean=180.0, baseline_2019=165.4) == "exceeds_2019"
    assert overshoot_class(later_mean=165.4, baseline_2019=165.4) == "at_or_below_2019"
    assert overshoot_class(later_mean=150.0, baseline_2019=165.4) == "at_or_below_2019"


def test_age_adjusted_contrast_reports_group_coefficient_after_age():
    frame = pd.DataFrame(
        {
            "score": [1.0, 1.2, 0.8, 0.1, 0.0, -0.2, 2.0, 2.1, 1.9],
            "group": ["KD", "KD", "KD", "healthy", "healthy", "healthy", "KD", "KD", "KD"],
            "age_months": [10, 12, 11, 40, 42, 41, 50, 52, 51],
        }
    )
    result = age_adjusted_contrast(frame, left="KD", right="healthy")
    assert result["status"] == "estimated"
    assert result["n_left"] == 6
    assert result["n_right"] == 3
    assert result["beta_group"] > 0
    assert result["pval"] < 0.05


def test_paired_axis_change_uses_post_minus_pre_and_requires_pairs():
    frame = pd.DataFrame(
        {
            "pair_id": ["1", "1", "2", "2", "3", "3", "4", "4", "5", "5"],
            "phase": ["pre", "post"] * 5,
            "score": [1.0, 0.2, 0.8, 0.1, 1.1, 0.0, 0.9, 0.3, 1.2, 0.4],
        }
    )
    result = paired_axis_change(frame, pre="pre", post="post")
    assert result["n_pairs"] == 5
    assert result["median_post_minus_pre"] < 0
    assert result["direction"] == "decrease"
    assert result["status"] == "estimated"
