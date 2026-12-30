import numpy as np
import pandas as pd

from src.m3_omics_forensics.fcgr_cellcomp_audit import (
    activating_fcgr_score,
    coefficient_attenuation,
    decode_gse63881_phenotype,
    deposited_scale,
)
from src.m3_omics_forensics.clinical_outcome_labels import (
    gse18606_acute_ivig_label,
    gse48498_pretreatment_ivig_label,
)


def test_activating_score_means_available_log_genes_and_records_missing_fcgr1a():
    frame = pd.DataFrame(
        {
            "FCGR2A": [3.0, 7.0],
            "FCGR3A": [3.0, 7.0],
            "FCGR3B": [3.0, 7.0],
        }
    )
    score, present = activating_fcgr_score(frame, scale="linear_or_count")
    assert present == ["FCGR2A", "FCGR3A", "FCGR3B"]
    assert score.iloc[0] == __import__("numpy").log2(4.0)


def test_already_log2_matrix_with_negative_minimum_is_not_centered():
    frame = pd.DataFrame({"FCGR2A": [6.2, 8.1], "FCGR2B": [-1.4, 7.0]})
    assert deposited_scale(frame) == "already_log2"


def test_activating_score_is_missing_when_every_activating_gene_is_missing():
    frame = pd.DataFrame({"FCGR2A": [np.nan], "FCGR3A": [np.nan], "FCGR3B": [np.nan]})
    score, present = activating_fcgr_score(frame, scale="already_log2")
    assert present == ["FCGR2A", "FCGR3A", "FCGR3B"]
    assert np.isnan(score.iloc[0])


def test_centered_microarray_values_are_not_log_transformed():
    frame = pd.DataFrame({"FCGR2A": [-1.2, 0.4], "FCGR2B": [-0.3, 0.1]})
    assert deposited_scale(frame) == "deposited_normalized"


def test_linear_intensity_matrix_with_a_few_negative_probes_stays_linear():
    frame = pd.DataFrame({"FCGR2A": [2300.0, 1800.0], "ITPKC": [-2.0, 40.0]})
    assert deposited_scale(frame) == "linear_or_count"


def test_coefficient_attenuation_is_one_minus_adjusted_over_unadjusted():
    assert coefficient_attenuation(2.0, 0.5) == 0.75
    assert coefficient_attenuation(0.0, 0.5) is None


def test_gse63881_ofi_stays_unlabeled_until_decoded():
    assert decode_gse63881_phenotype("OFI", ofi_meaning=None) == "unlabeled"
    assert decode_gse63881_phenotype("Mild", ofi_meaning=None) == "KD"
    assert decode_gse63881_phenotype("OFI", ofi_meaning="other_febrile_illness") == "febrile_control"


def test_clinical_labels_use_only_explicit_acute_or_pretreatment_tokens():
    assert gse18606_acute_ivig_label("IVIG non responder_Acute") == "IVIG_resistant"
    assert gse18606_acute_ivig_label("IVIG responder_Acute") == "IVIG_responsive"
    assert gse18606_acute_ivig_label("IVIG responder_after IVIG") == "unlabeled"
    assert gse48498_pretreatment_ivig_label("untreated (pre-IFX treatment)") == "IVIG_resistant"
    assert gse48498_pretreatment_ivig_label("untreated (pre-IVIG treatment)") == "IVIG_responsive"
    assert gse48498_pretreatment_ivig_label("IVIG") == "unlabeled"
