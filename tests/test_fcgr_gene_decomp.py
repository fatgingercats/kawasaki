import numpy as np
import pandas as pd

from src.m3_omics_forensics.fcgr_gene_decomp import (
    activating_inhibitory_log_ratio,
    expression_scale,
    prefer_symbol,
    residualize_on_marker,
    to_log2_scale,
)


def test_log_ratio_uses_activating_mean_minus_inhibitory_on_log2p1_scale():
    frame = pd.DataFrame(
        {
            "FCGR1A": [7.0, 3.0],
            "FCGR2A": [7.0, 3.0],
            "FCGR3A": [7.0, 3.0],
            "FCGR3B": [7.0, 3.0],
            "FCGR2B": [1.0, 1.0],
        }
    )
    ratio = activating_inhibitory_log_ratio(frame)
    expected = np.log2(7.0 + 1.0) - np.log2(1.0 + 1.0)
    assert ratio.iloc[0] == expected
    assert ratio.iloc[1] == np.log2(3.0 + 1.0) - np.log2(1.0 + 1.0)


def test_symbol_collision_keeps_requested_protein_coding_gene():
    chosen = prefer_symbol(
        ensembl_id="ENSG00000197943",
        candidates=["LOC105369213", "PLCG2"],
        requested={"PLCG2", "FCGR2B"},
    )
    assert chosen == "PLCG2"


def test_already_log2_matrix_is_not_transformed_again():
    frame = pd.DataFrame({"FCGR2A": [11.4, 10.9], "FCGR2B": [8.4, 8.1]})
    assert expression_scale(frame) == "already_log2"
    assert list(to_log2_scale(frame["FCGR2A"], "already_log2")) == [11.4, 10.9]


def test_marker_residual_removes_a_pure_composition_shift():
    marker = pd.Series([0.0, 0.2, 0.1, 3.0, 3.2, 2.8])
    gene = marker * 2.0 + 1.0
    residual = residualize_on_marker(gene, marker)
    assert float(residual.abs().max()) < 1e-8
