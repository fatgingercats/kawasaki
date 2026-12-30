import pandas as pd

from src.m2_spatiotemporal_panel.prefecture_year import (
    age_rebound_ratios,
    annual_pathogen_sums,
    canonical_prefecture_map,
    relative_change,
)
from src.m3_omics_forensics.metadata_audit import classify_geo_record
from src.m3_omics_forensics.scores import pathway_score, parse_sample_label


def test_prefecture_code_map_covers_47_and_compat_names():
    mapping = canonical_prefecture_map()
    assert len(mapping) == 47
    assert mapping[1] == "北海道"
    assert mapping[13] == "東京都"
    assert mapping[26] == "京都府"
    assert mapping[42] == "長崎県"


def test_dash_missing_reports_become_zero_in_annual_sum():
    panel = pd.DataFrame(
        [
            {"year": 2019, "week": 1, "prefecture": "東京都", "disease": "インフルエンザ", "reports": 10.0},
            {"year": 2019, "week": 2, "prefecture": "東京都", "disease": "インフルエンザ", "reports": None},
            {"year": 2019, "week": 1, "prefecture": "総数", "disease": "インフルエンザ", "reports": 99.0},
        ]
    )
    annual = annual_pathogen_sums(panel, years=[2019])
    row = annual.iloc[0]
    assert row["reports_sum"] == 10.0
    assert row["n_weeks"] == 2
    assert row["reports_weekly_mean"] == 5.0


def test_relative_change_and_age_rebound_ratio():
    assert relative_change(80, 100) == -0.2
    age = pd.DataFrame(
        [
            {"year": 2021, "age_group": "0歳", "incidence_total": 100.0},
            {"year": 2022, "age_group": "0歳", "incidence_total": 100.0},
            {"year": 2023, "age_group": "0歳", "incidence_total": 150.0},
            {"year": 2024, "age_group": "0歳", "incidence_total": 150.0},
            {"year": 2021, "age_group": "5-9歳", "incidence_total": 20.0},
            {"year": 2022, "age_group": "5-9歳", "incidence_total": 20.0},
            {"year": 2023, "age_group": "5-9歳", "incidence_total": 40.0},
            {"year": 2024, "age_group": "5-9歳", "incidence_total": 60.0},
        ]
    )
    out = age_rebound_ratios(age)
    zero = out.loc[out["age_group"] == "0歳"].iloc[0]
    older = out.loc[out["age_group"] == "5-9歳"].iloc[0]
    assert zero["rebound_ratio"] == 1.5
    assert older["rebound_ratio"] == 2.5


def test_geo_classifier_keeps_human_kd_and_drops_mouse_and_methylation():
    kd = classify_geo_record(
        {
            "accession": "GSE1",
            "taxon": "Homo sapiens",
            "title": "Kawasaki disease blood transcriptome",
            "summary": "acute Kawasaki disease",
            "gdstype": "Expression profiling by array",
        }
    )
    mouse = classify_geo_record(
        {
            "accession": "GSE2",
            "taxon": "Mus musculus",
            "title": "Kawasaki disease mouse model",
            "summary": "",
            "gdstype": "Expression profiling by high throughput sequencing",
        }
    )
    methyl = classify_geo_record(
        {
            "accession": "GSE3",
            "taxon": "Homo sapiens",
            "title": "MIS-C methylation",
            "summary": "multisystem inflammatory syndrome in children",
            "gdstype": "Methylation profiling by array",
        }
    )
    assert kd["include_for_expression"] is True
    assert mouse["include_for_expression"] is False
    assert methyl["include_for_expression"] is False


def test_pathway_score_ignores_labels_and_sample_label_tokens():
    expr = pd.DataFrame(
        {"S1": [1.0, 2.0, 3.0, 4.0, 5.0], "S2": [2.0, 3.0, 4.0, 5.0, 6.0], "S3": [5.0, 4.0, 3.0, 2.0, 1.0]},
        index=["G1", "G2", "G3", "G4", "G5"],
    )
    scores = pathway_score(expr, ["G1", "G2", "G3", "G4", "G5"], min_genes=5)
    assert set(scores) == {"S1", "S2", "S3"}
    assert parse_sample_label("diagnosis: Kawasaki disease; tissue: blood") == "KD"
    assert parse_sample_label("disease: MIS-C") == "MIS-C"
    assert parse_sample_label("healthy control child") == "healthy"
    assert parse_sample_label("viral infection") == "viral"
    assert parse_sample_label("bacterial infection") == "bacterial"
    assert parse_sample_label("follow-up sample") == "unlabeled"
    assert parse_sample_label("Febrile control (none-Kawasaki disease) patient; disease: Febrile control") == "unlabeled"
    assert parse_sample_label("category: Control; healthy control patient") == "healthy"
