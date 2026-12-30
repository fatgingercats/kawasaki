import pandas as pd

from src.m5_pilot.kitome import gate_taxon
from src.m5_pilot.metadata import (
    drp006594_group,
    drp006594_molecule,
    library_gate_srp594059,
    sample_gse178491,
    srp594059_group,
)
from src.m3_omics_forensics.antigen_feasibility import control_token


def test_drp_afebrile_is_not_febrile_and_dna_rna_split():
    assert drp006594_group("serum microbiome DNA isolated from serum of afebrile control 2") == "afebrile"
    assert control_token("afebrile control 2") == "afebrile_control"
    assert drp006594_molecule("serum microbiome RNA isolated from serum of kawasaki disease patient 1") == "RNA"
    assert drp006594_molecule("serum microbiome DNA isolated from serum of kawasaki disease patient 1") == "DNA"


def test_nc_token_stays_undecoded():
    assert srp594059_group("NC1") == "NC"
    assert srp594059_group("KDCAL2") == "KDCAL"
    assert control_token("NC1") == "nc_token_undecoded"


def test_library_gate_requires_immunoglobulin_cdr3():
    ok, _ = library_gate_srp594059(
        "The CDR3 receptor repertoire in Kawasaki disease children",
        "The immunoglobulin heavy chain (IGH) CDR3 receptor repertoires",
    )
    assert ok
    bad, _ = library_gate_srp594059("plasma RNA-seq", "RANDOM GENOMIC library")
    assert not bad


def test_kitome_gates_named_contaminant_and_sparse_kd():
    gate, reason = gate_taxon("Cutibacterium acnes", 8, 0.8, 0.1, True)
    assert gate == "kitome_or_background"
    assert reason == "named_kitome_or_vector"
    gate, reason = gate_taxon("Examplevirus", 2, 0.2, 0.0, True)
    assert reason == "present_in_at_most_2_kd_samples"


def test_followup_collects_species_descendants(tmp_path):
    report = tmp_path / "kraken.report"
    report.write_text(
        "\n".join(
            [
                "0.04\t6\t0\tG\t11646\t                  Lentivirus",
                "0.04\t6\t0\tS\t3418648\t                    Lentivirus equinfane",
                "0.04\t6\t6\tS1\t11665\t                      Equine infectious anemia virus",
                "0.01\t1\t1\tS\t1985731\t                  Stubburvirus LKA1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    from src.m5_pilot.followup import descendant_taxids

    assert descendant_taxids(report, "3418648") == {"3418648", "11665"}
    assert "1985731" not in descendant_taxids(report, "11646")


def test_gse_sampling_is_deterministic():
    eligible = pd.DataFrame(
        {
            "run_accession": [f"R{i}" for i in range(40)],
            "group": ["KD"] * 20 + ["febrile_control"] * 20,
        }
    )
    first = sample_gse178491(eligible, seed=42, n=15)
    second = sample_gse178491(eligible, seed=42, n=15)
    assert first["run_accession"].tolist() == second["run_accession"].tolist()
    assert (first["group"] == "KD").sum() == 15
    assert (first["group"] == "febrile_control").sum() == 15
