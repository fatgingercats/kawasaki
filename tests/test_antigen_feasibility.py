from src.m3_omics_forensics.antigen_feasibility import control_token, library_class, pathogen_boundary


def test_library_class_prefers_explicit_depletion_over_unreported():
    assert library_class("cdna prep: ribosomal/globin depletion") == "ribosomal_or_globin_depletion"
    assert library_class("cdna prep: polyA capture") == "polya"
    assert library_class("10x Chromium single cell") == "single_cell"
    assert library_class("RNA-Seq cDNA") == "unreported"


def test_nc_title_token_is_not_decoded_as_healthy_or_febrile():
    assert control_token("NC1") == "nc_token_undecoded"
    assert control_token("Febrile control") == "febrile_control"
    assert control_token("afebrile control 3") == "afebrile_control"
    assert "cannot_support_absence" in pathogen_boundary("polya")


def test_negated_ribosomal_depletion_is_not_classified_as_depletion():
    assert library_class("Ribosomal depletion was not performed.") == "unreported"
    assert library_class("polyA capture", "Ribosomal depletion, globin depletion or poly-A capture") == "polya"
    assert library_class("cdna prep: polyA capture | disease: MIS-C", "Ribosomal depletion, globin depletion or poly-A capture") == "polya"
