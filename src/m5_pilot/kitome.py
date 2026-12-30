from __future__ import annotations

KITOME_TOKENS = ("cutibacterium", "ralstonia", "sphingomonas", "phix174", "phi-x174", "phi x 174")
NON_PATHOGEN_TOKENS = ("homo sapiens", "synthetic construct", "unclassified", "root")


def gate_taxon(
    name: str,
    kd_detected: int,
    kd_prevalence: float,
    control_prevalence: float | None,
    has_control: bool,
) -> tuple[str, str]:
    lowered = str(name or "").lower()
    if any(token in lowered for token in NON_PATHOGEN_TOKENS) or lowered in {"", "na"}:
        return "kitome_or_background", "non_pathogen_or_unclassified"
    if any(token in lowered for token in KITOME_TOKENS):
        return "kitome_or_background", "named_kitome_or_vector"
    if kd_detected <= 2:
        return "kitome_or_background", "present_in_at_most_2_kd_samples"
    if has_control and control_prevalence is not None:
        if control_prevalence >= 0.5 and control_prevalence >= kd_prevalence:
            return "kitome_or_background", "common_in_controls"
    return "pass_kitome_gate", "not_gated"
