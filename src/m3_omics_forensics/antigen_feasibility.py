from __future__ import annotations

import re


POLYA_TOKENS = ("polya", "poly-a", "poly a", "polyadenyl")
DEPLETION_TOKENS = ("ribosomal", "globin depletion", "ribo-deplet", "rrna depletion", "ribodeplet")
SINGLE_CELL_TOKENS = ("10x", "single cell", "single-cell", "chromium")


def library_class(*parts: str | None) -> str:
    explicit = [str(part).strip() for part in parts if str(part or "").strip()]
    if explicit and explicit[0].lower() in {"polya capture", "poly-a capture", "ribosomal/globin depletion"}:
        text = explicit[0].lower()
    else:
        text = " ".join(str(part or "") for part in parts).lower()
        if "cdna prep:" in text:
            text = text.split("cdna prep:", 1)[1].split("|", 1)[0]
    text = text.replace("ribosomal depletion was not performed", " ")
    text = text.replace("rrna depletion was not performed", " ")
    if any(token in text for token in SINGLE_CELL_TOKENS):
        return "single_cell"
    if any(token in text for token in DEPLETION_TOKENS):
        return "ribosomal_or_globin_depletion"
    if any(token in text for token in POLYA_TOKENS):
        return "polya"
    return "unreported"


def pathogen_boundary(library: str) -> str:
    if library in {"polya", "single_cell", "microarray"}:
        return "polyA_or_microarray_or_single_cell_cannot_support_absence_of_non_polyadenylated_organism"
    if library == "ribosomal_or_globin_depletion":
        return "depletion_library_can_be_screened_for_nonhuman_sequence_but_no_fastq_was_analyzed"
    return "library_unreported_pathogen_screen_boundary_unresolved"


def control_token(text: str | None) -> str:
    value = str(text or "").lower()
    if "afebrile" in value:
        return "afebrile_control"
    if any(token in value for token in ("febrile control", "fever control", "other febrile")) or re.search(r"\bfebrile\b", value):
        return "febrile_control"
    if any(token in value for token in ("healthy", "normal control")):
        return "healthy_control"
    if re.search(r"\bcontrol\b", value):
        return "control_token_undecoded"
    if re.search(r"\bnc\d*\b", value):
        return "nc_token_undecoded"
    if "mis-c" in value or "misc-c" in value or re.search(r"\bmisc\b", value):
        return "misc"
    if "kawasaki" in value or re.search(r"\bkd\b", value):
        return "kd"
    return "unclassified"


def study_mentions_kawasaki(*parts: str | None) -> bool:
    text = " ".join(str(part or "") for part in parts).lower()
    return "kawasaki" in text
