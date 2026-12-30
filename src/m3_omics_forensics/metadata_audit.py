from __future__ import annotations

import re

DISEASE_PATTERNS = (
    "kawasaki",
    "mucocutaneous lymph node syndrome",
    "mis-c",
    "multisystem inflammatory syndrome in children",
)


def _text(record: dict) -> str:
    return f"{record.get('title', '')} {record.get('summary', '')}".lower()


def classify_geo_record(record: dict) -> dict:
    text = _text(record)
    taxon = str(record.get("taxon") or "")
    gdstype = str(record.get("gdstype") or "")
    human = taxon == "Homo sapiens"
    disease_hit = any(pattern in text for pattern in DISEASE_PATTERNS)
    expression = any(
        token in gdstype.lower()
        for token in ("expression profiling by array", "expression profiling by high throughput sequencing", "other")
    ) and "methylation" not in gdstype.lower()
    reasons = []
    if not human:
        reasons.append("non_human")
    if not disease_hit:
        reasons.append("disease_term_absent")
    if not expression:
        reasons.append("not_expression_assay")
    title = str(record.get("title") or "")
    superseries = bool(re.search(r"superseries|diagnosis of kawasaki disease in children using host rna expression$", title, flags=re.I))
    if record.get("accession") == "GSE73464":
        superseries = True
        reasons.append("superseries_duplicate_of_component_series")
    include = human and disease_hit and expression and not superseries
    library = []
    for token, label in (
        ("polya", "polyA_mentioned"),
        ("poly(a)", "polyA_mentioned"),
        ("rrna", "rRNA_mentioned"),
        ("ribosom", "rRNA_mentioned"),
        ("single-cell", "single_cell_mentioned"),
        ("single cell", "single_cell_mentioned"),
        ("cell-free", "cell_free_mentioned"),
        ("microarray", "microarray_mentioned"),
    ):
        if token in text or token in gdstype.lower():
            library.append(label)
    tissue = "unreported_in_summary"
    for token in ("whole blood", "pbmc", "neutrophil", "plasma", "serum", "coronary", "endothelial", "monocyte"):
        if token in text:
            tissue = token
            break
    return {
        "accession": record.get("accession"),
        "taxon": taxon,
        "human": human,
        "disease_term_hit": disease_hit,
        "kd_term": ("kawasaki" in text) or ("mucocutaneous lymph node syndrome" in text),
        "misc_term": ("mis-c" in text) or ("multisystem inflammatory syndrome in children" in text),
        "gdstype": gdstype,
        "n_samples": record.get("n_samples"),
        "include_for_expression": include,
        "exclusion_reasons": ";".join(reasons),
        "library_clues": ";".join(sorted(set(library))) if library else "unreported_in_summary",
        "tissue_clue": tissue,
        "day_of_illness": "unreported_in_inventory_summary",
        "pre_ivig": "unreported_in_inventory_summary",
        "exogenous_detection_boundary": (
            "polyA_or_microarray_or_unreported_library_cannot_support_absence_of_non_polyadenylated_virus"
            if include
            else "not_applicable"
        ),
        "evidence_label": "[O]" if include else "[U]",
    }


def parse_sample_label(text: str) -> str:
    blob = (text or "").lower()
    hits = []
    if any(token in blob for token in ("mis-c", "misc", "multisystem inflammatory syndrome")):
        hits.append("MIS-C")
    negated_kd = any(token in blob for token in ("none-kawasaki", "non-kawasaki", "non kawasaki", "febrile control"))
    if (not negated_kd) and ("kawasaki" in blob or re.search(r"\bkd\b", blob) or re.search(r"\b(ckd|inkd)\b", blob)):
        hits.append("KD")
    if any(token in blob for token in ("healthy", "healthy control", "category: control", "diagnosis: healthy")):
        hits.append("healthy")
    if "viral" in blob or "virus" in blob or "definite viral" in blob:
        hits.append("viral")
    if "bacterial" in blob or "bacteria" in blob or "definite bacterial" in blob:
        hits.append("bacterial")
    unique = list(dict.fromkeys(hits))
    if len(unique) == 1:
        return unique[0]
    return "unlabeled"
