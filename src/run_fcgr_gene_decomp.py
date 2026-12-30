from __future__ import annotations

import pandas as pd

from src.common.paths import DATA_RAW, TABLES, ensure_directories
from src.m3_omics_forensics.confounder_audit import parse_matrix_fields
from scipy import stats

from src.m3_omics_forensics.fcgr_gene_decomp import (
    MARKERS,
    RATIO_NAME,
    TARGET_GENES,
    apply_fdr,
    coexpression_rows,
    gene_table,
    load_gse255555_symbols,
    load_microarray_symbols,
    load_symbol_candidates,
    expression_scale,
    marker_score,
    residualize_on_marker,
    to_log2_scale,
    _contrast_row,
)

GEO = DATA_RAW / "m3_omics" / "geo"
ANNOT = DATA_RAW / "m3_omics" / "platforms" / "GPL10558.annot.gz"
GENE2ENS = DATA_RAW / "m3_omics" / "ncbi_gene" / "gene2ensembl.gz"
GENEINFO = DATA_RAW / "m3_omics" / "ncbi_gene" / "Homo_sapiens.gene_info.gz"


def _labels_from_scores(accession: str) -> pd.Series:
    scores = pd.read_csv(TABLES / "m3_host_pathway_scores_and_subtypes.csv")
    sub = scores.loc[(scores["accession"] == accession) & (scores["axis"] == "fcg_receptor"), ["sample", "label"]]
    return sub.drop_duplicates("sample").set_index("sample")["label"]


def _align(expr: pd.DataFrame, labels: pd.Series) -> tuple[pd.DataFrame, pd.Series]:
    shared = [sample for sample in expr.columns if sample in labels.index]
    return expr.loc[:, shared], labels.loc[shared]


def run() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    candidates = load_symbol_candidates(GENE2ENS, GENEINFO)
    gse255555, mapping_audit = load_gse255555_symbols(GEO / "GSE255555_pedInflam_counts.csv.gz", candidates)
    matrices = {
        "GSE255555": gse255555,
        "GSE73461": load_microarray_symbols(GEO / "GSE73461_series_matrix.txt.gz", ANNOT),
        "GSE68004": load_microarray_symbols(GEO / "GSE68004_series_matrix.txt.gz", ANNOT),
        "GSE73463": load_microarray_symbols(GEO / "GSE73463_series_matrix.txt.gz", ANNOT),
    }
    presence = []
    contrast_rows = []
    coexpr = []
    for accession, expr in matrices.items():
        labels = _labels_from_scores(accession)
        expr, labels = _align(expr, labels)
        scale = "linear_or_count" if accession == "GSE255555" else expression_scale(expr.loc[[gene for gene in TARGET_GENES if gene in expr.index]])
        table = gene_table(expr, scale=scale)
        markers = marker_score(expr, scale=scale)
        zero_frac = float((expr.loc["FCGR2B"] == 0).mean()) if "FCGR2B" in expr.index else None
        for gene in TARGET_GENES + [RATIO_NAME]:
            raw = expr.loc[gene] if gene in expr.index else None
            presence.append(
                {
                    "accession": accession,
                    "feature": gene,
                    "present": gene in table.columns and table[gene].notna().any(),
                    "n_samples": int(len(table)),
                    "n_missing": int(raw.isna().sum()) if raw is not None else None,
                    "n_le_minus_one": int((raw <= -1).sum()) if raw is not None else None,
                    "expression_scale": scale,
                    "fcgr2b_zero_fraction": zero_frac,
                    "evidence_label": "[O]" if gene in table.columns else "[U]",
                }
            )
        contrasts = []
        if accession == "GSE255555":
            contrasts = [("KD", "MIS-C", "KD_vs_MIS-C", labels), ("KD", "viral", "KD_vs_viral", labels)]
        elif accession == "GSE73461":
            contrasts = [("KD", "viral", "KD_vs_viral", labels)]
        elif accession == "GSE68004":
            meta = parse_matrix_fields(GEO / "GSE68004_series_matrix.txt.gz")
            condition = meta.set_index("sample_id")["final condition"]
            sensitivity = labels.copy()
            sensitivity.loc[condition.reindex(sensitivity.index).eq("HAdV")] = "viral"
            sensitivity.loc[condition.reindex(sensitivity.index).eq("GAS")] = "bacterial"
            contrasts = [
                ("KD", "viral", "KD_vs_viral_locked", labels),
                ("KD", "viral", "KD_vs_HAdV_sensitivity", sensitivity),
            ]
        elif accession == "GSE73463":
            meta = parse_matrix_fields(GEO / "GSE73463_series_matrix.txt.gz")
            phase = meta.set_index("sample_id")["dataset"].map(
                {"validation - acute": "acute", "validation - conv": "convalescent"}
            )
            contrasts = [("acute", "convalescent", "acute_vs_convalescent", phase.reindex(labels.index))]

        for left, right, contrast, contrast_labels in contrasts:
            for feature in TARGET_GENES + [RATIO_NAME]:
                raw = {
                    "accession": accession,
                    "contrast": contrast,
                    "feature": feature,
                    "layer": "raw_log2p1" if feature != RATIO_NAME else "raw_ratio",
                    "n_left": int((contrast_labels == left).sum()),
                    "n_right": int((contrast_labels == right).sum()),
                }
                if feature not in table.columns:
                    contrast_rows.append({**raw, "status": "unidentifiable", "evidence_label": "[U]", "notes": "feature absent from the local matrix"})
                    continue
                values = table[feature] if feature == RATIO_NAME else pd.Series(to_log2_scale(table[feature], scale), index=table.index)
                result = _contrast_row(values, contrast_labels, left, right)
                contrast_rows.append(
                    {
                        **raw,
                        **result,
                        "evidence_label": "[O]" if result["status"] == "estimated" else "[U]",
                        "notes": f"Mann-Whitney on {scale}; linear and count matrices use log2(expression+1), already-log2 matrices are left unchanged. Ratio is mean activating log2 minus FCGR2B log2.",
                    }
                )
                residual = residualize_on_marker(values, markers)
                resid = _contrast_row(residual, contrast_labels, left, right)
                contrast_rows.append(
                    {
                        **raw,
                        "layer": "composition_residual",
                        **resid,
                        "evidence_label": "[O]" if resid["status"] == "estimated" else "[U]",
                        "notes": "Residual after OLS on the within-cohort marker score of CSF3R, S100A8, S100A9, and CD14. FCGR3B is excluded from the marker score.",
                    }
                )
        coexpr.extend(coexpression_rows(table, labels, accession))

        if accession == "GSE73463":
            meta = parse_matrix_fields(GEO / "GSE73463_series_matrix.txt.gz")
            pair = meta.set_index("sample_id")
            pair["pair_id"] = pair["title"].str.replace(r"[AC]$", "", regex=True)
            pair["phase"] = pair["dataset"].map({"validation - acute": "acute", "validation - conv": "convalescent"})
            for feature in TARGET_GENES + [RATIO_NAME]:
                if feature not in table.columns:
                    continue
                values = table[feature] if feature == RATIO_NAME else pd.Series(to_log2_scale(table[feature], scale), index=table.index)
                wide = pd.DataFrame({"value": values, "pair_id": pair["pair_id"], "phase": pair["phase"]}).dropna()
                pivot = wide.pivot_table(index="pair_id", columns="phase", values="value", aggfunc="first").dropna()
                row = {
                    "accession": accession,
                    "contrast": "acute_vs_convalescent_paired",
                    "feature": feature,
                    "layer": "paired_log2p1" if feature != RATIO_NAME else "paired_ratio",
                    "n_left": int(len(pivot)),
                    "n_right": int(len(pivot)),
                    "median_left": float(pivot["acute"].median()) if len(pivot) else None,
                    "median_right": float(pivot["convalescent"].median()) if len(pivot) else None,
                    "median_diff": float((pivot["acute"] - pivot["convalescent"]).median()) if len(pivot) else None,
                    "statistic": None,
                    "pval": None,
                    "status": "unidentifiable",
                    "evidence_label": "[U]",
                    "notes": "Paired Wilcoxon on exact acute/convalescent titles. This is not an IVIG contrast.",
                }
                if len(pivot) >= 5:
                    stat = stats.wilcoxon(pivot["acute"], pivot["convalescent"])
                    row.update({"statistic": float(stat.statistic), "pval": float(stat.pvalue), "status": "estimated", "evidence_label": "[O]"})
                contrast_rows.append(row)

    # Marker residual rows stay in the table, but the four marker genes are excluded from residual FDR.
    # Residualizing a marker on a score that contains that marker is circular.
    fdr_rows = [
        row
        for row in contrast_rows
        if not (row.get("layer") == "composition_residual" and row.get("feature") in MARKERS)
    ]
    apply_fdr(fdr_rows, ["accession", "contrast", "layer"])
    for row in contrast_rows:
        if row.get("layer") == "composition_residual" and row.get("feature") in MARKERS:
            row["fdr_q"] = None
            row["fdr_significant"] = False
            row["notes"] = (row.get("notes") or "") + " Marker residual FDR is omitted because the marker score contains this gene."
    contrasts = pd.DataFrame(contrast_rows)
    coexpr_frame = pd.DataFrame(apply_fdr(coexpr, ["accession", "group"]))
    presence_frame = pd.DataFrame(presence)
    mapping_frame = pd.DataFrame(mapping_audit)
    return contrasts, coexpr_frame, presence_frame, mapping_frame


def np_log(series: pd.Series) -> pd.Series:
    import numpy as np

    from src.m3_omics_forensics.fcgr_gene_decomp import log2p1

    return pd.Series(log2p1(series.astype(float)), index=series.index)


def main() -> None:
    ensure_directories()
    contrasts, coexpr, presence, mapping = run()
    contrasts.to_csv(TABLES / "m3_fcgr_gene_contrasts.csv", index=False)
    coexpr.to_csv(TABLES / "m3_fcgr_ratio_coexpression.csv", index=False)
    presence.to_csv(TABLES / "m3_fcgr_gene_presence.csv", index=False)
    mapping.to_csv(TABLES / "m3_fcgr_symbol_collision_audit.csv", index=False)


if __name__ == "__main__":
    main()
