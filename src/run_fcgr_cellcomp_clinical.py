from __future__ import annotations

import json

import pandas as pd
from scipy import stats

from src.common.paths import DATA_RAW, TABLES, ensure_directories
from src.common.stats import benjamini_hochberg
from src.m3_omics_forensics.clinical_outcome_labels import (
    gse18606_acute_ivig_label,
    gse48498_pretreatment_ivig_label,
)
from src.m3_omics_forensics.confounder_audit import parse_matrix_fields
from src.m3_omics_forensics.fcgr_cellcomp_audit import (
    MONOCYTE_MARKERS,
    NEUTROPHIL_MARKERS,
    PANEL_GENES,
    SCORE_FEATURES,
    add_fcgr_scores,
    coefficient_attenuation,
    decode_gse63881_phenotype,
    deposited_scale,
    marker_mean,
    ols_group_coefficient,
    transform_values,
)
from src.m3_omics_forensics.fcgr_gene_decomp import (
    load_gse255555_symbols,
    load_microarray_symbols,
    load_symbol_candidates,
)
from src.m3_omics_forensics.matrix_io import collapse_to_symbols, load_gpl_symbol_map, parse_series_matrix
from src.m3_omics_forensics.scores import mannwhitney_contrast, pathway_score

GEO = DATA_RAW / "m3_omics" / "geo"
ANNOT = DATA_RAW / "m3_omics" / "platforms"
GENE2ENS = DATA_RAW / "m3_omics" / "ncbi_gene" / "gene2ensembl.gz"
GENEINFO = DATA_RAW / "m3_omics" / "ncbi_gene" / "Homo_sapiens.gene_info.gz"
AXES = [
    "ifn_type_i",
    "ifn_type_ii",
    "ifn_type_iii",
    "rig_mda5",
    "cgas_sting",
    "fcg_receptor",
    "complement",
    "il1",
    "neutrophil",
    "endothelial_calcium",
]


def _score_labels(accession: str) -> pd.Series:
    scores = pd.read_csv(TABLES / "m3_host_pathway_scores_and_subtypes.csv")
    sub = scores.loc[(scores["accession"] == accession) & (scores["axis"] == "fcg_receptor"), ["sample", "label"]]
    return sub.drop_duplicates("sample").set_index("sample")["label"]


def _gpl_symbols(accession: str, platform: str) -> pd.DataFrame:
    parsed = parse_series_matrix(GEO / f"{accession}_series_matrix.txt.gz")
    gpl = load_gpl_symbol_map(ANNOT / f"{platform}.annot.gz")
    symbols = collapse_to_symbols(parsed["expression"], gpl)
    symbols.columns = [str(col).strip('"') for col in symbols.columns]
    return symbols


def _sample_table(expr: pd.DataFrame, scale: str) -> pd.DataFrame:
    rows = {}
    for gene in set(PANEL_GENES + NEUTROPHIL_MARKERS + MONOCYTE_MARKERS):
        if gene in expr.index:
            rows[gene] = expr.loc[gene].astype(float)
    table = pd.DataFrame(rows)
    return add_fcgr_scores(table, scale)


def _feature_series(table: pd.DataFrame, feature: str) -> pd.Series:
    if feature in {"activating_fcgr_score", "activating_minus_inhibitory_fcgr"}:
        return table[feature]
    if feature == "FCGR2B":
        return table["FCGR2B_transformed"]
    return table[f"{feature}_transformed"]


def _apply_fdr(rows: list[dict], keys: list[str], p_field: str = "pval", q_field: str = "fdr_q", flag: str = "fdr_significant") -> None:
    groups: dict[tuple, list[int]] = {}
    for index, row in enumerate(rows):
        row[q_field] = None
        row[flag] = False
        if row.get(p_field) is None or row.get("status") != "estimated":
            continue
        groups.setdefault(tuple(row.get(key) for key in keys), []).append(index)
    for indices in groups.values():
        qvals = benjamini_hochberg([rows[index][p_field] for index in indices])
        for index, qval in zip(indices, qvals):
            rows[index][q_field] = qval
            rows[index][flag] = bool(qval < 0.05)


def _paired_post_pre(table: pd.DataFrame, feature: str) -> dict:
    values = _feature_series(table, feature)
    pairs = []
    for sample, value in values.items():
        text = str(sample)
        if text.startswith("pre-IVIG"):
            pair = text.replace("pre-IVIG", "")
            post = values.get(f"post-IVIG{pair}")
            if pd.notna(value) and pd.notna(post):
                pairs.append((float(post), float(value)))
    if len(pairs) < 5:
        return {"n_pairs": len(pairs), "median_diff": None, "pval": None, "status": "unidentifiable"}
    post = [item[0] for item in pairs]
    pre = [item[1] for item in pairs]
    stat = stats.wilcoxon(post, pre)
    diffs = [a - b for a, b in pairs]
    return {
        "n_pairs": len(pairs),
        "median_left": float(pd.Series(post).median()),
        "median_right": float(pd.Series(pre).median()),
        "median_diff": float(pd.Series(diffs).median()),
        "statistic": float(stat.statistic),
        "pval": float(stat.pvalue),
        "status": "estimated",
    }


def build_gene_audit() -> pd.DataFrame:
    candidates = load_symbol_candidates(GENE2ENS, GENEINFO)
    matrices = {
        "GSE255555": load_gse255555_symbols(GEO / "GSE255555_pedInflam_counts.csv.gz", candidates)[0],
        "GSE73461": load_microarray_symbols(GEO / "GSE73461_series_matrix.txt.gz", ANNOT / "GPL10558.annot.gz"),
        "GSE68004": load_microarray_symbols(GEO / "GSE68004_series_matrix.txt.gz", ANNOT / "GPL10558.annot.gz"),
        "GSE73463": load_microarray_symbols(GEO / "GSE73463_series_matrix.txt.gz", ANNOT / "GPL10558.annot.gz"),
    }
    fpkm = pd.read_csv(GEO / "GSE345987_GSE345987_FPKM_anno_allsamples_02.txt.gz", sep="\t")
    fpkm = fpkm.set_index("id")
    matrices["GSE345987"] = fpkm.apply(pd.to_numeric, errors="coerce")

    rows = []
    for accession, expr in matrices.items():
        scale = deposited_scale(expr)
        table = _sample_table(expr, scale)
        neut = marker_mean(expr, NEUTROPHIL_MARKERS, scale)
        mono = marker_mean(expr, MONOCYTE_MARKERS, scale)
        present_activating = [gene for gene in ["FCGR1A", "FCGR2A", "FCGR3A", "FCGR3B"] if gene in expr.index]
        analyte = {
            "GSE255555": "plasma_cell_free_RNA_marker_scores_are_not_blood_cell_proportions",
            "GSE345987": "sorted_neutrophil_FPKM_marker_scores_are_not_whole_blood_proportions",
        }.get(accession, "whole_blood_or_cellular_matrix")

        contrasts = []
        if accession in {"GSE255555", "GSE73461", "GSE68004"}:
            labels = _score_labels(accession)
            shared = [sample for sample in table.index if sample in labels.index]
            table = table.loc[shared]
            labels = labels.loc[shared]
            neut = neut.reindex(shared)
            mono = mono.reindex(shared)
            if accession == "GSE255555":
                contrasts = [("KD", "MIS-C", "KD_vs_MIS-C", labels), ("KD", "viral", "KD_vs_viral", labels), ("KD", "bacterial", "KD_vs_bacterial", labels)]
            elif accession == "GSE73461":
                contrasts = [("KD", "viral", "KD_vs_viral", labels), ("KD", "bacterial", "KD_vs_bacterial", labels)]
            else:
                contrasts = [("KD", "viral", "KD_vs_viral_locked", labels), ("KD", "bacterial", "KD_vs_bacterial_locked", labels)]
        elif accession == "GSE73463":
            meta = parse_matrix_fields(GEO / "GSE73463_series_matrix.txt.gz")
            phase = meta.set_index("sample_id")["dataset"].map({"validation - acute": "acute", "validation - conv": "convalescent"})
            shared = [sample for sample in table.index if sample in phase.index]
            table = table.loc[shared]
            labels = phase.loc[shared]
            neut = neut.reindex(shared)
            mono = mono.reindex(shared)
            contrasts = [("convalescent", "acute", "convalescent_vs_acute", labels)]
        else:
            labels = pd.Series(
                ["post_IVIG" if str(sample).startswith("post-IVIG") else "pre_IVIG" if str(sample).startswith("pre-IVIG") else "other" for sample in table.index],
                index=table.index,
            )
            keep = labels.isin(["post_IVIG", "pre_IVIG"])
            table = table.loc[keep]
            labels = labels.loc[keep]
            neut = neut.reindex(table.index)
            mono = mono.reindex(table.index)
            contrasts = [("post_IVIG", "pre_IVIG", "post_IVIG_vs_pre_IVIG", labels)]

        features = PANEL_GENES + ["activating_fcgr_score", "activating_minus_inhibitory_fcgr"]
        for left, right, contrast, contrast_labels in contrasts:
            for feature in features:
                base = {
                    "record_type": "gene_contrast",
                    "accession": accession,
                    "contrast": contrast,
                    "feature": feature,
                    "scale": scale,
                    "activating_genes_present": ";".join(present_activating),
                    "analyte_boundary": analyte,
                    "n_left_labeled": int((contrast_labels == left).sum()),
                    "n_right_labeled": int((contrast_labels == right).sum()),
                }
                missing_gene = feature in PANEL_GENES and feature not in table.columns
                if missing_gene or (feature != "FCGR2B" and feature not in table.columns and feature not in SCORE_FEATURES):
                    rows.append({**base, "status": "unidentifiable", "evidence_label": "[U]", "notes": "feature absent from the local matrix"})
                    continue
                if feature in PANEL_GENES and feature not in table.columns:
                    rows.append({**base, "status": "unidentifiable", "evidence_label": "[U]", "notes": "feature absent from the local matrix"})
                    continue
                values = _feature_series(table, feature if feature != "FCGR2B" else "FCGR2B")
                result = mannwhitney_contrast(values, contrast_labels, left, right)
                median_diff = None
                if result["median_left"] is not None and result["median_right"] is not None:
                    median_diff = result["median_left"] - result["median_right"]
                rows.append(
                    {
                        **base,
                        **result,
                        "median_diff": median_diff,
                        "evidence_label": "[O]" if result["status"] == "estimated" else "[U]",
                        "notes": "Mann-Whitney on the cohort-specific transformed or deposited scale. Left minus right.",
                    }
                )
                if accession == "GSE345987" and feature in features:
                    paired = _paired_post_pre(table, feature if feature != "FCGR2B" else "FCGR2B")
                    rows.append(
                        {
                            **base,
                            "record_type": "paired_gene_contrast",
                            "contrast": "post_IVIG_vs_pre_IVIG_paired",
                            **paired,
                            "n_left": paired.get("n_pairs"),
                            "n_right": paired.get("n_pairs"),
                            "evidence_label": "[O]" if paired["status"] == "estimated" else "[U]",
                            "notes": "Paired Wilcoxon, post-IVIG minus pre-IVIG. Five CAA neutrophil pairs.",
                        }
                    )

            if contrast in {"KD_vs_MIS-C", "KD_vs_viral", "KD_vs_bacterial"}:
                covariates = pd.DataFrame({"neutrophil_marker_score": neut, "monocyte_marker_score": mono})
                for feature in features:
                    base = {
                        "record_type": "cellcomp_regression",
                        "accession": accession,
                        "contrast": contrast,
                        "feature": feature,
                        "scale": scale,
                        "activating_genes_present": ";".join(present_activating),
                        "analyte_boundary": analyte,
                    }
                    if feature in PANEL_GENES and feature not in table.columns:
                        rows.append({**base, "status": "unidentifiable", "evidence_label": "[U]", "notes": "feature absent"})
                        continue
                    values = _feature_series(table, feature if feature != "FCGR2B" else "FCGR2B")
                    pair_labels = contrast_labels.where(contrast_labels.isin([left, right]))
                    unadj = ols_group_coefficient(values, pair_labels, left)
                    adj = ols_group_coefficient(values, pair_labels, left, covariates)
                    attenuation = coefficient_attenuation(unadj.get("beta"), adj.get("beta"))
                    status = "estimated" if unadj.get("status") == "estimated" and adj.get("status") == "estimated" else "unidentifiable"
                    rows.append(
                        {
                            **base,
                            "n_left": unadj.get("n_left"),
                            "n_right": unadj.get("n_right"),
                            "beta_unadjusted": unadj.get("beta"),
                            "p_unadjusted": unadj.get("pval"),
                            "beta_adjusted": adj.get("beta"),
                            "p_adjusted": adj.get("pval"),
                            "attenuation": attenuation,
                            "status": status,
                            "evidence_label": "[O]" if status == "estimated" else "[U]",
                            "notes": "OLS coefficient for the left group. Adjusted model includes neutrophil and monocyte marker scores. Attenuation = 1 - beta_adjusted/beta_unadjusted.",
                        }
                    )

        if accession == "GSE345987":
            rows.append(
                {
                    "record_type": "cellcomp_boundary",
                    "accession": accession,
                    "contrast": "post_IVIG_vs_pre_IVIG",
                    "feature": "peripheral_cell_proportion",
                    "status": "unidentifiable",
                    "evidence_label": "[U]",
                    "analyte_boundary": analyte,
                    "notes": "Sorted neutrophil RNA cannot test whether a whole-blood Fc receptor difference is caused by neutrophil or monocyte proportion.",
                }
            )
        if accession == "GSE255555":
            rows.append(
                {
                    "record_type": "cellcomp_boundary",
                    "accession": accession,
                    "contrast": "KD_vs_MIS-C;KD_vs_viral",
                    "feature": "peripheral_cell_proportion",
                    "status": "estimated",
                    "evidence_label": "[O]",
                    "analyte_boundary": analyte,
                    "notes": "Marker regression is reported, but plasma cell-free RNA marker scores are not direct measurements of circulating cell proportions.",
                }
            )

    _apply_fdr([row for row in rows if row.get("record_type") == "gene_contrast"], ["accession", "contrast"])
    # paired rows use their own family
    paired_rows = [row for row in rows if row.get("record_type") == "paired_gene_contrast"]
    _apply_fdr(paired_rows, ["accession", "contrast"])
    for row in rows:
        if row.get("record_type") == "cellcomp_regression" and row.get("status") == "estimated":
            row["pval"] = row.get("p_adjusted")
    _apply_fdr([row for row in rows if row.get("record_type") == "cellcomp_regression"], ["accession", "contrast"], p_field="p_unadjusted", q_field="fdr_q_unadjusted", flag="fdr_significant_unadjusted")
    _apply_fdr([row for row in rows if row.get("record_type") == "cellcomp_regression"], ["accession", "contrast"], p_field="p_adjusted", q_field="fdr_q_adjusted", flag="fdr_significant_adjusted")
    return pd.DataFrame(rows)


def _clinical_matrix(accession: str, platform: str) -> pd.DataFrame:
    return _gpl_symbols(accession, platform)


def build_clinical() -> pd.DataFrame:
    gene_sets = json.loads((DATA_RAW / "m3_omics" / "reactome" / "gene_sets_locked.json").read_text())
    rows = []
    cohorts = []

    expr = _clinical_matrix("GSE18606", "GPL6480")
    meta = parse_matrix_fields(GEO / "GSE18606_series_matrix.txt.gz")
    labels = meta.set_index("sample_id")["treatment_category"].map(gse18606_acute_ivig_label)
    cohorts.append(("GSE18606", expr, labels, "IVIG_resistant", "IVIG_responsive", "IVIG_resistant_vs_responsive_acute", "GPL6480 lacks FCGR1A; activating score uses the activating genes present."))

    expr = _clinical_matrix("GSE48498", "GPL570")
    meta = parse_matrix_fields(GEO / "GSE48498_series_matrix.txt.gz")
    labels = meta.set_index("sample_id")["treatment"].map(gse48498_pretreatment_ivig_label)
    cohorts.append(("GSE48498", expr, labels, "IVIG_resistant", "IVIG_responsive", "IVIG_resistant_vs_responsive_pretreatment", "pre-IFX samples are the IVIG-resistant arm; post-treatment samples are excluded."))

    # OFI remains undecoded after GEO SOFT, sample records, and the source paper.
    meta = parse_matrix_fields(GEO / "GSE63881_series_matrix.txt.gz")
    decoded = meta["phenotype"].map(lambda value: decode_gse63881_phenotype(value, None))
    rows.append(
        {
            "accession": "GSE63881",
            "outcome": "IVIG_and_CAL",
            "feature": "label_decode",
            "n_left": int((meta["phenotype"] == "OFI").sum()),
            "n_right": int(meta["phenotype"].isin(["Mild", "Moderate", "Severe"]).sum()),
            "status": "unidentifiable",
            "evidence_label": "[U]",
            "notes": "phenotype OFI is undefined in GEO SOFT and sample records. The source paper analyzed 146 acute KD samples and used external infection controls, while the local matrix has 171 acute samples and OFI/Mild/Moderate/Severe tokens. Outcome tests are not run on an undecoded mixture.",
            "decoded_unlabeled": int((decoded == "unlabeled").sum()),
        }
    )
    rows.append(
        {
            "accession": "GSE237851",
            "outcome": "CAL_vs_nonCAL",
            "feature": "matrix_coverage",
            "status": "unidentifiable",
            "evidence_label": "[U]",
            "notes": "Local processed matrix contains only KD-CALs count columns. GEO metadata lists KD-nCALs samples, and the supplementary index lists a second processed file that is not local. No large download was added.",
        }
    )
    rows.append(
        {
            "accession": "GSE73463",
            "outcome": "IVIG_and_CAL",
            "feature": "label_audit",
            "status": "unidentifiable",
            "evidence_label": "[U]",
            "notes": "GSE73463 metadata has acute and convalescent labels only. IVIG resistance and CAL/CAA are absent.",
        }
    )

    for accession, expr, labels, left, right, outcome, note in cohorts:
        scale = deposited_scale(expr)
        shared = [sample for sample in expr.columns if sample in labels.index]
        expr = expr.loc[:, shared]
        labels = labels.loc[shared]
        table = _sample_table(expr, scale)
        features = []
        for axis in AXES:
            genes = gene_sets.get(axis, {}).get("genes") or []
            if axis == "ifn_type_iii" or gene_sets.get(axis, {}).get("status") != "locked":
                rows.append(
                    {
                        "accession": accession,
                        "outcome": outcome,
                        "feature": axis,
                        "feature_class": "pathway",
                        "status": "unidentifiable",
                        "evidence_label": "[U]",
                        "notes": "locked type III interferon axis has no human GMT match",
                    }
                )
                continue
            scores = pd.Series(pathway_score(expr, genes))
            features.append((axis, "pathway", scores))
        for gene in PANEL_GENES:
            if gene not in table.columns:
                rows.append(
                    {
                        "accession": accession,
                        "outcome": outcome,
                        "feature": gene,
                        "feature_class": "gene",
                        "status": "unidentifiable",
                        "evidence_label": "[U]",
                        "notes": (
                            "GSE48498 GPL570 probe 204006_s_at is annotated FCGR3B///FCGR3A; locked symbol collapse keeps the first symbol FCGR3B, so FCGR3A is not separately identifiable"
                            if accession == "GSE48498" and gene == "FCGR3A"
                            else f"{gene} absent from {accession}"
                        ),
                    }
                )
                continue
            features.append((gene, "gene", _feature_series(table, gene)))
        features.append(("activating_fcgr_score", "score", table["activating_fcgr_score"]))
        features.append(("activating_minus_inhibitory_fcgr", "score", table["activating_minus_inhibitory_fcgr"]))
        for feature, feature_class, values in features:
            result = mannwhitney_contrast(values, labels, left, right)
            median_diff = None
            if result.get("median_left") is not None and result.get("median_right") is not None:
                median_diff = result["median_left"] - result["median_right"]
            rows.append(
                {
                    "accession": accession,
                    "outcome": outcome,
                    "feature": feature,
                    "feature_class": feature_class,
                    "scale": scale,
                    **result,
                    "median_diff": median_diff,
                    "evidence_label": "[O]" if result["status"] == "estimated" else "[U]",
                    "notes": note + " Mann-Whitney left minus right. Positive median_diff means higher in the resistant or lesion group.",
                }
            )

    estimated = [row for row in rows if row.get("pval") is not None]
    _apply_fdr(estimated, ["accession", "outcome"])
    # copy FDR back by identity
    return pd.DataFrame(rows)


def main() -> None:
    ensure_directories()
    gene = build_gene_audit()
    clinical = build_clinical()
    gene.to_csv(TABLES / "m3_fcgr_gene_and_cellcomp_audit.csv", index=False)
    clinical.to_csv(TABLES / "m3_clinical_outcome_ivig_cal.csv", index=False)


if __name__ == "__main__":
    main()
