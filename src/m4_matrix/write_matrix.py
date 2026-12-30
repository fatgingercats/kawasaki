from __future__ import annotations

import pandas as pd

from src.common.ledger import write_ledger
from src.common.paths import OUTPUTS, TABLES
from src.run_milestone2 import build_ledger


def _fmt(value) -> str:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return "NA"
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def build_extended_ledger() -> list[dict]:
    rows = build_ledger()

    def add(record_id, module, claim, result_class, label, source, notes):
        rows.append(
            {
                "record_id": record_id,
                "module": module,
                "claim": claim,
                "result_class": result_class,
                "evidence_label": label,
                "source": source,
                "notes": notes,
            }
        )

    twfe = pd.read_csv(TABLES / "m2_prefecture_year_twfe.csv")
    primary = twfe.loc[twfe["analysis"] == "twfe_incidence"]
    n_fdr = int(primary["fdr_significant"].fillna(False).sum())
    add(
        "M2B-TWFE-001",
        "M2",
        "prefecture-year TWFE of 19 IDWR pathogens on KD incidence",
        "null" if n_fdr == 0 else "mixed",
        "[O]",
        "m2_prefecture_year_twfe.csv",
        f"{n_fdr} of {int(primary['pval'].notna().sum())} primary TWFE coefficients survived FDR 0.05; annual association, not weekly lag",
    )
    drop = twfe.loc[twfe["analysis"] == "first_difference_drop"]
    drop_hits = drop.loc[drop["fdr_significant"].fillna(False), "disease"].astype(str).tolist()
    add(
        "M2B-DIFF-DROP",
        "M2",
        "cross-prefecture 2020 versus 2019 drop correlation",
        "mixed" if drop_hits else "null",
        "[O]",
        "m2_prefecture_year_twfe.csv",
        "FDR hits: " + (", ".join(drop_hits) if drop_hits else "none"),
    )
    rebound = twfe.loc[twfe["analysis"] == "first_difference_rebound"]
    rebound_hits = rebound.loc[rebound["fdr_significant"].fillna(False), "disease"].astype(str).tolist()
    add(
        "M2B-DIFF-REBOUND",
        "M2",
        "cross-prefecture 2023-2024 versus 2022 rebound correlation",
        "mixed" if rebound_hits else "null",
        "[O]",
        "m2_prefecture_year_twfe.csv",
        "FDR hits: " + (", ".join(rebound_hits) if rebound_hits else "none"),
    )
    add(
        "M2B-NC",
        "M2",
        "non-infectious paediatric negative control",
        "unidentifiable",
        "[U]",
        "m2_prefecture_year_twfe.csv",
        "no official prefecture-year non-infectious paediatric outcome was available",
    )
    age = pd.read_csv(TABLES / "m4_age_rebound_ratios.csv")
    grad = age.loc[age["age_group"] == "gradient_spearman"].iloc[0]
    add(
        "M4-AGE-REBOUND",
        "M4",
        "age-specific 2023-2024 versus 2021-2022 incidence rebound ratios",
        "observation",
        "[O]",
        "m4_age_rebound_ratios.csv",
        f"gradient Spearman rho={_fmt(grad.get('rebound_ratio'))}, p={_fmt(grad.get('pval'))}; this ratio uses the 2021-2022 trough, not the 2019 baseline",
    )
    overshoot_path = TABLES / "m4_age_overshoot_vs_2019.csv"
    if overshoot_path.exists():
        overshoot = pd.read_csv(overshoot_path)
        focus = overshoot.loc[overshoot["age_group"].isin(["4歳", "5-9歳"])]
        bits = []
        for row in focus.itertuples():
            bits.append(
                f"{row.age_group} overshoot ratio {_fmt(row.overshoot_ratio)} ({row.overshoot_class})"
            )
        add(
            "M4-AGE-BASELINE-2019",
            "M4",
            "2019 age-specific incidence recovered from wave 26 table 3",
            "observation",
            "[O]",
            "m4_age_incidence_2019_2024_complete.csv",
            "mapping anchors matched; derived year-group rates use recovered denominators; 2020 rates use the 2019 population",
        )
        add(
            "M4-AGE-OVERSHOOT",
            "M4",
            "2023-2024 mean incidence versus 2019 age baseline",
            "mixed",
            "[O]",
            "m4_age_overshoot_vs_2019.csv",
            "; ".join(bits) + "; ratios versus 2019 are smaller than the earlier rebound ratios versus 2021-2022",
        )
    audit_path = TABLES / "m3_confounder_ivig_age_audit.csv"
    if audit_path.exists():
        audit = pd.read_csv(audit_path)
        completeness = audit.loc[audit["record_type"] == "field_completeness"]
        absent = completeness.loc[completeness["status"] == "absent", ["accession", "field"]]
        add(
            "M3-CONFOUND-META",
            "M3",
            "sample-level age, sex, IVIG, and day-of-illness completeness",
            "observation",
            "[O]",
            "m3_confounder_ivig_age_audit.csv",
            f"absent fields={len(absent)}; pre-IVIG restriction is unidentifiable in GSE255555, GSE73461, GSE68004, and GSE167028",
        )
        paired = audit.loc[(audit["record_type"] == "paired") & (audit["axis"].isin(["fcg_receptor", "complement"]))]
        pair_bits = []
        for row in paired.itertuples():
            pair_bits.append(
                f"{row.accession} {row.axis} {row.direction} p={_fmt(row.pval)} q={_fmt(row.fdr_q)}"
            )
        add(
            "M3-CONFOUND-AXIS",
            "M3",
            "Fc receptor and complement contrasts after age and IVIG audit",
            "mixed",
            "[O]",
            "m3_confounder_ivig_age_audit.csv",
            "age adjustment is identifiable only where numeric age exists; " + "; ".join(pair_bits),
        )

    audit = pd.read_csv(TABLES / "m3_omics_metadata_audit.csv")
    add(
        "M3-AUDIT-001",
        "M3",
        "GEO metadata audit of KD and MIS-C inventories",
        "observation",
        "[O]",
        "m3_omics_metadata_audit.csv",
        f"rows={len(audit)}; unique accessions included for expression={audit.loc[audit['include_for_expression'], 'accession'].nunique()}",
    )
    add(
        "M3-FASTQ-001",
        "M3",
        "exogenous sequence and HERV/TE scan",
        "unidentifiable",
        "[U]",
        "m3_omics_metadata_audit.csv",
        "large FASTQ download deferred; polyA or microarray libraries cannot support absence of non-polyadenylated virus",
    )
    add(
        "M3-AXIS-IFN3",
        "M3",
        "type III interferon pathway score",
        "unidentifiable",
        "[U]",
        "m3_host_pathway_scores_and_subtypes.csv",
        "locked Reactome name Interferon lambda signaling had no human GMT match",
    )
    comp = pd.read_csv(TABLES / "m3_kd_vs_misc_comparison.csv")
    estimated = comp.loc[comp["status"] == "estimated"]
    n_sig = int(estimated["fdr_significant"].fillna(False).sum()) if not estimated.empty else 0
    add(
        "M3-COMP-001",
        "M3",
        "within-cohort pathway contrasts",
        "mixed" if n_sig else "null",
        "[O]",
        "m3_kd_vs_misc_comparison.csv",
        f"{n_sig} of {len(estimated)} estimated contrasts survived within-cohort FDR 0.05; cohorts and analytes were not pooled; GSE178491 KD vs MIS-C is confounded with polyA versus ribosomal-depletion library prep",
    )
    contrast_path = TABLES / "m3_fcgr_gene_contrasts.csv"
    if contrast_path.exists():
        genes = pd.read_csv(contrast_path)
        ratio = genes.loc[genes["feature"] == "activating_minus_FCGR2B_log2"]
        raw_ratio = ratio.loc[ratio["layer"] == "raw_ratio"]
        resid_ratio = ratio.loc[ratio["layer"] == "composition_residual"]
        raw_sig = int(raw_ratio["fdr_significant"].fillna(False).sum())
        resid_sig = int(resid_ratio["fdr_significant"].fillna(False).sum())
        add(
            "M3-FCGR-RATIO",
            "M3",
            "activating Fc receptor minus FCGR2B log ratio",
            "mixed",
            "[O]",
            "m3_fcgr_gene_contrasts.csv",
            f"raw ratio FDR significant in {raw_sig} of {int((raw_ratio['status']=='estimated').sum())} estimated contrasts; composition-residual ratio FDR significant in {resid_sig} of {int((resid_ratio['status']=='estimated').sum())} estimated contrasts; FCGR2B itself is not FDR significant in the primary raw contrasts",
        )
        add(
            "M3-FCGR-GENE",
            "M3",
            "pre-specified Fc receptor, SYK, PLCG2, and calcium gene contrasts",
            "mixed",
            "[O]",
            "m3_fcgr_gene_contrasts.csv",
            "each cohort was analyzed separately; GSE68004 locked KD vs viral remains unidentifiable; GSE68004 HAdV contrast is a post-hoc sensitivity; GSE255555 is plasma cell-free RNA",
        )
        co_path = TABLES / "m3_fcgr_ratio_coexpression.csv"
        if co_path.exists():
            co = pd.read_csv(co_path)
            kd = co.loc[co["group"] == "KD"]
            add(
                "M3-FCGR-COEXPR",
                "M3",
                "within-KD Spearman coexpression of the activating-minus-FCGR2B ratio with SYK, PLCG2, ITPKC, ORAI1, and STIM1",
                "mixed",
                "[O]",
                "m3_fcgr_ratio_coexpression.csv",
                f"within-KD FDR significant coexpression rows={int(kd['fdr_significant'].fillna(False).sum())} of {int((kd['status']=='estimated').sum())}; coexpression is observational and is not a genetic test of ITPKC",
            )
        add(
            "M3-FCGR-MAP",
            "M3",
            "GSE255555 Ensembl collision for PLCG2",
            "observation",
            "[O]",
            "m3_fcgr_symbol_collision_audit.csv",
            "ENSG00000197943.10 maps to LOC105369213 and PLCG2; this analysis kept PLCG2",
        )

    audit_path = TABLES / "m3_fcgr_gene_and_cellcomp_audit.csv"
    if audit_path.exists():
        audit = pd.read_csv(audit_path)
        genes = audit.loc[audit["record_type"] == "gene_contrast"]
        estimated = genes.loc[genes["status"] == "estimated"]
        add(
            "M3-FCGR-PANEL",
            "M3",
            "gene-level Fc receptor, SYK, PLCG2, ITPKC, NFATC1, and NFATC2 contrasts",
            "mixed",
            "[O]",
            "m3_fcgr_gene_and_cellcomp_audit.csv",
            f"{int(estimated['fdr_significant'].fillna(False).sum())} of {len(estimated)} estimated gene-contrast rows survived within-contrast FDR 0.05; GSE68004 locked viral and bacterial contrasts remain unidentifiable; GSE73461 sample GSM1894671 has no activating-gene values",
        )
        ratio = audit.loc[(audit["record_type"] == "cellcomp_regression") & (audit["feature"] == "activating_minus_inhibitory_fcgr")]
        add(
            "M3-FCGR-CELLCOMP",
            "M3",
            "activating-minus-FCGR2B coefficient after neutrophil and monocyte marker adjustment",
            "null",
            "[O]",
            "m3_fcgr_gene_and_cellcomp_audit.csv",
            f"adjusted ratio coefficient FDR significant in {int(ratio['fdr_significant_adjusted'].fillna(False).sum())} of {int((ratio['status']=='estimated').sum())} disease contrasts; plasma marker scores are not circulating cell proportions; attenuation above 1 means the adjusted coefficient changed sign",
        )
        paired = audit.loc[audit["record_type"] == "paired_gene_contrast"]
        add(
            "M3-FCGR-IVIG-NEUT",
            "M3",
            "paired post-IVIG versus pre-IVIG Fc panel in GSE345987 neutrophils",
            "null",
            "[O]",
            "m3_fcgr_gene_and_cellcomp_audit.csv",
            f"{int(paired['fdr_significant'].fillna(False).sum())} of {int((paired['status']=='estimated').sum())} paired Wilcoxon tests survived FDR 0.05; sorted neutrophils cannot test whole-blood proportion confounding",
        )
    clinical_path = TABLES / "m3_clinical_outcome_ivig_cal.csv"
    if clinical_path.exists():
        clinical = pd.read_csv(clinical_path)
        estimated = clinical.loc[clinical["status"] == "estimated"]
        hits = estimated.loc[estimated["fdr_significant"].fillna(False)]
        hit_text = "; ".join(f"{row.accession} {row.feature} q={_fmt(row.fdr_q)}" for row in hits.itertuples()) or "none"
        add(
            "M3-CLIN-IVIG",
            "M3",
            "IVIG-resistant versus responsive contrasts in identifiable pretreatment cohorts",
            "mixed" if len(hits) else "null",
            "[O]",
            "m3_clinical_outcome_ivig_cal.csv",
            f"{len(hits)} of {len(estimated)} estimated clinical rows survived within-cohort FDR 0.05: {hit_text}; GSE48498 had no FDR hit",
        )
        add(
            "M3-CLIN-U",
            "M3",
            "clinical outcome tests that remain unidentifiable",
            "unidentifiable",
            "[U]",
            "m3_clinical_outcome_ivig_cal.csv",
            "GSE63881 OFI remains undecoded; GSE237851 local matrix lacks nCAL columns; GSE73463 has no IVIG or CAL labels; GSE18606 FCGR1A is absent; GSE48498 FCGR3A is not separately identifiable because probe 204006_s_at is FCGR3B///FCGR3A",
        )
    antigen_path = TABLES / "m3_antigen_pathogen_feasibility.csv"
    if antigen_path.exists():
        antigen = pd.read_csv(antigen_path)
        local = antigen.loc[antigen["record_type"] == "local_library_audit"].iloc[0]
        add(
            "M3-AG-178491",
            "M3",
            "GSE178491 library prep and same-prep febrile controls",
            "observation",
            "[O]",
            "m3_antigen_pathogen_feasibility.csv",
            f"local SOFT split: {local.library}; ENA FASTQ metadata open for the 176 SRA-linked samples; 15 polyA KD samples have no SRA link; sequence pathogen detection was not performed",
        )
        searches = antigen.loc[antigen["record_type"] == "search_count"]
        search_text = "; ".join(f"{row.accession}={int(row.n_records)}" for row in searches.itertuples())
        add(
            "M3-AG-SEARCH",
            "M3",
            "live GEO and SRA searches for KD repertoire, IgA, metagenome, 16S, and tissue sites",
            "observation",
            "[O]",
            "m3_antigen_pathogen_feasibility.csv",
            search_text + "; IgA searches returned 0; BCR GEO returned 0; SRA BCR count 22 is SRP594059",
        )
        candidates = antigen.loc[antigen["record_type"] == "candidate_study"]
        open_n = int(candidates["raw_fastq_open"].fillna(False).sum())
        add(
            "M3-AG-OPEN",
            "M3",
            "public FASTQ openness of retained antigen and pathogen metadata studies",
            "observation",
            "[O]",
            "m3_antigen_pathogen_feasibility.csv",
            f"{open_n} of {len(candidates)} retained candidate rows have ENA FASTQ paths; GSE285935 FASTQ was not confirmed by GEO elink, while SRP555507 has 114 FASTQ-open runs; no FASTQ files were downloaded",
        )
        add(
            "M3-AG-CONTAM",
            "M3",
            "separation of pathogen signal from reagent contamination",
            "unidentifiable",
            "[U]",
            "m3_antigen_pathogen_feasibility.csv",
            "metadata cannot distinguish a true pathogen from reagent contamination; several retained studies lack an explicit febrile or healthy control token; afebrile and NC tokens were not decoded as febrile controls; no sequence analysis was run",
        )
        add(
            "M3-AG-FASTQ-KD",
            "M3",
            "FASTQ openness for included KD RNA-seq series without live run records",
            "unidentifiable",
            "[U]",
            "m3_antigen_pathogen_feasibility.csv",
            "GSE255555, GSE168732, and GSE225220-GSE225223 returned no ENA runs and no SRA BioProject hits; GSE345987 has 10 public run records but no ENA FASTQ path",
        )
    scan_path = TABLES / "m5_pilot_pathogen_scan.csv"
    if scan_path.exists():
        scan = pd.read_csv(scan_path)
        dna = scan.loc[(scan["cohort"] == "DRP006594") & (scan["molecule"] == "DNA")]
        hits = dna.loc[dna["primary_fdr_hit"].fillna(False)]
        hit_names = ", ".join(f"{row.rank} {row.name}" for row in hits.itertuples()) or "none"
        add(
            "M5-DRP-DNA",
            "M5",
            "DRP006594 DNA KD versus afebrile plus healthy pathogen contrast",
            "observation",
            "[O]",
            "m5_pilot_pathogen_scan.csv",
            f"primary FDR hits: {hit_names}. Afebrile was not recoded as febrile. A statistical hit is not a causal pathogen claim.",
        )
        add(
            "M5-DRP-RNA",
            "M5",
            "DRP006594 RNA KD versus same-molecule control",
            "unidentifiable",
            "[U]",
            "m5_pilot_pathogen_scan.csv",
            "RNA controls are absent; RNA libraries are descriptive only",
        )
        follow_path = TABLES / "m5_pilot_followup.csv"
        if follow_path.exists():
            follow = pd.read_csv(follow_path)
            dna_f = follow.loc[(follow["molecule"] == "DNA") & (follow["taxid"].astype(str) == "3418648")]
            kd = dna_f.loc[dna_f["group"] == "KD"]
            detected = int((kd["n_assigned_pairs"] > 0).sum()) if not kd.empty else 0
            add(
                "M5-DRP-FOLLOWUP",
                "M5",
                "Lentivirus equinfane follow-up on DRP006594 DNA reads",
                "observation",
                "[O]",
                "m5_pilot_followup.csv",
                f"assigned pairs detected in {detected} of {len(kd)} KD DNA samples; DNA control samples had 0 assigned pairs; coverage uniformity is unidentifiable because no local reference genome was present",
            )
        add(
            "M5-SRP229553",
            "M5",
            "SRP229553 pathogen group test",
            "unidentifiable",
            "[U]",
            "m5_pilot_sample_manifest.csv",
            "no explicit control token; DNA and RNA are not pooled; descriptive scan is reported only after runs complete",
        )
        add(
            "M5-GSE178491",
            "M5",
            "GSE178491 KD versus febrile depletion contrast",
            "unidentifiable",
            "[U]",
            "m5_pilot_sample_manifest.csv",
            "locked seed=42 sample remains 15+15; this round deferred the cohort. Age and sex matching remains unidentifiable.",
        )
        add(
            "M5-SRP594059",
            "M5",
            "SRP594059 public BCR clonotype test",
            "unidentifiable",
            "[U]",
            "m5_bcr_public_clonotypes.csv",
            "deferred this round; NC token is not decoded as healthy or febrile",
        )
        add(
            "M5-HERV",
            "M5",
            "HERV scan",
            "unidentifiable",
            "[U]",
            "protocol/analysis_addendum_m5_pilot_ab.yaml",
            "HERV was named without an assay, negative control, or output rule; no HERV scan was run",
        )
    return rows


def write_matrix() -> None:
    twfe = pd.read_csv(TABLES / "m2_prefecture_year_twfe.csv")
    primary = twfe.loc[twfe["analysis"] == "twfe_incidence"].copy()
    drop = twfe.loc[twfe["analysis"] == "first_difference_drop"].copy()
    rebound = twfe.loc[twfe["analysis"] == "first_difference_rebound"].copy()
    age = pd.read_csv(TABLES / "m4_age_rebound_ratios.csv")
    mr = pd.read_csv(TABLES / "m1_mr_all_results.csv")
    ivw = mr.loc[(mr["method"] == "IVW") & (mr["outcome_role"] == "primary")]
    coloc = pd.read_csv(TABLES / "m1_coloc_and_cross_disease.csv")
    comp = pd.read_csv(TABLES / "m3_kd_vs_misc_comparison.csv")
    retrieval = pd.read_csv(TABLES / "m3_processed_matrix_retrieval.csv")
    annual = pd.read_csv(TABLES / "m4_japan_annual_kd_series.csv")
    its = pd.read_csv(TABLES / "m4_quasi_experiment_its_results.csv")

    lines = []
    lines.append("# 无偏见因果发现矩阵")
    lines.append("")
    lines.append("本文件只记录已完成分析中的观察、零效应、不可识别项和矛盾结果。年度面板、组学通路对比和年龄反弹比都不是自动升格为因果结论的依据。")
    lines.append("")
    lines.append("证据等级：`[C]` 因果推断，`[O]` 直接观察，`[U]` 当前公开数据不可识别。")
    lines.append("")
    lines.append("本轮预注册附录：`protocol/analysis_addendum_m2b_m3_m4.yaml`。Milestone 0 锁定哈希未改。")
    lines.append("")

    lines.append("## 1. 跨模块仍然成立的观察")
    lines.append("")
    kd2020 = annual.loc[annual["year"] == 2020].iloc[0]
    kd2019 = annual.loc[annual["year"] == 2019].iloc[0]
    kd2024 = annual.loc[annual["year"] == 2024].iloc[0]
    lines.append(
        f"- `[O]` 日本全国川崎病病例 2019 年 {int(kd2019.cases_total)}，2020 年 {int(kd2020.cases_total)}，2024 年 {int(kd2024.cases_total)}。来源：`m4_japan_annual_kd_series.csv`。"
    )
    level = its.loc[its["term"] == "level_change_2020"].iloc[0]
    lines.append(
        f"- `[O]` 全国年发病率分段回归的 2020 水平变化为 {_fmt(level.estimate)}，p={_fmt(level.pval)}。这是单序列中断描述，不是分县交错设计。"
    )
    grad = age.loc[age["age_group"] == "gradient_spearman"].iloc[0]
    lines.append(
        f"- `[O]` 2023–2024 相对 2021–2022 的发病率反弹比随年龄组上升。Spearman rho={_fmt(grad.rebound_ratio)}，p={_fmt(grad.pval)}。这个比值的分母是 2021–2022 低谷。"
    )
    for row in age.loc[age["age_group"] != "gradient_spearman"].itertuples():
        lines.append(
            f"  - {row.age_group}: 反弹比 {_fmt(row.rebound_ratio)}（2021–2022 均值 {_fmt(row.baseline_mean_2021_2022)}，2023–2024 均值 {_fmt(row.later_mean_2023_2024)}）。"
        )
    lines.append("")

    lines.append("## 2. 遗传 MR 与共定位")
    lines.append("")
    lines.append("设计类别：两样本孟德尔随机化。前提包括工具变量相关、独立性和排他性。LD 参考面板缺失，聚类使用 1 Mb 距离。CRP 与 LDL 文件混合欧洲和东亚样本。")
    lines.append("")
    lines.append("| 暴露 | IVW beta | IVW p | FDR q | 工具变量数 | 标签 |")
    lines.append("|---|---:|---:|---:|---:|---|")
    for row in ivw.itertuples():
        lines.append(
            f"| {row.exposure} | {_fmt(row.beta)} | {_fmt(row.pval)} | {_fmt(row.fdr_q)} | {_fmt(row.nsnp)} | {row.evidence_label} |"
        )
    n_h4 = int((coloc["pp_h4"] > 0.8).sum()) if "pp_h4" in coloc.columns else 0
    max_h4 = float(coloc["pp_h4"].max()) if "pp_h4" in coloc.columns and len(coloc) else float("nan")
    lines.append("")
    lines.append(f"- `[O]` 主结局 IVW 在 FDR 0.05 后显著的暴露数：{int(ivw['fdr_significant'].fillna(False).sum())} / {len(ivw)}。")
    lines.append(f"- `[O]` 共定位 PP.H4 > 0.8 的位点数：{n_h4} / {len(coloc)}。最大 PP.H4 = {_fmt(max_h4)}。")
    lines.append("- `[U]` 东亚川崎病全基因组汇总统计不可得，东亚 MR 未估计。")
    lines.append("- 阴性对照：LDL、维生素 D、中性粒细胞计数对骨密度的 IVW 原始 p < 0.05。骨折对照工具变量稀疏。近视汇总统计不可得。")
    lines.append("- 反向 KD→CRP 的 IVW 原始 p=0.008，FDR q=0.049，但只有 2 个工具变量，Steiger 方向不支持，Egger 不可识别。该结果不满足多方法稳健标准。")
    lines.append("- 若要升级任何遗传线索，下一步需要东亚 KD 汇总统计、祖先匹配 LD 面板，以及能通过阴性对照的重复分析。")
    lines.append("")

    lines.append("## 3. 日本分县年度病原面板")
    lines.append("")
    lines.append("设计类别：47 县 × 2019–2024 双向固定效应，县聚类标准误。结局为 0–4 岁发病率。暴露为 IDWR 周报告数的年度合计，`-` 记为 0。这不是预注册的周度滞后 0–8 周检验。")
    lines.append("")
    lines.append("| 病原 | beta / 1000 报告 | SE | p | FDR q | n | 标签 |")
    lines.append("|---|---:|---:|---:|---:|---:|---|")
    for row in primary.itertuples():
        lines.append(
            f"| {row.disease} | {_fmt(row.estimate)} | {_fmt(row.se)} | {_fmt(row.pval)} | {_fmt(row.fdr_q)} | {row.n_obs} | {row.evidence_label} |"
        )
    lines.append("")
    lines.append(
        f"- `[O]` 主模型 FDR 显著系数：{int(primary['fdr_significant'].fillna(False).sum())} / {int(primary['pval'].notna().sum())}。"
    )
    lines.append("- COVID-19 定点行从 2023 年第 19 周开始。2019–2022 分县 COVID 序列在本面板中不可识别。2023 年是部分年。")
    lines.append("- `[U]` 周度与月度川崎病滞后扫描仍然不可识别。")
    lines.append("- `[U]` 非感染性儿科阴性对照不可得，就诊量偏倚未检验。")
    lines.append("- 分县病例合计与全国年表在 2019、2022、2023 分别相差 -5、-1、-2，未回填。")
    lines.append("")
    lines.append("### 跨县一阶差分")
    lines.append("")
    lines.append("下降定义为 2020 相对 2019。反弹定义为 2023–2024 均值相对 2022。统计量为 47 县 Spearman 相关。")
    lines.append("")
    lines.append("| 对比 | 病原 | rho | p | FDR q | n | 标签 |")
    lines.append("|---|---|---:|---:|---:|---:|---|")
    for block, name in ((drop, "2020下降"), (rebound, "2023-2024反弹")):
        for row in block.itertuples():
            lines.append(
                f"| {name} | {row.disease} | {_fmt(row.estimate)} | {_fmt(row.pval)} | {_fmt(row.fdr_q)} | {row.n_obs} | {row.evidence_label} |"
            )
    lines.append("")
    lines.append("一阶差分是生态相关。它不识别某一病原对川崎病的领先或因果效应。")
    lines.append("")

    lines.append("## 4. 组学元数据与宿主通路")
    lines.append("")
    scored = retrieval.loc[retrieval["n_aligned_samples"] > 0]
    lines.append(
        f"- `[O]` 审计表 {len(pd.read_csv(TABLES / 'm3_omics_metadata_audit.csv'))} 行。进入表达分析并完成样本对齐的队列：{len(scored)} / {len(retrieval)}。"
    )
    lines.append("- 芯片、血浆游离 RNA 和单细胞或细胞 RNA 分队列计分，没有合并成一张表达矩阵。")
    lines.append("- 通路得分在队列内对基因做 z 分数后取均值，计分时不使用疾病标签。")
    lines.append("- `[U]` III 型干扰素轴：锁定的 Reactome 名称在本次下载的人类 GMT 中没有匹配。")
    lines.append("- `[U]` 外源序列与 HERV/TE 扫描未做。polyA、芯片或急性期后外周血的阴性结果不能写成无病毒。")
    lines.append("- GSE178491 的 SOFT 记录同时包含 polyA capture 与 ribosomal/globin depletion。10 个 MIS-C 样本全部是 polyA capture；150 个已对齐 KD 样本中 135 个是 ribosomal/globin depletion。该队列的 KD 与 MIS-C 通路差异不能与文库方法分开。无监督亚型 2 与 polyA 样本完全重合。")
    lines.append("- GSE255555 是血浆游离 RNA。该队列 KD 对 MIS-C 的 I/II 型干扰素、RIG-I/MDA5、cGAS-STING、IL-1、中性粒细胞和内皮钙轴在队列内 FDR 后不显著。")
    lines.append("- GSE167028 的 KD 对 MIS-C 在全部可估计轴上均未达到队列内 FDR 显著。")
    lines.append("")
    estimated = comp.loc[comp["status"] == "estimated"]
    sig = estimated.loc[estimated["fdr_significant"].fillna(False)]
    lines.append(
        f"可估计对比 {len(estimated)} 个，队列内 FDR 显著 {len(sig)} 个。下表只列出 FDR 显著行，全量结果在 `m3_kd_vs_misc_comparison.csv`。"
    )
    lines.append("")
    lines.append("| 队列 | 对比 | 轴 | n左 | n右 | 左中位数 | 右中位数 | p | FDR q |")
    lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|")
    for row in sig.sort_values(["accession", "contrast", "fdr_q"]).itertuples():
        lines.append(
            f"| {row.accession} | {row.contrast} | {row.axis} | {row.n_left} | {row.n_right} | {_fmt(row.median_left)} | {_fmt(row.median_right)} | {_fmt(row.pval)} | {_fmt(row.fdr_q)} |"
        )
    lines.append("")
    lines.append("全量对比，包括未达到 FDR 的行，保存在 `m3_kd_vs_misc_comparison.csv`。")
    lines.append("这些差异是队列内分布观察。不同检测物、治疗时点和批次没有被跨队列校正成同一个因果估计。")
    lines.append("同一通路若只在一个队列、一种检测物中出现，不记为跨队列复现。")
    lines.append("GSE178491 的 KD 对 MIS-C 差异与文库方法重合，不作为独立复现。")
    lines.append("下一步若要升级，需要同一检测物、发病日和 IVIG 前采样均完整的 KD、MIS-C 与发热对照，并预先固定批次处理。")
    lines.append("")

    overshoot_path = TABLES / "m4_age_overshoot_vs_2019.csv"
    audit_path = TABLES / "m3_confounder_ivig_age_audit.csv"
    if overshoot_path.exists():
        overshoot = pd.read_csv(overshoot_path)
        lines.append("## 5. 检验 A：2019 分年龄基线与超调比")
        lines.append("")
        lines.append("第 26 回表 3 的数字经偏移映射还原。独立锚点与表内合计全部通过后才提取。合并岁组发病率由病例数和回收分母计算。4 岁发病率直接取公布值。")
        lines.append("2020 年分年龄发病率沿用 2019 年人口。2021–2024 岁组发病率来自后一次调查表，人口年份可能不同。")
        lines.append("")
        lines.append("| 年龄组 | 2019 发病率 | 2023–2024 均值 | 相对 2019 超调比 | 相对 2021–2022 反弹比 | 2020 降幅 | 2021 降幅 | 2022 降幅 | 判定 | 标签 |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---|---|")
        for row in overshoot.itertuples():
            lines.append(
                f"| {row.age_group} | {_fmt(row.incidence_2019)} | {_fmt(row.mean_2023_2024)} | {_fmt(row.overshoot_ratio)} | {_fmt(row.rebound_ratio_vs_2021_2022)} | {_fmt(row.decline_2020)} | {_fmt(row.decline_2021)} | {_fmt(row.decline_2022)} | {row.overshoot_class} | {row.evidence_label} |"
            )
        lines.append("")
        lines.append("判定规则预先固定：2023–2024 均值高于 2019 记为 exceeds_2019，否则记为 at_or_below_2019。该比较是发病率观察，不是免疫债机制检验。")
        lines.append("0–5 个月和 6–11 个月的 2023–2024 发病率不可识别，因为当年调查只公布了两年合计病例数。")
        lines.append("")

    if audit_path.exists():
        audit = pd.read_csv(audit_path)
        lines.append("## 6. 检验 B：FcγR、补体与年龄、IVIG、发病日")
        lines.append("")
        completeness = audit.loc[audit["record_type"] == "field_completeness"]
        lines.append("| 队列 | 字段 | 观察字段 | 完整样本 | 总样本 | 状态 |")
        lines.append("|---|---|---|---:|---:|---|")
        for row in completeness.itertuples():
            lines.append(
                f"| {row.accession} | {row.field} | {row.observed_field if isinstance(row.observed_field, str) and row.observed_field else '无'} | {int(row.n_present)} | {int(row.n_samples)} | {row.status} |"
            )
        lines.append("")
        lines.append("四个主队列都没有样本级 pre-IVIG 和发病日字段。年龄校正只在有数值年龄的对比上估计。")
        lines.append("")
        focus = audit.loc[
            (audit["record_type"] == "contrast")
            & (audit["axis"].isin(["fcg_receptor", "complement"]))
            & (audit["restriction"].isin(["unadjusted", "sensitivity_token_map", "sensitivity_token_map_age_adjusted", "pediatric_only"]))
            & (audit["status"] == "estimated")
        ]
        lines.append("下表列出可估计的 FcγR 与补体行。全部 9 条轴，包括未显著行，保存在 `m3_confounder_ivig_age_audit.csv`。")
        lines.append("")
        lines.append("| 队列 | 对比 | 轴 | 限定 | n左 | n右 | 中位数差 | 年龄校正系数 | 校正前后系数差 | p | FDR q |")
        lines.append("|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|")
        for row in focus.itertuples():
            lines.append(
                f"| {row.accession} | {row.contrast} | {row.axis} | {row.restriction} | {_fmt(row.n_left)} | {_fmt(row.n_right)} | {_fmt(getattr(row, 'median_diff', None))} | {_fmt(getattr(row, 'beta_adjusted', None))} | {_fmt(getattr(row, 'beta_change', None))} | {_fmt(row.pval)} | {_fmt(row.fdr_q)} |"
            )
        lines.append("")
        paired = audit.loc[audit["record_type"] == "paired"]
        lines.append("| 队列 | 对比 | 轴 | 配对数 | 配对差中位数 | 方向 | p | FDR q | 标签 |")
        lines.append("|---|---|---|---:|---:|---|---:|---:|---|")
        for row in paired.itertuples():
            lines.append(
                f"| {row.accession} | {row.contrast} | {row.axis} | {_fmt(row.n_pairs)} | {_fmt(row.median_post_minus_pre)} | {row.direction if pd.notna(row.direction) else 'NA'} | {_fmt(row.pval)} | {_fmt(row.fdr_q)} | {row.evidence_label} |"
            )
        lines.append("")
        lines.append("GSE345987 是 5 对伴冠脉瘤急性 KD 中性粒细胞的 IVIG 前后样本。GSE73463 是急性对恢复期，元数据没有 IVIG 时点。")
        lines.append("GSE68004 的 viral/bacterial 行是事后敏感性映射：HAdV 记为 viral，GAS 记为 bacterial。锁定标签规则下这两项仍不可识别。")
        lines.append("")

    lines.append("## 7. 仍然不可识别的项目")
    lines.append("")
    lines.append("- `[U]` 周度病原领先川崎病 0–8 周。")
    lines.append("- `[U]` 月度病原滞后 0–3 月。")
    lines.append("- `[U]` 完整年龄-时期-队列分解。")
    lines.append("- `[U]` 出生胎次、母亲年龄、疫苗引入的 ITS/DiD。e-Stat app ID 仍缺。")
    lines.append("- `[U]` 原始 FASTQ 外源与内源元件取证。")
    lines.append("- `[U]` 东亚 KD 遗传 MR。")
    lines.append("- `[U]` 非感染性儿科阴性对照。")
    lines.append("- `[U]` 2023–2024 年 0–5 个月和 6–11 个月发病率。")
    lines.append("- `[U]` GSE255555、GSE73461、GSE68004、GSE167028 的样本级 pre-IVIG 限定和发病日校正。")
    lines.append("- `[U]` GSE73463 的 IVIG 前后配对。该队列只有急性与恢复期标签。")
    lines.append("- `[U]` GSE68004 在锁定标签规则下的 KD 对病毒基因对比。")
    lines.append("- `[U]` 四个主队列的样本级 pre-IVIG 与发病日，因此基因对比不能限定在 IVIG 前。")
    lines.append("")
    lines.append("## 8. 当前没有升格为 `[C]` 的线索")
    lines.append("")
    lines.append("本轮没有一条线索同时满足预注册的多方法因果标准、阴性对照干净、并且在独立设计中复现。矩阵保留观察值和零效应，不提出病因故事。")
    lines.append("")

    gene_path = TABLES / "m3_fcgr_gene_contrasts.csv"
    if gene_path.exists():
        genes = pd.read_csv(gene_path)
        lines.append("## 9. FcγR 基因拆解")
        lines.append("")
        lines.append("预先固定基因：激活型 `FCGR1A/FCGR2A/FCGR3A/FCGR3B`，抑制型 `FCGR2B`，下游 `SYK/PLCG2`，钙相关 `ITPKC/ORAI1/STIM1`。比值定义为激活型基因 log2 均值减去 `FCGR2B` 的 log2。线性强度和计数使用 log2(x+1)；GSE73463 已经是 log2 尺度，不再二次变换。x<=-1 的芯片值记为缺失。组成敏感性把各基因残差化到 `CSF3R/S100A8/S100A9/CD14` 的队列内标记分数。`FCGR3B` 不进入该标记分数。")
        lines.append("GSE255555 的 `ENSG00000197943.10` 同时对应 `LOC105369213` 和 `PLCG2`，本轮保留 `PLCG2`。")
        lines.append("")
        lines.append("| 队列 | 对比 | 层次 | n左 | n右 | 中位数差 | p | FDR q | 标签 |")
        lines.append("|---|---|---|---:|---:|---:|---:|---:|---|")
        ratio = genes.loc[genes["feature"] == "activating_minus_FCGR2B_log2"]
        for row in ratio.itertuples():
            lines.append(
                f"| {row.accession} | {row.contrast} | {row.layer} | {row.n_left} | {row.n_right} | {_fmt(row.median_diff)} | {_fmt(row.pval)} | {_fmt(row.fdr_q)} | {row.evidence_label} |"
            )
        lines.append("")
        lines.append("原始比值在可估计对比中升高。组成残差后，比值对比只在 GSE73463 急性对恢复期仍然 FDR 显著。`FCGR2B` 在主要原始对比中没有 FDR 显著变化。")
        lines.append("共表达是队列内 Spearman 相关，不是 ITPKC 位点的遗传检验。GSE68004 锁定标签下的 KD 对病毒对比保持不可识别。GSE68004 的 HAdV 对比是事后敏感性。")
        lines.append("全量基因行保存在 `m3_fcgr_gene_contrasts.csv`。")
        lines.append("")

    audit_path = TABLES / "m3_fcgr_gene_and_cellcomp_audit.csv"
    clinical_path = TABLES / "m3_clinical_outcome_ivig_cal.csv"
    antigen_path = TABLES / "m3_antigen_pathogen_feasibility.csv"
    if audit_path.exists():
        audit = pd.read_csv(audit_path)
        lines.append("## 10. FcγR–SYK–钙基因、细胞组成与临床结局")
        lines.append("")
        lines.append("本轮基因面板为激活型 `FCGR1A/FCGR2A/FCGR3A/FCGR3B`、抑制型 `FCGR2B`，以及 `SYK/PLCG2/ITPKC/NFATC1/NFATC2`。激活分数是现存激活型基因在队列尺度上的均值。比值是该分数减去变换后的 `FCGR2B`。GSE73463 已是 log2，标记为 `already_log2`。组成模型为 `y ~ KD` 对比加入 `CSF3R/CXCR2/S100A8/S100A9` 与 `CD14/VCAN/CSF1R` 标记分数。衰减定义为 `1 - beta_adjusted/beta_unadjusted`。")
        lines.append("GSE255555 是血浆游离 RNA，标记分数不是循环细胞比例。GSE345987 是分选中性粒细胞，不能检验全血比例混杂。ITPKC 表达不是遗传检验。")
        lines.append("")
        ratio = audit.loc[
            (audit["record_type"].isin(["gene_contrast", "cellcomp_regression"]))
            & (audit["feature"] == "activating_minus_inhibitory_fcgr")
        ]
        lines.append("| 队列 | 对比 | 层次 | 原始或未校正效应 | 校正后效应 | 衰减 | p 或校正后 p | 标签 |")
        lines.append("|---|---|---|---:|---:|---:|---:|---|")
        for row in ratio.itertuples():
            if row.record_type == "gene_contrast":
                lines.append(
                    f"| {row.accession} | {row.contrast} | Mann-Whitney 中位数差 | {_fmt(row.median_diff)} | NA | NA | {_fmt(row.pval)} | {row.evidence_label} |"
                )
            else:
                lines.append(
                    f"| {row.accession} | {row.contrast} | OLS KD 系数 | {_fmt(row.beta_unadjusted)} | {_fmt(row.beta_adjusted)} | {_fmt(row.attenuation)} | {_fmt(row.p_adjusted)} | {row.evidence_label} |"
                )
        lines.append("")
        lines.append("疾病对比的比值在标记校正后都没有保持 FDR 显著。校正后系数变号时，衰减大于 1。")
        lines.append("GSE68004 锁定标签下的病毒和细菌对比保持不可识别。GSE345987 的 5 对 IVIG 前后配对 Wilcoxon 没有 FDR 显著行。")
        lines.append("全量基因与组成行在 `m3_fcgr_gene_and_cellcomp_audit.csv`。")
        lines.append("")
    if clinical_path.exists():
        clinical = pd.read_csv(clinical_path)
        lines.append("临床结局只在标签可识别的队列估计。GSE18606 为急性期耐药 8 对敏感 12。GSE48498 为治疗前耐药 8 对敏感 6。")
        lines.append("")
        lines.append("| 队列 | 特征 | n左 | n右 | 中位数差 | p | FDR q | 标签 |")
        lines.append("|---|---|---:|---:|---:|---:|---:|---|")
        show = clinical.loc[clinical["status"] == "estimated"]
        for row in show.itertuples():
            lines.append(
                f"| {row.accession} | {row.feature} | {_fmt(row.n_left)} | {_fmt(row.n_right)} | {_fmt(row.median_diff)} | {_fmt(row.pval)} | {_fmt(row.fdr_q)} | {row.evidence_label} |"
            )
        lines.append("")
        lines.append("`[U]` GSE63881 的 OFI 标签未解码，结局检验未做。GSE237851 本地矩阵没有 nCAL 列，未下载第二份处理文件。GSE73463 没有 IVIG 耐药或冠脉病变标签。GSE18606 无 FCGR1A。GSE48498 的 204006_s_at 注释为 FCGR3B///FCGR3A，锁定合并规则保留 FCGR3B，因此 FCGR3A 不能单独识别。")
        lines.append("全量临床行在 `m3_clinical_outcome_ivig_cal.csv`。")
        lines.append("")
    if antigen_path.exists():
        antigen = pd.read_csv(antigen_path)
        lines.append("## 11. 病原、抗原与受体序列的元数据可行性")
        lines.append("")
        lines.append("本节只使用本地 SOFT 和 live GEO/SRA/ENA 元数据。没有下载 FASTQ，也没有做序列病原判定。")
        lines.append("")
        local = antigen.loc[antigen["record_type"] == "local_library_audit"]
        if not local.empty:
            lines.append(f"- `[O]` GSE178491 本地文库拆分：{local.iloc[0].library}。同一去核糖体/球蛋白制备中有发热对照 30 例。15 个 polyA 川崎病样本没有 SRA 链接。")
        lines.append("- `[O]` GSE178491 的 ENA 记录显示 176 条 run 有 FASTQ 路径。序列层面的病原与试剂污染仍未区分，因为本次没有分析序列。")
        searches = antigen.loc[antigen["record_type"] == "search_count"]
        for row in searches.itertuples():
            lines.append(f"- `[O]` live 检索 {row.accession} 返回 {int(row.n_records)} 条。")
        lines.append("- `[O]` 限定短语的 IgA 检索在 SRA 和 GEO 都是 0。BCR 的 GEO 检索是 0。SRA BCR 22 条属于 SRP594059，样本名为 KD、NC 和 KDCAL；NC 未解码为健康或发热对照。")
        lines.append("")
        lines.append("| 研究 | 检索 | n | 文库 | 对照标记 | FASTQ 路径 | FASTQ bytes |")
        lines.append("|---|---|---:|---|---|---|---:|")
        for row in antigen.loc[antigen["record_type"] == "candidate_study"].itertuples():
            lines.append(
                f"| {row.accession} | {row.query} | {_fmt(row.n_records)} | {row.library} | {row.febrile_or_healthy_control} | {row.raw_fastq_open} | {_fmt(row.fastq_bytes)} |"
            )
        lines.append("")
        lines.append("`[U]` 没有序列分析时，病原信号与试剂污染不能分开。若干研究的公开样本名没有明确的发热或健康对照词。afebrile 和 NC 没有被改写成发热对照。")
        lines.append("`[U]` GSE255555、GSE168732、GSE225220、GSE225221、GSE225222、GSE225223 的 live ENA 与 SRA BioProject 查询没有返回 run。GSE345987 有 10 条公开 run，但 ENA 没有 FASTQ 路径。")
        lines.append("小鼠模型 SRP563067 已排除在人类可行性之外。全量元数据行在 `m3_antigen_pathogen_feasibility.csv`。")
        lines.append("")

    scan_path = TABLES / "m5_pilot_pathogen_scan.csv"
    if scan_path.exists():
        scan = pd.read_csv(scan_path)
        lines.append("## 12. Pilot A 病原扫描第一批结果")
        lines.append("")
        lines.append("本节使用锁定附录 `protocol/analysis_addendum_m5_pilot_ab.yaml`。主 FDR 仍是 0.05。统计命中只是观察，不升格为因果病原。")
        lines.append("")
        dna = scan.loc[(scan["cohort"] == "DRP006594") & (scan["molecule"] == "DNA")].copy()
        if not dna.empty:
            n_taxa = len(dna)
            n_gated = int(dna["kitome_gate"].eq("kitome_or_background").sum())
            hits = dna.loc[dna["primary_fdr_hit"].fillna(False)]
            lines.append(f"- `[O]` DRP006594 DNA 对比纳入 {int(dna['n_kd'].iloc[0])} 个 KD 和 {int(dna['n_control'].iloc[0])} 个对照。对照是 afebrile 加 healthy，afebrile 没有改写成 febrile。")
            lines.append(f"- `[O]` DNA 报告了 {n_taxa} 个属或种。其中 {n_gated} 个被 kitome 或背景规则挡住。")
            if hits.empty:
                lines.append("- `[O]` DNA 主对比在 FDR 0.05 后没有命中。")
            else:
                lines.append("| 层级 | 名称 | KD 检出 | 对照检出 | KD 中位 RPM | Mann-Whitney q | Fisher q | 标签 |")
                lines.append("|---|---|---:|---:|---:|---:|---:|---|")
                for row in hits.itertuples():
                    lines.append(
                        f"| {row.rank} | {row.name} | {int(row.kd_detected)}/{int(row.n_kd)} | {int(row.control_detected)}/{int(row.n_control)} | {_fmt(row.kd_median_rpm)} | {_fmt(row.mannwhitney_q)} | {_fmt(row.fisher_q)} | [O] |"
                    )
                lines.append("")
                lines.append("这些行是锁定对比里的统计观察。它们还要经过序列复杂度和覆盖均一性随访，不能写成病原结论。")
        lines.append("- `[U]` DRP006594 RNA 没有同分子对照，RNA 组间检验不可识别。")
        follow_path = TABLES / "m5_pilot_followup.csv"
        if follow_path.exists():
            follow = pd.read_csv(follow_path)
            dna_f = follow.loc[(follow["molecule"] == "DNA") & (follow["taxid"].astype(str) == "3418648") & (follow["group"] == "KD")]
            if not dna_f.empty:
                detected = dna_f.loc[dna_f["n_assigned_pairs"] > 0]
                lines.append(
                    f"- `[O]` Lentivirus equinfane 的 DNA 随访：KD 中 {len(detected)}/{len(dna_f)} 个样本有分配 read pair。这些样本的 unique sequence fraction 中位数为 {_fmt(detected['unique_fraction'].median())}，碱基熵中位数为 {_fmt(detected['median_base_entropy'].median())}。"
                )
                lines.append("- `[U]` 本地没有对应微生物参考基因组，覆盖均一性不可识别。没有为此额外下载基因组。")
            rna_f = follow.loc[(follow["molecule"] == "RNA") & (follow["taxid"].astype(str) == "3418648") & (follow["group"] == "KD")]
            if not rna_f.empty:
                lines.append(
                    f"- `[O]` 同一队列 RNA KD 样本中，该分类分配到的 pair 数中位数为 {_fmt(rna_f['n_assigned_pairs'].median())}。RNA 没有对照，所以这只是描述。"
                )
        if (scan["cohort"] == "SRP229553").any():
            lines.append("- `[U]` SRP229553 没有明确对照词，组间检验不可识别。DNA 和 RNA 没有合并。")
        else:
            lines.append("- `[U]` SRP229553 描述性扫描尚未完成。该队列没有明确对照词。")
        lines.append("- `[U]` GSE178491 锁定抽样仍是 seed=42 的 15 对 15。本轮先放下，年龄和性别匹配仍不可识别。")
        lines.append("- `[U]` SRP594059 的 BCR 分析本轮放下。NC 没有解码为健康或发热对照。")
        lines.append("- `[U]` HERV 没有预声明检测方法，本轮没有做 HERV 扫描。")
        lines.append("全量扫描行在 `m5_pilot_pathogen_scan.csv`，随访行在 `m5_pilot_followup.csv`。")
        lines.append("")

    (OUTPUTS / "causal_discovery_matrix.md").write_text("\n".join(lines), encoding="utf-8")
    write_ledger(build_extended_ledger())


if __name__ == "__main__":
    write_matrix()
