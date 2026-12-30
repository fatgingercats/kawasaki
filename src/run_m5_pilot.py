from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd

from src.common.paths import DATA_RAW, OUTPUTS, ROOT, TABLES
from src.common.stats import benjamini_hochberg
from src.m5_pilot.bcr_stats import (
    clone_table,
    diversity_metrics,
    group_compare,
    isotype_fractions,
    load_igh_report,
    permutation_public_count,
    public_keys,
)
from src.m5_pilot.kraken_report import parse_kraken_report
from src.m5_pilot.metadata import (
    drp006594_group,
    drp006594_molecule,
    fastq_bytes,
    gse178491_eligible,
    library_gate_srp594059,
    parse_gse178491_soft,
    sample_gse178491,
    srp229553_molecule,
    srp594059_group,
)
from src.m5_pilot.followup import write_followup
from src.m5_pilot.pathogen_stats import contrast_table, descriptive_table
from src.m5_pilot.stream_run import WORK, process_bcr_run, process_pathogen_run

META = DATA_RAW / "m5_pilot" / "meta"


def build_manifests() -> dict[str, pd.DataFrame]:
    TABLES.mkdir(parents=True, exist_ok=True)
    drp = pd.read_csv(META / "ena_DRP006594.tsv", sep="\t")
    drp["cohort"] = "DRP006594"
    drp["group"] = drp["sample_title"].map(drp006594_group)
    drp["molecule"] = drp["sample_title"].map(drp006594_molecule)
    drp["include_in_pilot"] = True
    drp["exclusion_reason"] = ""
    drp["fastq_bytes_sum"] = drp["fastq_bytes"].map(fastq_bytes)

    srp = pd.read_csv(META / "ena_SRP229553.tsv", sep="\t")
    srp["cohort"] = "SRP229553"
    srp["group"] = "KD_no_control_token"
    srp["molecule"] = [srp229553_molecule(a, t) for a, t in zip(srp["sample_alias"], srp["experiment_title"])]
    srp["include_in_pilot"] = True
    srp["exclusion_reason"] = "no explicit control token; descriptive scan only"
    srp["fastq_bytes_sum"] = srp["fastq_bytes"].map(fastq_bytes)

    ena = pd.read_csv(META / "ena_PRJNA739210.tsv", sep="\t")
    soft = parse_gse178491_soft(META / "GSE178491_family.soft.gz")
    eligible = gse178491_eligible(soft, ena)
    sampled = sample_gse178491(eligible, seed=42, n=15)
    sampled_runs = set(sampled["run_accession"])
    gse = ena.merge(soft, left_on="sample_alias", right_on="gsm", how="left")
    gse["cohort"] = "GSE178491"
    gse["molecule"] = "RNA"
    gse["group"] = "not_eligible"
    gse["include_in_pilot"] = False
    gse["exclusion_reason"] = "not acute ribosomal/globin-depletion KD or febrile control"
    elig_map = eligible.set_index("run_accession")["group"].to_dict()
    gse.loc[gse["run_accession"].isin(elig_map), "group"] = gse.loc[gse["run_accession"].isin(elig_map), "run_accession"].map(elig_map)
    gse.loc[gse["run_accession"].isin(elig_map), "exclusion_reason"] = "eligible but not selected by seed=42 sample of 15+15"
    gse.loc[gse["run_accession"].isin(sampled_runs), "include_in_pilot"] = True
    gse.loc[gse["run_accession"].isin(sampled_runs), "exclusion_reason"] = ""
    gse["fastq_bytes_sum"] = gse["fastq_bytes"].map(fastq_bytes)
    gse["age_sex_matching"] = "unidentifiable_no_explicit_age_or_sex"

    study = pd.read_csv(META / "ena_study_SRP594059.tsv", sep="\t").iloc[0]
    gate_ok, gate_note = library_gate_srp594059(study["study_title"], study["study_description"])
    bcr = pd.read_csv(META / "ena_SRP594059.tsv", sep="\t")
    bcr["cohort"] = "SRP594059"
    bcr["group"] = bcr["sample_alias"].map(srp594059_group)
    bcr["molecule"] = "RNA"
    bcr["include_in_pilot"] = bool(gate_ok)
    bcr["exclusion_reason"] = "" if gate_ok else gate_note
    bcr["library_gate"] = gate_note
    bcr["fastq_bytes_sum"] = bcr["fastq_bytes"].map(fastq_bytes)
    bcr["nc_decode"] = "NC token not decoded as healthy or febrile"

    manifests = {"DRP006594": drp, "SRP229553": srp, "GSE178491": gse, "SRP594059": bcr}
    summary = {
        "gse_eligible_kd": int((eligible["group"] == "KD").sum()),
        "gse_eligible_febrile": int((eligible["group"] == "febrile_control").sum()),
        "gse_sampled": sampled["run_accession"].tolist(),
        "srp594059_library_gate": gate_ok,
        "srp594059_library_note": gate_note,
        "age_sex_matching": "unidentifiable",
    }
    (META / "m5_sampling_lock.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    sampled.to_csv(META / "gse178491_seed42_sample.csv", index=False)
    return manifests


def process_cohort(frame: pd.DataFrame, kind: str, smallest_first: bool = True) -> list[dict]:
    rows = []
    todo = frame.loc[frame["include_in_pilot"]].copy()
    if smallest_first and "fastq_bytes_sum" in todo.columns:
        todo = todo.sort_values(by=["fastq_bytes_sum", "run_accession"], ascending=[True, True], na_position="last")
    for row in todo.itertuples(index=False):
        try:
            if kind == "pathogen":
                result = process_pathogen_run(row.run_accession, row.fastq_ftp, fastq_bytes=getattr(row, "fastq_bytes", None))
            else:
                result = process_bcr_run(row.run_accession, row.fastq_ftp)
            result["status"] = result.get("status", "completed")
        except Exception as exc:  # record and continue; do not invent a replacement sample
            result = {"run_accession": row.run_accession, "status": "failed", "error": str(exc)}
        result["cohort"] = row.cohort
        result["group"] = row.group
        result["molecule"] = row.molecule
        rows.append(result)
        print(row.cohort, row.run_accession, result["status"], flush=True)
    return rows


def load_existing_done_map(manifests: dict[str, pd.DataFrame]) -> dict[str, dict]:
    found: dict[str, dict] = {}
    for cohort, frame in manifests.items():
        subdir = "bcr" if cohort == "SRP594059" else "pathogen"
        for acc in frame["run_accession"]:
            done_path = WORK / subdir / str(acc) / "done.json"
            if done_path.exists():
                try:
                    found[str(acc)] = json.loads(done_path.read_text(encoding="utf-8"))
                except Exception:
                    pass
    return found


def taxon_long(manifest: pd.DataFrame) -> pd.DataFrame:
    rows = []
    done = manifest.loc[manifest["include_in_pilot"]]
    for row in done.itertuples(index=False):
        done_path = WORK / "pathogen" / row.run_accession / "done.json"
        report = WORK / "pathogen" / row.run_accession / "kraken.report"
        if not done_path.exists() or not report.exists():
            continue
        meta = json.loads(done_path.read_text(encoding="utf-8"))
        taxa = parse_kraken_report(report)
        raw = meta.get("raw_reads") or 0
        for taxon in taxa.itertuples(index=False):
            rpm = (taxon.clade_reads / raw * 1e6) if raw else math.nan
            rows.append(
                {
                    "cohort": row.cohort,
                    "run_accession": row.run_accession,
                    "group": row.group,
                    "molecule": row.molecule,
                    "rank": taxon.rank,
                    "taxid": taxon.taxid,
                    "name": taxon.name,
                    "clade_reads": taxon.clade_reads,
                    "rpm": rpm,
                    "raw_reads": raw,
                }
            )
    return pd.DataFrame(rows)


def write_pathogen_scan(manifests: dict[str, pd.DataFrame]) -> pd.DataFrame:
    frames = []
    drp = taxon_long(manifests["DRP006594"])
    if not drp.empty:
        dna = drp.loc[drp["molecule"].eq("DNA")].copy()
        dna["group"] = dna["group"].replace({"afebrile": "control", "healthy": "control"})
        frames.append(contrast_table(dna, "DRP006594", "DNA", "KD", "control"))
        rna = drp.loc[drp["molecule"].eq("RNA")]
        if not rna.empty:
            frames.append(descriptive_table(rna, "DRP006594", "RNA", "KD"))
    srp = taxon_long(manifests["SRP229553"])
    if not srp.empty:
        for molecule in ("DNA", "RNA"):
            block = srp.loc[srp["molecule"].eq(molecule)].copy()
            block["group"] = "KD"
            if not block.empty:
                frames.append(descriptive_table(block, "SRP229553", molecule, "KD"))
    gse = taxon_long(manifests["GSE178491"])
    if not gse.empty:
        frames.append(contrast_table(gse, "GSE178491", "RNA", "KD", "febrile_control"))
    scan = pd.concat([frame for frame in frames if frame is not None and not frame.empty], ignore_index=True)
    scan.to_csv(TABLES / "m5_pilot_pathogen_scan.csv", index=False)
    return scan


def write_sample_manifest(manifests: dict[str, pd.DataFrame], results: list[dict]) -> pd.DataFrame:
    result_map = load_existing_done_map(manifests)
    for row in results:
        result_map[row["run_accession"]] = row
    rows = []
    for cohort, frame in manifests.items():
        for row in frame.itertuples(index=False):
            rec = result_map.get(row.run_accession, {})
            rows.append(
                {
                    "cohort": cohort,
                    "run_accession": row.run_accession,
                    "sample_alias": getattr(row, "sample_alias", ""),
                    "sample_title": getattr(row, "sample_title", ""),
                    "group": row.group,
                    "molecule": row.molecule,
                    "include_in_pilot": bool(row.include_in_pilot),
                    "exclusion_reason": row.exclusion_reason,
                    "fastq_bytes": getattr(row, "fastq_bytes_sum", None),
                    "raw_reads": rec.get("raw_reads"),
                    "human_mapping_rate": rec.get("human_mapping_rate"),
                    "nonhuman_read_fraction": rec.get("nonhuman_read_fraction"),
                    "status": rec.get(
                        "status",
                        "deferred_this_round"
                        if row.include_in_pilot and cohort in {"GSE178491", "SRP594059"}
                        else ("not_processed" if row.include_in_pilot else "excluded"),
                    ),
                    "error": rec.get("error", ""),
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "m5_pilot_sample_manifest.csv", index=False)
    return out


def analyze_bcr(manifest: pd.DataFrame) -> pd.DataFrame:
    sample_clones = {}
    groups = {}
    metric_rows = []
    for row in manifest.loc[manifest["include_in_pilot"]].itertuples(index=False):
        report = WORK / "bcr" / row.run_accession / f"{row.run_accession}_report.tsv"
        if not report.exists():
            continue
        igh = load_igh_report(report)
        clones = clone_table(igh)
        sample_clones[row.run_accession] = clones
        groups[row.run_accession] = row.group
        metrics = diversity_metrics(clones)
        metrics.update(isotype_fractions(igh))
        metrics.update({"run_accession": row.run_accession, "group": row.group, "sample_alias": row.sample_alias})
        if not clones.empty:
            usage = clones.groupby("IGHV")["count"].sum()
            usage = usage / usage.sum()
            for gene, frac in usage.items():
                metrics[f"IGHV::{gene}"] = float(frac)
        metric_rows.append(metrics)
    metrics = pd.DataFrame(metric_rows).fillna({col: 0.0 for col in pd.DataFrame(metric_rows).columns if str(col).startswith("IGHV::")})
    rows = []
    if sample_clones:
        for case_name, case_labels in (("KD", {"KD"}), ("KD_or_KDCAL", {"KD", "KDCAL"})):
            for min_n in (2, 3):
                for mismatch in (False, True):
                    stat = permutation_public_count(
                        sample_clones,
                        groups,
                        case_labels,
                        {"NC"},
                        min_n,
                        mismatch,
                    )
                    rows.append(
                        {
                            "record_type": "public_clonotype_permutation",
                            "case_set": case_name,
                            "min_individuals": min_n,
                            "mismatch": "levenshtein_1" if mismatch else "exact",
                            **stat,
                            "evidence_label": "[O]",
                        }
                    )
        # detail rows for exact public clones in KD
        kd_clones = {s: sample_clones[s] for s, g in groups.items() if g == "KD"}
        for key in sorted(public_keys(kd_clones, 2, False)):
            owners = [s for s, clones in kd_clones.items() if ((clones["IGHV"] == key[0]) & (clones["IGHJ"] == key[1]) & (clones["CDR3aa"] == key[2])).any()]
            rows.append(
                {
                    "record_type": "public_clonotype_detail",
                    "case_set": "KD",
                    "IGHV": key[0],
                    "IGHJ": key[1],
                    "CDR3aa": key[2],
                    "n_individuals": len(owners),
                    "runs": ";".join(owners),
                    "evidence_label": "[O]",
                }
            )
        comparisons = []
        features = ["shannon", "clonality", "top10_fraction", "IgA", "IgG"]
        features += [col for col in metrics.columns if str(col).startswith("IGHV::")]
        for feature in features:
            for left, right in (("KD", "NC"), ("KDCAL", "NC"), ("KD", "KDCAL")):
                comparisons.append(group_compare(metrics, feature, left, right))
        comp = pd.DataFrame(comparisons)
        estimated = comp["status"].eq("estimated")
        comp.loc[estimated, "fdr_q"] = benjamini_hochberg(comp.loc[estimated, "pval"].tolist())
        for rec in comp.to_dict(orient="records"):
            rec["record_type"] = "group_comparison"
            rec["evidence_label"] = "[O]" if rec["status"] == "estimated" else "[U]"
            rows.append(rec)
        for rec in metrics.to_dict(orient="records"):
            rec["record_type"] = "sample_diversity"
            rec["evidence_label"] = "[O]"
            rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "m5_bcr_public_clonotypes.csv", index=False)
    return out


def main(stage: str = "metadata") -> None:
    manifests = build_manifests()
    if stage == "metadata":
        print(json.dumps(json.loads((META / "m5_sampling_lock.json").read_text()), indent=2))
        return
    results = []
    if stage in {"srp229553", "small", "pilot_a", "all"}:
        results.extend(process_cohort(manifests["DRP006594"], "pathogen"))
        results.extend(process_cohort(manifests["SRP229553"], "pathogen"))
    if stage in {"gse178491", "pilot_a", "all"}:
        results.extend(process_cohort(manifests["GSE178491"], "pathogen"))
    if stage in {"srp229553", "gse178491", "small", "pilot_a", "all", "refresh"}:
        scan = write_pathogen_scan(manifests)
        write_followup(
            pd.concat([manifests["DRP006594"], manifests["SRP229553"], manifests["GSE178491"]], ignore_index=True),
            scan,
        )
    if stage in {"pilot_b", "all"}:
        gate = json.loads((META / "m5_sampling_lock.json").read_text())["srp594059_library_gate"]
        if gate:
            results.extend(process_cohort(manifests["SRP594059"], "bcr"))
            analyze_bcr(manifests["SRP594059"])
        else:
            pd.DataFrame(
                [{"record_type": "library_gate", "status": "unidentifiable", "evidence_label": "[U]"}]
            ).to_csv(TABLES / "m5_bcr_public_clonotypes.csv", index=False)
    elif stage == "refresh":
        bcr_done = [acc for acc in manifests["SRP594059"]["run_accession"] if (WORK / "bcr" / str(acc) / f"{acc}_report.tsv").exists()]
        if bcr_done:
            analyze_bcr(manifests["SRP594059"])
    elif stage == "small" and not (TABLES / "m5_bcr_public_clonotypes.csv").exists():
        pd.DataFrame(
            [
                {
                    "record_type": "deferred_this_round",
                    "status": "unidentifiable",
                    "evidence_label": "[U]",
                    "notes": "SRP594059 BCR was deferred so the small pathogen cohorts could finish first. NC remains undecoded. No CDR3 result is reported.",
                }
            ]
        ).to_csv(TABLES / "m5_bcr_public_clonotypes.csv", index=False)
    write_sample_manifest(manifests, results)
    (OUTPUTS / "m5_pilot_handoff.json").write_text(json.dumps({"stage": stage, "n_results": len(results)}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else "metadata")
