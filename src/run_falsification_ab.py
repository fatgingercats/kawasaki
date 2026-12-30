from __future__ import annotations

import json

import pandas as pd

from src.common.paths import DATA_PROCESSED, DATA_RAW, OUTPUTS, TABLES, ensure_directories
from src.m3_omics_forensics.confounder_audit import (
    AUDIT_COHORTS,
    completeness_rows,
    contrast_rows,
    paired_rows,
    parse_matrix_fields,
)
from src.m4_matrix.write_matrix import write_matrix
from src.m4_secular_apc.wave26_age_baseline import (
    build_overshoot_table,
    decode_wave26_text,
    derive_age_groups,
    derive_wave27_infant_rows,
    later_year_rows,
    parse_wave26_table3,
    parse_wave27_table2,
    verify_wave26_mapping,
    verify_wave26_table,
    verify_wave27_table,
)


def run_test_a() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    raw = (DATA_PROCESSED / "m2_pdf_full" / "wave26.txt").read_text(encoding="utf-8")
    decoded = decode_wave26_text(raw)
    mapping = verify_wave26_mapping(decoded)
    table = parse_wave26_table3(decoded)
    table_check = verify_wave26_table(table)
    baseline = pd.concat([derive_age_groups(table, 2019), derive_age_groups(table, 2020)], ignore_index=True)

    wave27 = (DATA_PROCESSED / "m2_pdf_full" / "wave27.txt").read_text(encoding="utf-8")
    wave27_table = parse_wave27_table2(wave27)
    wave27_check = verify_wave27_table(wave27_table)
    infant = derive_wave27_infant_rows(wave27_check["table"])

    later = later_year_rows(pd.read_csv(TABLES / "m4_japan_age_incidence_2021_2024.csv"))
    complete = pd.concat([baseline, infant, later], ignore_index=True)
    complete = complete.sort_values(["year", "age_group"]).reset_index(drop=True)
    overshoot = build_overshoot_table(complete, pd.read_csv(TABLES / "m4_age_rebound_ratios.csv"))

    verification = {
        "mapping": mapping,
        "wave26_table": {key: table_check[key] for key in ("n_checks", "n_passed", "status")},
        "wave27_table": {key: wave27_check[key] for key in ("n_checks", "status")},
        "wave27_checks": wave27_check["checks"],
        "wave26_checks": table_check["checks"],
    }
    return complete, overshoot, verification


def run_test_b() -> pd.DataFrame:
    scores = pd.read_csv(TABLES / "m3_host_pathway_scores_and_subtypes.csv")
    geo = DATA_RAW / "m3_omics" / "geo"
    metadata = {}
    rows = []
    for accession in [*AUDIT_COHORTS, "GSE345987", "GSE73463"]:
        frame = parse_matrix_fields(geo / f"{accession}_series_matrix.txt.gz")
        metadata[accession] = frame
        rows.extend(completeness_rows(accession, frame))
    rows.extend(contrast_rows(scores, metadata))
    rows.extend(paired_rows(scores, metadata))
    return pd.DataFrame(rows)


def main() -> None:
    ensure_directories()
    complete, overshoot, verification = run_test_a()
    complete.to_csv(TABLES / "m4_age_incidence_2019_2024_complete.csv", index=False)
    overshoot.to_csv(TABLES / "m4_age_overshoot_vs_2019.csv", index=False)
    (OUTPUTS / "m4_wave26_mapping_verification.json").write_text(
        json.dumps(verification, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    audit = run_test_b()
    audit.to_csv(TABLES / "m3_confounder_ivig_age_audit.csv", index=False)
    write_matrix()


if __name__ == "__main__":
    main()
