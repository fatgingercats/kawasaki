from pathlib import Path

import pandas as pd

from src.common.paths import REGISTRY_PATH, TABLES


def test_registry_exists_and_has_live_rows():
    assert REGISTRY_PATH.exists()
    df = pd.read_csv(REGISTRY_PATH)
    assert len(df) >= 10
    assert set(["source_id", "url", "sha256", "access_status", "evidence_label"]).issubset(df.columns)
    assert (df["evidence_label"].isin(["[O]", "[C]", "[U]"])).all()


def test_feasibility_covers_four_modules():
    path = TABLES / "m1_module_feasibility.csv"
    assert path.exists()
    df = pd.read_csv(path)
    assert set(df["module"]) >= {"M1", "M2", "M3", "M4"}


def test_no_fastq_downloaded():
    raw = Path("data/raw")
    fastq = list(raw.rglob("*.fastq")) + list(raw.rglob("*.fastq.gz")) + list(raw.rglob("*.fq.gz"))
    # M5 pilot has a separate sequencing addendum.
    assert [p for p in fastq if p.relative_to(raw).parts[0] != "m5_pilot"] == []
