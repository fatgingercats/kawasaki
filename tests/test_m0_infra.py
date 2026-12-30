from pathlib import Path

from src.common.config import load_config, lock_config, verify_config_lock
from src.common.paths import CONFIG_LOCK_PATH, CONFIG_PATH, ROOT, ensure_directories


REQUIRED_DIRS = [
    "protocol",
    "data/raw",
    "data/processed",
    "src/common",
    "src/m0_discovery",
    "src/m1_genetic_mr",
    "src/m2_spatiotemporal_panel",
    "src/m3_omics_forensics",
    "src/m4_secular_apc",
    "outputs/tables",
    "outputs/figures",
    "tests",
]


def test_required_directories_exist():
    ensure_directories()
    for rel in REQUIRED_DIRS:
        assert (ROOT / rel).is_dir(), rel


def test_preregistered_config_has_locked_windows_and_controls():
    config = load_config()
    assert config["locked"] is True
    assert config["statistics"]["fdr_threshold"] == 0.05
    assert config["hard_constraints"]["download_large_fastq_in_m0_m1"] is False
    assert config["module_2_spatiotemporal_panel"]["lag_weeks"] == [0, 1, 2, 3, 4, 5, 6, 7, 8]
    assert len(config["module_1_genetic_mr"]["negative_control_outcomes"]) >= 2
    assert config["module_3_omics_forensics"]["raw_fastq_download_in_m1"] is False
    text = CONFIG_PATH.read_text(encoding="utf-8")
    assert "GSE73461" not in text
    assert "GCST" not in text
    import re
    assert re.search(r"GSE\d+", text) is None
    assert re.search(r"GCST\d+", text) is None


def test_config_lock_roundtrip(tmp_path: Path):
    temporary = tmp_path / "config.lock.json"
    lock_config(lock_path=temporary)
    verify_config_lock(lock_path=temporary)
    verify_config_lock()
    assert CONFIG_LOCK_PATH.exists()


def test_python_version_meets_prd():
    import sys

    assert sys.version_info >= (3, 10)
