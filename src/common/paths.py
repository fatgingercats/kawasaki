from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT / "protocol"
DATA_RAW = ROOT / "data" / "raw"
DATA_PROCESSED = ROOT / "data" / "processed"
OUTPUTS = ROOT / "outputs"
TABLES = OUTPUTS / "tables"
FIGURES = OUTPUTS / "figures"
TESTS = ROOT / "tests"
CONFIG_PATH = PROTOCOL / "analysis_config.yaml"
CONFIG_LOCK_PATH = PROTOCOL / "analysis_config.lock.json"
REGISTRY_PATH = PROTOCOL / "data_sources_registry.csv"
LEDGER_PATH = OUTPUTS / "negative_and_null_ledger.csv"


def ensure_directories() -> None:
    for path in (
        PROTOCOL,
        DATA_RAW,
        DATA_PROCESSED,
        OUTPUTS,
        TABLES,
        FIGURES,
        TESTS,
        DATA_RAW / "m0_env",
        DATA_RAW / "m1_discovery",
        DATA_PROCESSED / "m1_discovery",
    ):
        path.mkdir(parents=True, exist_ok=True)
