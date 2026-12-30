from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path

from src.common.paths import DATA_RAW

FILES = {
    "GCST90013537.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013537/harmonised/33772158-GCST90013537-EFO_0004246.h.tsv.gz",
    "GCST90081484.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90081001-GCST90082000/GCST90081484/harmonised/34662886-GCST90081484-EFO_0003931.h.tsv.gz",
    "GCST90025984.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90025001-GCST90026000/GCST90025984/harmonised/34226706-GCST90025984-EFO_0004587.h.tsv.gz",
    "GCST90025977.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90025001-GCST90026000/GCST90025977/harmonised/34226706-GCST90025977-EFO_0004833.h.tsv.gz",
    "GCST90025967.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90025001-GCST90026000/GCST90025967/harmonised/34226706-GCST90025967-EFO_0004631.h.tsv.gz",
    "GCST90652548.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90652001-GCST90653000/GCST90652548/harmonised/GCST90652548.h.tsv.gz",
    "GCST90018950.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018950/harmonised/GCST90018950.h.tsv.gz",
    "GCST90018961.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018961/harmonised/GCST90018961.h.tsv.gz",
    "GCST90014022.h.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90014001-GCST90015000/GCST90014022/harmonised/34017140-GCST90014022-EFO_0003923.h.tsv.gz",
}


def gzip_ok(path: Path) -> bool:
    try:
        subprocess.check_call(["gzip", "-t", str(path)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return True
    except subprocess.CalledProcessError:
        return False


def download_all() -> list[dict]:
    dest_dir = DATA_RAW / "m2_gwas" / "files"
    dest_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, url in FILES.items():
        dest = dest_dir / name
        for attempt in range(1, 8):
            cmd = [
                "curl", "-fL", "--http1.1", "--retry", "4", "--retry-delay", "2",
                "--max-time", "0", "-C", "-", "-o", str(dest), url,
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            ok = dest.exists() and gzip_ok(dest)
            if ok:
                break
            if dest.exists() and not gzip_ok(dest):
                dest.unlink()
        sha = None
        if dest.exists():
            digest = hashlib.sha256()
            with dest.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(chunk)
            sha = digest.hexdigest()
        rows.append({"file": name, "url": url, "ok": dest.exists() and gzip_ok(dest), "bytes": dest.stat().st_size if dest.exists() else 0, "sha256": sha})
    return rows


if __name__ == "__main__":
    for row in download_all():
        print(row)
