from __future__ import annotations

import hashlib
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from src.common.http_client import AuditClient
from src.common.paths import DATA_RAW, TABLES
from src.m0_discovery.ncbi import esearch
from src.m3_omics_forensics.ensembl_map import load_ensembl_to_symbol
from src.m3_omics_forensics.gene_sets import resolve_gene_sets, load_reactome_gmt
from src.m3_omics_forensics.matrix_io import (
    collapse_to_symbols,
    load_gpl_symbol_map,
    parse_series_matrix,
    parse_soft_samples,
)
from src.m3_omics_forensics.metadata_audit import classify_geo_record
from src.m3_omics_forensics.scores import choose_subtypes, fdr_within, mannwhitney_contrast, pathway_score

RAW = DATA_RAW / "m3_omics"
GEO = RAW / "geo"
MAX_BYTES = 250_000_000
CONTRASTS = [
    ("KD", "healthy", "KD_vs_healthy"),
    ("KD", "viral", "KD_vs_viral"),
    ("KD", "bacterial", "KD_vs_bacterial"),
    ("KD", "MIS-C", "KD_vs_MIS-C"),
    ("MIS-C", "healthy", "MIS-C_vs_healthy"),
    ("MIS-C", "viral", "MIS-C_vs_viral"),
    ("MIS-C", "bacterial", "MIS-C_vs_bacterial"),
]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _curl(url: str, dest: Path) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return {"url": url, "path": str(dest), "status": "reused", "bytes": dest.stat().st_size, "sha256": _sha256(dest)}
    result = subprocess.run(
        ["curl", "-L", "--http1.1", "--retry", "3", "--retry-all-errors", "--max-time", "300", "-o", str(dest), "-w", "%{http_code}", url],
        check=False,
        capture_output=True,
        text=True,
    )
    code = (result.stdout or "").strip()
    ok = dest.exists() and dest.stat().st_size > 0 and code == "200"
    if not ok and dest.exists():
        dest.unlink()
    record = {
        "url": url,
        "path": str(dest) if ok else None,
        "status": code,
        "bytes": dest.stat().st_size if ok else 0,
        "sha256": _sha256(dest) if ok else None,
        "stderr": (result.stderr or "")[-300:],
    }
    dest.with_suffix(dest.suffix + ".meta.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record


def geo_stub(accession: str) -> str:
    digits = accession.replace("GSE", "")
    if len(digits) <= 3:
        return "GSEnnn"
    return f"GSE{digits[:-3]}nnn"


def series_matrix_url(accession: str) -> str:
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_stub(accession)}/{accession}/matrix/{accession}_series_matrix.txt.gz"


def load_inventory() -> pd.DataFrame:
    frames = []
    for name in ("m1_geo_kd_inventory.csv", "m1_geo_misc_inventory.csv"):
        frame = pd.read_csv(TABLES / name)
        frame["inventory"] = name
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def build_audit(client: AuditClient) -> pd.DataFrame:
    inventory = load_inventory()
    rows = []
    seen = set()
    for record in inventory.to_dict("records"):
        classified = classify_geo_record(record)
        classified["inventory"] = record["inventory"]
        classified["title"] = record.get("title")
        classified["live_gse_count"] = None
        classified["live_verified"] = False
        accession = classified["accession"]
        if classified["include_for_expression"] and accession not in seen:
            query = esearch(client, "gds", f"{accession}[ACCN] AND GSE[ETYP]", f"esearch_{accession}", retmax=5)
            classified["live_gse_count"] = query.get("count")
            classified["live_verified"] = bool(query.get("count") == 1 and query.get("ok"))
            if not classified["live_verified"]:
                classified["include_for_expression"] = False
                classified["exclusion_reasons"] = (classified["exclusion_reasons"] + ";live_ncbi_verification_failed").strip(";")
                classified["evidence_label"] = "[U]"
        seen.add(accession)
        rows.append(classified)
    audit = pd.DataFrame(rows)
    audit.to_csv(TABLES / "m3_omics_metadata_audit.csv", index=False)
    return audit


def retrieve_processed(accession: str) -> dict:
    matrix_path = GEO / f"{accession}_series_matrix.txt.gz"
    matrix_rec = _curl(series_matrix_url(accession), matrix_path)
    parsed = None
    if matrix_rec.get("path"):
        parsed = parse_series_matrix(matrix_path)
    expression = None if parsed is None else parsed.get("expression")
    samples = [] if parsed is None else parsed.get("samples") or []
    source = "series_matrix" if expression is not None else None
    if expression is None:
        suppl_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_stub(accession)}/{accession}/suppl/"
        listing = _curl(suppl_url, GEO / f"{accession}_suppl_index.html")
        names = []
        if listing.get("path"):
            html = Path(listing["path"]).read_text(encoding="utf-8", errors="replace")
            names = re.findall(r'href="([^"]+)"', html)
        candidates = [
            name
            for name in names
            if re.search(r"(count|processed|normali[sz]ed|fpkm|tpm|expression)", name, flags=re.I)
            and name.endswith((".csv.gz", ".txt.gz", ".tsv.gz", ".csv", ".txt", ".tsv"))
            and "filelist" not in name
        ]
        for name in candidates:
            dest = GEO / f"{accession}_{Path(name).name}"
            rec = _curl(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_stub(accession)}/{accession}/suppl/{name}", dest)
            if rec.get("path") and rec.get("bytes", 0) <= MAX_BYTES:
                try:
                    frame = pd.read_csv(dest, sep=None, engine="python")
                except Exception:
                    continue
                if frame.shape[0] > 10 and frame.shape[1] > 2:
                    expression = frame
                    source = f"suppl:{name}"
                    break
        soft_path = GEO / f"{accession}_family.soft.gz"
        soft_rec = _curl(
            f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_stub(accession)}/{accession}/soft/{accession}_family.soft.gz",
            soft_path,
        )
        if (not samples) and soft_rec.get("path") and soft_rec.get("bytes", 0) < 50_000_000:
            samples = parse_soft_samples(soft_path)
    return {
        "accession": accession,
        "matrix": matrix_rec,
        "parsed_platform": None if parsed is None else parsed.get("platform"),
        "samples": samples,
        "expression": expression,
        "expression_source": source,
    }


def expression_to_symbols(retrieved: dict, gpl_maps: dict, ensembl_map: dict) -> pd.DataFrame:
    expr = retrieved["expression"]
    if expr is None:
        return pd.DataFrame()
    if isinstance(expr, pd.DataFrame) and "feature_id" not in expr.columns and expr.index.name != "feature_id":
        # supplementary table
        frame = expr.copy()
        symbol_col = next((col for col in frame.columns if str(col).lower() in {"genename", "gene_symbol", "symbol", "gene"}), None)
        id_col = frame.columns[0]
        sample_cols = [col for col in frame.columns if col not in {id_col, symbol_col, "ensembl_gene_id", "geneID", "gene_id"}]
        numeric = frame[sample_cols].apply(pd.to_numeric, errors="coerce")
        if symbol_col:
            numeric.index = frame[symbol_col].astype(str)
        else:
            ids = frame[id_col].astype(str).str.replace(r"\.\d+$", "", regex=True)
            numeric.index = [ensembl_map.get(item, item) for item in ids]
        numeric = numeric.groupby(level=0).mean()
        return numeric
    platform = retrieved.get("parsed_platform")
    probe_map = gpl_maps.get(platform, {})
    symbols = collapse_to_symbols(expr, probe_map)
    if symbols.empty:
        renamed = expr.copy()
        renamed.index = [ensembl_map.get(str(idx).split(".")[0], str(idx)) for idx in renamed.index]
        symbols = renamed.apply(pd.to_numeric, errors="coerce").groupby(level=0).mean()
    return symbols


def align_samples(symbols: pd.DataFrame, samples: list[dict], accession: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    sample_table = pd.DataFrame(samples)
    if sample_table.empty or symbols.empty:
        return pd.DataFrame(), sample_table
    columns = list(symbols.columns)
    mapping = {}
    if set(sample_table.get("sample_id", pd.Series(dtype=str))).intersection(columns):
        for sample in samples:
            if sample["sample_id"] in symbols.columns:
                mapping[sample["sample_id"]] = sample
    else:
        for sample in samples:
            title = sample.get("title") or ""
            token = sample.get("matrix_column")
            if not token and "sample:" in title:
                token = title.split("sample:", 1)[1].strip()
            if token and token in symbols.columns:
                mapping[token] = sample
            else:
                for col in columns:
                    if col and col in title:
                        mapping[col] = sample
                        break
    if not mapping:
        return pd.DataFrame(), sample_table
    aligned = symbols.loc[:, list(mapping)]
    meta = pd.DataFrame(
        [
            {
                "accession": accession,
                "matrix_column": col,
                "sample_id": mapping[col].get("sample_id"),
                "label": mapping[col].get("label"),
                "label_text": mapping[col].get("label_text"),
            }
            for col in mapping
        ]
    )
    return aligned, meta


def maybe_log_normalize(expr: pd.DataFrame) -> pd.DataFrame:
    values = expr.to_numpy(dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return expr
    # Count-like matrices are non-negative and contain integers or large library totals.
    if np.nanmin(finite) >= 0 and np.nanmax(finite) > 50 and np.allclose(finite, np.round(finite), equal_nan=True):
        library = expr.sum(axis=0).replace(0, np.nan)
        return np.log1p(expr.div(library, axis=1) * 1_000_000)
    return expr


def run_m3() -> dict:
    RAW.mkdir(parents=True, exist_ok=True)
    GEO.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    client = AuditClient(RAW / "ncbi", min_interval=0.34, timeout=60)
    audit = build_audit(client)
    included = sorted(audit.loc[audit["include_for_expression"], "accession"].unique())

    gmt_path = RAW / "reactome" / "ReactomePathways.gmt"
    gene_sets = resolve_gene_sets(load_reactome_gmt(gmt_path))
    (RAW / "reactome" / "gene_sets_locked.json").write_text(
        json.dumps(
            {
                axis: {k: v for k, v in payload.items() if k != "genes"} | {"n_genes": len(payload["genes"]), "genes": payload["genes"]}
                for axis, payload in gene_sets.items()
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    gpl_path = RAW / "platforms" / "GPL10558.annot.gz"
    gpl_maps = {"GPL10558": load_gpl_symbol_map(gpl_path)} if gpl_path.exists() else {}
    ensembl_map = load_ensembl_to_symbol(
        RAW / "ncbi_gene" / "gene2ensembl.gz",
        RAW / "ncbi_gene" / "Homo_sapiens.gene_info.gz",
    )

    score_rows = []
    comparison_rows = []
    retrieval_rows = []
    for accession in included:
        retrieved = retrieve_processed(accession)
        platform = retrieved.get("parsed_platform")
        if platform and platform not in gpl_maps and str(platform).startswith("GPL"):
            annot = RAW / "platforms" / f"{platform}.annot.gz"
            digits = platform.replace("GPL", "")
            stub = f"GPL{digits[:-3]}nnn" if len(digits) > 3 else "GPLnnn"
            rec = _curl(f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{stub}/{platform}/annot/{platform}.annot.gz", annot)
            if rec.get("path"):
                gpl_maps[platform] = load_gpl_symbol_map(annot)
        symbols = expression_to_symbols(retrieved, gpl_maps, ensembl_map)
        aligned, meta = align_samples(symbols, retrieved.get("samples") or [], accession)
        retrieval_rows.append(
            {
                "accession": accession,
                "expression_source": retrieved.get("expression_source"),
                "platform": platform,
                "n_symbol_rows": int(symbols.shape[0]),
                "n_aligned_samples": int(aligned.shape[1]),
                "label_counts": json.dumps(meta["label"].value_counts().to_dict() if not meta.empty else {}, ensure_ascii=False),
            }
        )
        if aligned.empty:
            continue
        scored = maybe_log_normalize(aligned)
        axis_scores = {}
        for axis, payload in gene_sets.items():
            if payload["status"] != "locked":
                for col in scored.columns:
                    score_rows.append(
                        {
                            "accession": accession,
                            "sample": col,
                            "label": meta.loc[meta["matrix_column"] == col, "label"].iloc[0],
                            "axis": axis,
                            "score": None,
                            "n_genes_present": 0,
                            "subtype": None,
                            "status": "unidentifiable",
                            "evidence_label": "[U]",
                            "notes": "Reactome pathway name was not resolved",
                        }
                    )
                continue
            present = [gene for gene in payload["genes"] if gene in scored.index]
            scores = pathway_score(scored, payload["genes"], min_genes=5)
            axis_scores[axis] = scores
            for col, value in scores.items():
                score_rows.append(
                    {
                        "accession": accession,
                        "sample": col,
                        "label": meta.loc[meta["matrix_column"] == col, "label"].iloc[0],
                        "axis": axis,
                        "score": value,
                        "n_genes_present": len(present),
                        "subtype": None,
                        "status": "estimated" if pd.notna(value) else "unidentifiable",
                        "evidence_label": "[O]" if pd.notna(value) else "[U]",
                        "notes": "within-cohort gene z-score mean; labels not used in scoring",
                    }
                )
        score_frame = pd.DataFrame(axis_scores)
        subtypes = choose_subtypes(score_frame)
        if subtypes["status"] == "estimated":
            for row in score_rows:
                if row["accession"] == accession and row["sample"] in subtypes["labels"]:
                    row["subtype"] = subtypes["labels"][row["sample"]]
                    row["subtype_k"] = subtypes["k"]
                    row["subtype_silhouette"] = subtypes["silhouette"]
        labels = meta.set_index("matrix_column")["label"]
        block = []
        for axis, scores in axis_scores.items():
            series = pd.Series(scores)
            for left, right, name in CONTRASTS:
                result = mannwhitney_contrast(series, labels, left, right)
                block.append(
                    {
                        "accession": accession,
                        "contrast": name,
                        "axis": axis,
                        "n_left": result["n_left"],
                        "n_right": result["n_right"],
                        "median_left": result["median_left"],
                        "median_right": result["median_right"],
                        "statistic": result["statistic"],
                        "pval": result["pval"],
                        "status": result["status"],
                        "evidence_label": "[O]" if result["status"] == "estimated" else "[U]",
                        "notes": "within-cohort Mann-Whitney on label-blind pathway scores",
                    }
                )
        comparison_rows.extend(fdr_within(block))

    pd.DataFrame(retrieval_rows).to_csv(TABLES / "m3_processed_matrix_retrieval.csv", index=False)
    pd.DataFrame(score_rows).to_csv(TABLES / "m3_host_pathway_scores_and_subtypes.csv", index=False)
    pd.DataFrame(comparison_rows).to_csv(TABLES / "m3_kd_vs_misc_comparison.csv", index=False)
    return {
        "audit_rows": int(len(audit)),
        "included_accessions": len(included),
        "scored_accessions": int(pd.DataFrame(retrieval_rows)["n_aligned_samples"].gt(0).sum()) if retrieval_rows else 0,
        "score_rows": len(score_rows),
        "comparison_rows": len(comparison_rows),
        "unresolved_axes": [axis for axis, payload in gene_sets.items() if payload["status"] != "locked"],
    }


if __name__ == "__main__":
    print(json.dumps(run_m3(), indent=2))
