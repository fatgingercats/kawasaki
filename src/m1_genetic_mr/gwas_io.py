from __future__ import annotations

import gzip
import math
from pathlib import Path

import pandas as pd


COLUMN_ALIASES = {
    "rsid": ["hm_rsid", "rsid", "rs_id", "variant_id", "snp"],
    "chrom": ["hm_chrom", "chromosome", "chr", "chrom"],
    "pos": ["hm_pos", "base_pair_location", "position", "pos"],
    "effect_allele": ["hm_effect_allele", "effect_allele", "ALLELE1"],
    "other_allele": ["hm_other_allele", "other_allele", "ALLELE0"],
    "beta": ["hm_beta", "beta"],
    "se": ["standard_error", "se", "hm_se"],
    "or": ["hm_odds_ratio", "odds_ratio", "or"],
    "eaf": ["hm_effect_allele_frequency", "effect_allele_frequency", "eaf", "A1FREQ"],
    "pval": ["p_value", "pval", "p"],
    "n": ["n", "N", "sample_size"],
}


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def _pick(columns: list[str], aliases: list[str]) -> str | None:
    lower = {c.lower(): c for c in columns}
    for alias in aliases:
        if alias.lower() in lower:
            return lower[alias.lower()]
    return None


def _alias_indexes(header: list[str], aliases: list[str]) -> list[int]:
    lower = {c.lower(): i for i, c in enumerate(header)}
    found = []
    for alias in aliases:
        idx = lower.get(alias.lower())
        if idx is not None and idx not in found:
            found.append(idx)
    return found


def _first_text(parts: list[str], indexes: list[int]) -> str:
    for idx in indexes:
        if idx < len(parts):
            value = str(parts[idx]).strip()
            if value and value not in {"NA", "NaN", "nan", "."}:
                return value
    return ""


def _first_float(parts: list[str], indexes: list[int]) -> float | None:
    for idx in indexes:
        if idx < len(parts):
            value = _to_float(parts[idx])
            if value is not None:
                return value
    return None


def reconstruct_kd_meta_effects(*, or_khor, se_khor, score_new, info_new) -> dict | None:
    """Rebuild GCST90013537 meta effects from deposited component fields.

    The catalog harmonised file keeps only p-values. The original deposit stores
    Khor log-OR/SE and a score/info pair for the new cohort. Inverse-variance
    combination uses those published components; it does not invent missing effects.
    """
    components: list[tuple[float, float]] = []
    or_k = _to_float(or_khor)
    se_k = _to_float(se_khor)
    score = _to_float(score_new)
    info = _to_float(info_new)
    if or_k is not None and or_k > 0 and se_k is not None and se_k > 0:
        components.append((math.log(or_k), se_k))
    if score is not None and info is not None and info > 0:
        components.append((score / info, 1.0 / math.sqrt(info)))
    if not components:
        return None
    weights = [1.0 / (se**2) for _, se in components]
    beta = sum(w * b for w, (b, _) in zip(weights, components)) / sum(weights)
    se = math.sqrt(1.0 / sum(weights))
    return {"beta": float(beta), "se": float(se), "n_components": len(components)}


def _to_float(value):
    if value is None:
        return None
    text = str(value).strip()
    if text in {"", "NA", "NaN", "nan", "."}:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def read_sumstats(path: Path, *, pmax: float | None = None, rsids: set[str] | None = None) -> pd.DataFrame:
    with _open_text(path) as handle:
        header = [col.strip() for col in handle.readline().rstrip("\n").split("\t")]
        idx = {key: _alias_indexes(header, aliases) for key, aliases in COLUMN_ALIASES.items()}
        rows = []
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            rsid = _first_text(parts, idx["rsid"])
            if not str(rsid).startswith("rs"):
                continue
            if rsids is not None and rsid not in rsids:
                continue
            pval = _first_float(parts, idx["pval"])
            if pmax is not None and (pval is None or pval > pmax):
                continue
            beta = _first_float(parts, idx["beta"])
            se = _first_float(parts, idx["se"])
            odds = _first_float(parts, idx["or"])
            if beta is None and odds is not None and odds > 0:
                beta = math.log(odds)
            if beta is None or se is None or se <= 0:
                continue
            chrom = _first_text(parts, idx["chrom"]) or None
            rows.append(
                {
                    "snp": rsid,
                    "chrom": chrom,
                    "pos": _first_float(parts, idx["pos"]),
                    "effect_allele": _first_text(parts, idx["effect_allele"]) or None,
                    "other_allele": _first_text(parts, idx["other_allele"]) or None,
                    "beta": beta,
                    "se": se,
                    "eaf": _first_float(parts, idx["eaf"]),
                    "pval": pval,
                    "n": _first_float(parts, idx["n"]),
                }
            )
    return pd.DataFrame(rows)


def _row_from_parts(parts: list[str], idx: dict[str, list[int]]) -> dict | None:
    rsid = _first_text(parts, idx["rsid"])
    if not str(rsid).startswith("rs"):
        return None
    beta = _first_float(parts, idx["beta"])
    se = _first_float(parts, idx["se"])
    odds = _first_float(parts, idx["or"])
    if beta is None and odds is not None and odds > 0:
        beta = math.log(odds)
    if beta is None or se is None or se <= 0:
        return None
    chrom = (_first_text(parts, idx["chrom"]) or "").replace("chr", "") or None
    return {
        "snp": rsid,
        "chrom": chrom,
        "pos": _first_float(parts, idx["pos"]),
        "effect_allele": _first_text(parts, idx["effect_allele"]) or None,
        "other_allele": _first_text(parts, idx["other_allele"]) or None,
        "beta": beta,
        "se": se,
        "eaf": _first_float(parts, idx["eaf"]),
        "pval": _first_float(parts, idx["pval"]),
        "n": _first_float(parts, idx["n"]),
    }


def extract_region(path: Path, chrom: str, start: int, end: int) -> pd.DataFrame:
    return extract_windows(path, [("region", chrom, start, end)]).get("region", pd.DataFrame())


def extract_windows(path: Path, windows: list[tuple[str, str, int, int]]) -> dict[str, pd.DataFrame]:
    """Extract several chrom/start/end windows in one pass over a sumstats file."""
    prepared = [(key, str(chrom).replace("chr", ""), int(start), int(end)) for key, chrom, start, end in windows]
    buckets: dict[str, list[dict]] = {key: [] for key, _, _, _ in prepared}
    if str(path).endswith(".csv"):
        df = pd.read_csv(path)
        out = {}
        for key, chrom, start, end in prepared:
            chrom_s = df["chrom"].astype(str).str.replace("chr", "", regex=False)
            out[key] = df.loc[(chrom_s == chrom) & (df["pos"] >= start) & (df["pos"] <= end)].copy()
        return out
    with _open_text(path) as handle:
        header = [col.strip() for col in handle.readline().rstrip("\n").split("\t")]
        idx = {key: _alias_indexes(header, aliases) for key, aliases in COLUMN_ALIASES.items()}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            row_chrom = (_first_text(parts, idx["chrom"]) or "").replace("chr", "")
            pos = _first_float(parts, idx["pos"])
            if not row_chrom or pos is None:
                continue
            hits = [key for key, chrom, start, end in prepared if row_chrom == chrom and start <= pos <= end]
            if not hits:
                continue
            rec = _row_from_parts(parts, idx)
            if rec is None:
                continue
            for key in hits:
                buckets[key].append(rec)
    return {key: pd.DataFrame(rows) for key, rows in buckets.items()}


def _norm_chrom(value: str | None) -> str:
    return str(value or "").replace("chr", "").strip()


def _allele_key(a1: str | None, a2: str | None) -> tuple[str, str]:
    left = str(a1 or "").upper()
    right = str(a2 or "").upper()
    return tuple(sorted((left, right)))


def build_harmonised_rsid_map(path: Path) -> dict[tuple[str, str, str, str], dict]:
    """Map unique harmonised KD rows by exact p-value, alleles and chromosome.

    The deposited original GCST90013537 coordinates do not match the harmonised
    chromosome/base_pair_location fields, so rsIDs are attached only when the
    p-value/allele/chromosome key is unique in the harmonised file.
    """
    raw: dict[tuple[str, str, str, str], dict] = {}
    dup: set[tuple[str, str, str, str]] = set()
    with _open_text(path) as handle:
        header = [col.strip() for col in handle.readline().rstrip("\n").split("\t")]
        lower = {c.lower(): i for i, c in enumerate(header)}
        need = ["hm_rsid", "chromosome", "effect_allele", "other_allele", "p_value", "hm_chrom", "hm_pos", "hm_effect_allele", "hm_other_allele"]
        if any(col not in lower for col in need):
            raise ValueError(f"harmonised KD file missing mapping columns: {path}")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            rsid = parts[lower["hm_rsid"]].strip()
            if not rsid.startswith("rs"):
                continue
            chrom = _norm_chrom(parts[lower["chromosome"]])
            pval = parts[lower["p_value"]].strip()
            ea = parts[lower["effect_allele"]].strip().upper()
            oa = parts[lower["other_allele"]].strip().upper()
            if not chrom or not pval or pval in {"NA", "nan"}:
                continue
            key = (pval, ea, oa, chrom)
            rec = {
                "snp": rsid,
                "chrom": _norm_chrom(parts[lower["hm_chrom"]]),
                "pos": _to_float(parts[lower["hm_pos"]]),
                "effect_allele": parts[lower["hm_effect_allele"]].strip().upper(),
                "other_allele": parts[lower["hm_other_allele"]].strip().upper(),
                "source_effect_allele": ea,
                "source_other_allele": oa,
            }
            if key in raw:
                dup.add(key)
            else:
                raw[key] = rec
    for key in dup:
        raw.pop(key, None)
    return raw


def load_reconstructed_kd(
    original_path: Path,
    harmonised_path: Path,
    *,
    pmax: float | None = None,
    rsids: set[str] | None = None,
) -> tuple[pd.DataFrame, dict]:
    rsid_map = build_harmonised_rsid_map(harmonised_path)
    rows = []
    n_original = 0
    n_mapped = 0
    z_pairs = []
    original_keys: dict[tuple[str, str, str, str], int] = {}
    with original_path.open("rt", encoding="utf-8", errors="replace") as handle:
        header = [col.strip() for col in handle.readline().rstrip("\n").split("\t")]
        lower = {c.lower(): i for i, c in enumerate(header)}
        required = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "or.khor", "se.khor", "score.new", "info.new", "p_value", "z.meta"]
        missing = [col for col in required if col not in lower]
        if missing:
            raise ValueError(f"original KD file missing columns {missing}")
        cached_lines = []
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(header):
                continue
            key = (
                parts[lower["p_value"]].strip(),
                parts[lower["effect_allele"]].strip().upper(),
                parts[lower["other_allele"]].strip().upper(),
                _norm_chrom(parts[lower["chromosome"]]),
            )
            original_keys[key] = original_keys.get(key, 0) + 1
            cached_lines.append(parts)
    duplicate_original = {key for key, count in original_keys.items() if count > 1}
    with original_path.open("rt", encoding="utf-8", errors="replace") as handle:
        header = [col.strip() for col in handle.readline().rstrip("\n").split("\t")]
        lower = {c.lower(): i for i, c in enumerate(header)}
        for parts in cached_lines:
            n_original += 1
            chrom = _norm_chrom(parts[lower["chromosome"]])
            pos = _to_float(parts[lower["base_pair_location"]])
            ea = parts[lower["effect_allele"]].strip().upper()
            oa = parts[lower["other_allele"]].strip().upper()
            ptxt = parts[lower["p_value"]].strip()
            if not chrom or pos is None:
                continue
            key = (ptxt, ea, oa, chrom)
            if key in duplicate_original:
                continue
            mapped = rsid_map.get(key)
            if mapped is None:
                continue
            rec = reconstruct_kd_meta_effects(
                or_khor=parts[lower["or.khor"]],
                se_khor=parts[lower["se.khor"]],
                score_new=parts[lower["score.new"]],
                info_new=parts[lower["info.new"]],
            )
            if rec is None:
                continue
            beta = rec["beta"]
            pval = _to_float(parts[lower["p_value"]])
            z_meta = _to_float(parts[lower["z.meta"]])
            if z_meta is not None and rec["se"] > 0:
                z_pairs.append((beta / rec["se"], z_meta))
            # Align reconstructed effect to the source effect allele, then to harmonised alleles.
            if ea != mapped["source_effect_allele"] and ea == mapped["source_other_allele"]:
                beta = -beta
            if mapped["effect_allele"] and mapped["source_effect_allele"] and mapped["effect_allele"] != mapped["source_effect_allele"]:
                if mapped["effect_allele"] == mapped["source_other_allele"]:
                    beta = -beta
            n_mapped += 1
            if rsids is not None and mapped["snp"] not in rsids:
                continue
            if pmax is not None and (pval is None or pval > pmax):
                continue
            rows.append(
                {
                    "snp": mapped["snp"],
                    "chrom": mapped["chrom"] or chrom,
                    "pos": mapped["pos"] if mapped["pos"] is not None else pos,
                    "effect_allele": mapped["effect_allele"] or ea,
                    "other_allele": mapped["other_allele"] or oa,
                    "beta": beta,
                    "se": rec["se"],
                    "eaf": None,
                    "pval": pval,
                    "n": 8456.0,
                    "n_components": rec["n_components"],
                }
            )
    calib = {"n_original": n_original, "n_mapped": n_mapped, "n_usable": len(rows)}
    if z_pairs:
        import numpy as np

        recon = np.array([z for z, _ in z_pairs], dtype=float)
        deposited = np.array([z for _, z in z_pairs], dtype=float)
        calib["z_corr"] = float(np.corrcoef(recon, deposited)[0, 1]) if len(z_pairs) > 2 else None
        calib["median_abs_z_diff"] = float(np.median(np.abs(recon - deposited)))
        calib["sign_agreement"] = float(np.mean(np.sign(recon) == np.sign(deposited)))
    return pd.DataFrame(rows), calib


def distance_clump(df: pd.DataFrame, window_bp: int = 1_000_000) -> pd.DataFrame:
    if df.empty:
        return df
    work = df.dropna(subset=["pval"]).sort_values("pval")
    kept = []
    occupied: dict[str, list[float]] = {}
    for row in work.itertuples(index=False):
        chrom = str(row.chrom)
        pos = row.pos
        if pos is None or (isinstance(pos, float) and math.isnan(pos)):
            kept.append(row)
            continue
        prev = occupied.setdefault(chrom, [])
        if any(abs(pos - other) <= window_bp for other in prev):
            continue
        prev.append(pos)
        kept.append(row)
    return pd.DataFrame(kept)
