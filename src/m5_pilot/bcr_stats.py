from __future__ import annotations

import math
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from src.common.stats import benjamini_hochberg


def levenshtein(a: str, b: str) -> int:
    if a == b:
        return 0
    if not a:
        return len(b)
    if not b:
        return len(a)
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, start=1):
        curr = [i]
        for j, cb in enumerate(b, start=1):
            curr.append(min(curr[j - 1] + 1, prev[j] + 1, prev[j - 1] + (ca != cb)))
        prev = curr
    return prev[-1]


def load_igh_report(path) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t")
    cols = {c.lower(): c for c in frame.columns}
    def col(*names):
        for name in names:
            if name in frame.columns:
                return name
            if name.lower() in cols:
                return cols[name.lower()]
        return None
    v_col = col("V", "v_gene", "Vgene")
    j_col = col("J", "j_gene", "Jgene")
    c_col = col("C", "c_gene", "Cgene")
    cdr3aa = col("CDR3aa", "cdr3aa", "CDR3_aa")
    cdr3nt = col("CDR3nt", "cdr3nt", "CDR3_nt")
    count_col = col("count", "Count", "#count")
    if not all([v_col, j_col, cdr3aa, count_col]):
        raise RuntimeError(f"TRUST4 report missing required columns: {list(frame.columns)}")
    out = pd.DataFrame(
        {
            "V": frame[v_col].astype(str),
            "J": frame[j_col].astype(str),
            "C": frame[c_col].astype(str) if c_col else "",
            "CDR3aa": frame[cdr3aa].astype(str),
            "CDR3nt": frame[cdr3nt].astype(str) if cdr3nt else "",
            "count": pd.to_numeric(frame[count_col], errors="coerce").fillna(0),
        }
    )
    aa = out["CDR3aa"].str.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", na=False)
    out = out.loc[out["V"].str.contains("IGHV", case=False, na=False) & aa & out["count"].gt(0)].copy()
    out["IGHV"] = out["V"].str.split("*").str[0]
    out["IGHJ"] = out["J"].str.split("*").str[0]
    return out


def clone_table(report: pd.DataFrame) -> pd.DataFrame:
    grouped = (
        report.groupby(["IGHV", "IGHJ", "CDR3aa"], as_index=False)
        .agg(count=("count", "sum"), C=("C", lambda s: s.mode().iloc[0] if len(s.mode()) else ""))
    )
    return grouped


def diversity_metrics(clones: pd.DataFrame) -> dict:
    counts = clones["count"].to_numpy(dtype=float)
    total = counts.sum()
    if total <= 0 or len(counts) == 0:
        return {"shannon": math.nan, "clonality": math.nan, "top10_fraction": math.nan, "n_clones": 0}
    probs = counts / total
    shannon = float(-(probs * np.log(probs)).sum())
    richness = len(counts)
    clonality = 1.0 if richness <= 1 else float(1.0 - shannon / math.log(richness))
    top10 = float(np.sort(counts)[::-1][:10].sum() / total)
    return {"shannon": shannon, "clonality": clonality, "top10_fraction": top10, "n_clones": richness}


def isotype_fractions(report: pd.DataFrame) -> dict:
    total = float(report["count"].sum())
    def frac(token: str) -> float:
        if total <= 0:
            return math.nan
        hit = report["C"].str.upper().str.contains(token, na=False)
        return float(report.loc[hit, "count"].sum() / total)
    return {"IgA": frac("IGHA"), "IgG": frac("IGHG"), "IgM": frac("IGHM"), "IgD": frac("IGHD"), "IgE": frac("IGHE")}


def _build_mismatch1_graph(
    sample_clones: dict[str, pd.DataFrame],
    sample_to_bit: dict[str, int],
) -> list[tuple[list[int], list[tuple[int, int]]]]:
    """Precompute exact Levenshtein<=1 adjacency graph per (IGHV, IGHJ) bucket in O(M*L).

    Two strings a, b have Levenshtein distance == 1 iff:
      1) len(a) == len(b) and they share a 1-substitution wildcard mask s[:k]+'*'+s[k+1:], OR
      2) len(a) == len(b) + 1 and deleting 1 char from a equals b.
    Returns list of (node_masks, edges) for each (IGHV, IGHJ) bucket.
    """
    buckets: dict[tuple[str, str], dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for sample, clones in sample_clones.items():
        bit = sample_to_bit[sample]
        if clones.empty:
            continue
        for vgene, jgene, seq in zip(clones["IGHV"], clones["IGHJ"], clones["CDR3aa"]):
            buckets[(vgene, jgene)][seq] |= bit

    graphs: list[tuple[list[int], list[tuple[int, int]]]] = []
    for seq_masks in buckets.values():
        seqs = list(seq_masks.keys())
        n = len(seqs)
        if n == 0:
            continue
        node_masks = [seq_masks[s] for s in seqs]
        idx_map = {s: i for i, s in enumerate(seqs)}
        edges_set: set[tuple[int, int]] = set()
        # 1) Substitution distance == 1 (same length, share 1 wildcard mask)
        sub_masks: dict[str, list[int]] = defaultdict(list)
        for i, s in enumerate(seqs):
            L = len(s)
            for k in range(L):
                sub_masks[f"{s[:k]}*{s[k + 1 :]}"].append(i)
            # 2) Indel distance == 1 (delete 1 char -> exact match in idx_map)
            if L > 1:
                seen_del: set[str] = set()
                for k in range(L):
                    d = s[:k] + s[k + 1 :]
                    if d in seen_del:
                        continue
                    seen_del.add(d)
                    j = idx_map.get(d)
                    if j is not None and j != i:
                        a, b = (i, j) if i < j else (j, i)
                        edges_set.add((a, b))
        for group in sub_masks.values():
            if len(group) > 1:
                anchor = group[0]
                # All nodes sharing the exact same wildcard mask form a clique;
                # connecting all of them to anchor preserves exact connectivity
                # in any subset where anchor is present — to preserve exact connectivity
                # in ANY arbitrary subset, store all pairs when group is small (<=20),
                # which is guaranteed since alphabet size is 20 amino acids!
                for idx_a in range(len(group)):
                    u = group[idx_a]
                    for idx_b in range(idx_a + 1, len(group)):
                        v = group[idx_b]
                        a, b = (u, v) if u < v else (v, u)
                        edges_set.add((a, b))
        graphs.append((node_masks, list(edges_set)))
    return graphs


def _count_public_mismatch1(
    graphs: list[tuple[list[int], list[tuple[int, int]]]],
    chosen_mask: int,
    min_individuals: int,
) -> int:
    total = 0
    for node_masks, edges in graphs:
        active = [i for i, m in enumerate(node_masks) if m & chosen_mask]
        if not active:
            continue
        if not edges:
            for i in active:
                if (node_masks[i] & chosen_mask).bit_count() >= min_individuals:
                    total += 1
            continue
        active_set = set(active)
        parent = {i: i for i in active}
        comp_mask = {i: (node_masks[i] & chosen_mask) for i in active}

        def find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for u, v in edges:
            if u in active_set and v in active_set:
                ru, rv = find(u), find(v)
                if ru != rv:
                    parent[rv] = ru
                    comp_mask[ru] |= comp_mask[rv]
        for i in active:
            if parent[i] == i and comp_mask[i].bit_count() >= min_individuals:
                total += 1
    return total


def public_keys(sample_clones: dict[str, pd.DataFrame], min_individuals: int, mismatch: bool) -> set[tuple]:
    owners: dict[tuple, set[str]] = defaultdict(set)
    if not mismatch:
        for sample, clones in sample_clones.items():
            if clones.empty:
                continue
            for vgene, jgene, seq in zip(clones["IGHV"], clones["IGHJ"], clones["CDR3aa"]):
                owners[(vgene, jgene, seq)].add(sample)
        return {key for key, samples in owners.items() if len(samples) >= min_individuals}

    # Exact O(M*L) clustering within IGHV/IGHJ by CDR3aa Levenshtein distance <= 1.
    buckets: dict[tuple[str, str], dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for sample, clones in sample_clones.items():
        if clones.empty:
            continue
        for vgene, jgene, seq in zip(clones["IGHV"], clones["IGHJ"], clones["CDR3aa"]):
            buckets[(vgene, jgene)][seq].add(sample)
    public = set()
    for (vgene, jgene), seq_owners in buckets.items():
        seqs = sorted(seq_owners.keys())
        idx_map = {s: i for i, s in enumerate(seqs)}
        parent = list(range(len(seqs)))

        def find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a: int, b: int) -> None:
            ra, rb = find(a), find(b)
            if ra != rb:
                if ra < rb:
                    parent[rb] = ra
                else:
                    parent[ra] = rb

        sub_masks: dict[str, list[int]] = defaultdict(list)
        for i, s in enumerate(seqs):
            L = len(s)
            for k in range(L):
                sub_masks[f"{s[:k]}*{s[k + 1 :]}"].append(i)
            if L > 1:
                for k in range(L):
                    j = idx_map.get(s[:k] + s[k + 1 :])
                    if j is not None:
                        union(i, j)
        for group in sub_masks.values():
            if len(group) > 1:
                anchor = group[0]
                for other in group[1:]:
                    union(anchor, other)

        clusters: dict[int, set[str]] = defaultdict(set)
        for i, s in enumerate(seqs):
            clusters[find(i)].update(seq_owners[s])
        for root, samples in clusters.items():
            if len(samples) >= min_individuals:
                public.add((vgene, jgene, seqs[root], "mismatch1"))
    return public


def permutation_public_count(
    sample_clones: dict[str, pd.DataFrame],
    groups: dict[str, str],
    case_labels: set[str],
    control_labels: set[str],
    min_individuals: int,
    mismatch: bool,
    n_perm: int = 1000,
    seed: int = 42,
) -> dict:
    samples = [s for s, g in groups.items() if g in case_labels or g in control_labels]
    case_n = sum(groups[s] in case_labels for s in samples)
    sub_clones = {s: sample_clones[s] for s in samples}
    sample_to_bit = {s: (1 << i) for i, s in enumerate(samples)}
    case_mask = sum(sample_to_bit[s] for s in samples if groups[s] in case_labels)
    ctrl_mask = sum(sample_to_bit[s] for s in samples if groups[s] in control_labels)

    if not mismatch:
        clone_masks_map: dict[tuple[str, str, str], int] = defaultdict(int)
        for s, clones in sub_clones.items():
            bit = sample_to_bit[s]
            if clones.empty:
                continue
            for vgene, jgene, seq in zip(clones["IGHV"], clones["IGHJ"], clones["CDR3aa"]):
                clone_masks_map[(vgene, jgene, seq)] |= bit
        # Only clones appearing in >= min_individuals overall can ever be public in any subset!
        cand_masks = [m for m in clone_masks_map.values() if m.bit_count() >= min_individuals]

        def count_for_mask(mask: int) -> int:
            return sum(1 for m in cand_masks if (m & mask).bit_count() >= min_individuals)

        observed = count_for_mask(case_mask)
        control_obs = count_for_mask(ctrl_mask)
    else:
        graphs = _build_mismatch1_graph(sub_clones, sample_to_bit)
        # Filter out isolated singletons that can never reach min_individuals
        filtered_graphs = []
        for node_masks, edges in graphs:
            if not edges:
                keep = [m for m in node_masks if m.bit_count() >= min_individuals]
                if keep:
                    filtered_graphs.append((keep, []))
            else:
                filtered_graphs.append((node_masks, edges))

        def count_for_mask(mask: int) -> int:
            return _count_public_mismatch1(filtered_graphs, mask, min_individuals)

        observed = count_for_mask(case_mask)
        control_obs = count_for_mask(ctrl_mask)

    rng = np.random.default_rng(seed)
    ge = 0
    perm_counts = []
    bits = np.array([1 << i for i in range(len(samples))], dtype=object)
    labels = np.array([1] * case_n + [0] * (len(samples) - case_n))
    for _ in range(n_perm):
        rng.shuffle(labels)
        perm_mask = 0
        for b, flag in zip(bits, labels):
            if flag == 1:
                perm_mask |= int(b)
        count = count_for_mask(perm_mask)
        perm_counts.append(count)
        ge += int(count >= observed)
    p = (1 + ge) / (n_perm + 1)
    return {
        "observed_case_public": observed,
        "observed_control_public": control_obs,
        "perm_mean": float(np.mean(perm_counts)) if perm_counts else math.nan,
        "perm_p": p,
        "n_perm": n_perm,
        "case_n": case_n,
        "control_n": len(samples) - case_n,
    }


def group_compare(values: pd.DataFrame, feature: str, left: str, right: str) -> dict:
    a = values.loc[values["group"].eq(left), feature].dropna().tolist()
    b = values.loc[values["group"].eq(right), feature].dropna().tolist()
    if len(a) < 2 or len(b) < 2:
        return {"feature": feature, "contrast": f"{left}_vs_{right}", "n_left": len(a), "n_right": len(b), "median_diff": math.nan, "pval": math.nan, "status": "unidentifiable"}
    p = 1.0 if len(set(a + b)) == 1 else float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
    return {
        "feature": feature,
        "contrast": f"{left}_vs_{right}",
        "n_left": len(a),
        "n_right": len(b),
        "median_left": float(np.median(a)),
        "median_right": float(np.median(b)),
        "median_diff": float(np.median(a) - np.median(b)),
        "pval": p,
        "status": "estimated",
    }
