from __future__ import annotations

from pathlib import Path

LOCKED_QUERIES = {
    "ifn_type_i": "Interferon alpha/beta signaling",
    "ifn_type_ii": "Interferon gamma signaling",
    "ifn_type_iii": "Interferon lambda signaling",
    "rig_mda5": "DDX58/IFIH1-mediated induction of interferon-alpha/beta",
    "cgas_sting": "STING mediated induction of host immune responses",
    "fcg_receptor": "FCGR activation",
    "complement": "Complement cascade",
    "il1": "Interleukin-1 signaling",
    "neutrophil": "Neutrophil degranulation",
    "endothelial_calcium": "VEGFR2 mediated vascular permeability",
}


def load_reactome_gmt(path: Path) -> list[tuple[str, str, list[str]]]:
    rows = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split("\t")
        if len(parts) >= 3 and parts[1].startswith("R-HSA-"):
            genes = [gene.strip() for gene in parts[2:] if gene.strip()]
            rows.append((parts[0], parts[1], genes))
    return rows


def resolve_gene_sets(gmt_rows: list[tuple[str, str, list[str]]]) -> dict[str, dict]:
    resolved = {}
    for axis, query in LOCKED_QUERIES.items():
        exact = [row for row in gmt_rows if row[0].lower() == query.lower()]
        chosen = None
        rule = None
        if exact:
            chosen = exact[0]
            rule = "exact_name"
        else:
            containing = [row for row in gmt_rows if query.lower() in row[0].lower()]
            if containing:
                chosen = sorted(containing, key=lambda row: (len(row[0]), row[0]))[0]
                rule = "shortest_containing_name"
        if chosen is None:
            resolved[axis] = {
                "axis": axis,
                "query": query,
                "status": "unidentifiable",
                "pathway_name": None,
                "pathway_id": None,
                "genes": [],
                "match_rule": "no_reactome_name_match",
            }
        else:
            resolved[axis] = {
                "axis": axis,
                "query": query,
                "status": "locked",
                "pathway_name": chosen[0],
                "pathway_id": chosen[1],
                "genes": chosen[2],
                "match_rule": rule,
            }
    return resolved
