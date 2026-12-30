from __future__ import annotations

import gzip
from pathlib import Path


def load_ensembl_to_symbol(gene2ensembl: Path, gene_info: Path) -> dict[str, str]:
    gene_to_symbol = {}
    with gzip.open(gene_info, "rt", errors="replace") as handle:
        header = handle.readline().lstrip("#").strip().split("\t")
        idx_id = header.index("GeneID")
        idx_symbol = header.index("Symbol")
        idx_tax = header.index("tax_id")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts[idx_tax] != "9606":
                continue
            gene_to_symbol[parts[idx_id]] = parts[idx_symbol]
    mapping = {}
    with gzip.open(gene2ensembl, "rt", errors="replace") as handle:
        header = handle.readline().lstrip("#").strip().split("\t")
        idx_tax = header.index("tax_id")
        idx_gene = header.index("GeneID")
        idx_ens = header.index("Ensembl_gene_identifier")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts[idx_tax] != "9606":
                continue
            ens = parts[idx_ens]
            symbol = gene_to_symbol.get(parts[idx_gene])
            if ens and ens != "-" and symbol:
                mapping[ens] = symbol
                mapping[ens.split(".")[0]] = symbol
    return mapping
