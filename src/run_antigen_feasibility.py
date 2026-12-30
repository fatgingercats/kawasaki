from __future__ import annotations

import gzip
import json
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

import pandas as pd

from src.common.http_client import AuditClient
from src.common.paths import DATA_RAW, TABLES, ensure_directories
from src.m0_discovery.ncbi import collect_ids, esearch, esummary_batches, flatten_geo
from src.m3_omics_forensics.antigen_feasibility import (
    control_token,
    library_class,
    pathogen_boundary,
    study_mentions_kawasaki,
)

RAW = DATA_RAW / "m3_omics" / "antigen_search"
GEO = DATA_RAW / "m3_omics" / "geo"
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_FIELDS = (
    "run_accession,experiment_accession,sample_accession,sample_alias,sample_title,"
    "library_strategy,library_selection,library_source,fastq_ftp,fastq_bytes,"
    "study_accession,scientific_name,instrument_platform"
)


def _client() -> AuditClient:
    return AuditClient(RAW, min_interval=0.4, timeout=120)


def parse_soft_samples(path: Path) -> list[dict]:
    text = gzip.open(path, "rt", errors="replace").read()
    rows = []
    for block in text.split("^SAMPLE")[1:]:
        def field(pattern: str):
            match = re.search(pattern, block)
            return None if match is None else match.group(1).strip()

        characteristics = re.findall(r"!Sample_characteristics_ch1 = ([^\n]+)", block)
        protocols = re.findall(r"!Sample_extract_protocol_ch1 = ([^\n]+)", block)
        prep = None
        for item in characteristics:
            if item.lower().startswith("cdna prep:"):
                prep = item.split(":", 1)[1].strip()
        rows.append(
            {
                "gsm": field(r"!Sample_geo_accession = ([^\n]+)"),
                "title": field(r"!Sample_title = ([^\n]+)"),
                "source": field(r"!Sample_source_name_ch1 = ([^\n]+)"),
                "strategy": field(r"!Sample_library_strategy = ([^\n]+)"),
                "selection": field(r"!Sample_library_selection = ([^\n]+)"),
                "characteristics": " | ".join(characteristics),
                "protocols": " | ".join(protocols),
                "prep": prep,
                "srx": field(r"SRA: https://www.ncbi.nlm.nih.gov/sra\?term=(SRX\d+)"),
            }
        )
    return rows


def series_bioproject(path: Path) -> str | None:
    text = gzip.open(path, "rt", errors="replace").read()
    match = re.search(r"BioProject: https://www.ncbi.nlm.nih.gov/bioproject/(PRJ[A-Z]+\d+)", text)
    return None if match is None else match.group(1)


def parse_sra_summary(item: dict) -> dict:
    exp = item.get("expxml") or ""
    runs = item.get("runs") or ""
    parsed = {
        "uid": item.get("_uid"),
        "title": None,
        "organism": None,
        "library_strategy": None,
        "library_source": None,
        "library_selection": None,
        "study_acc": None,
        "study_name": None,
        "experiment": None,
        "runs": ";".join(re.findall(r'acc="((?:SRR|ERR|DRR)\d+)"', runs)),
    }
    try:
        root = ET.fromstring(f"<root>{exp}</root>")
    except ET.ParseError:
        return parsed
    title = root.find(".//Title")
    organism = root.find(".//Organism")
    study = root.find(".//Study")
    experiment = root.find(".//Experiment")
    library = root.find(".//Library_descriptor")
    if library is None:
        library = root.find(".//LIBRARY_DESCRIPTOR")
    parsed["title"] = None if title is None else title.text
    parsed["organism"] = None if organism is None else (organism.get("ScientificName") or organism.text)
    parsed["study_acc"] = None if study is None else study.get("acc")
    parsed["study_name"] = None if study is None else study.get("name")
    parsed["experiment"] = None if experiment is None else experiment.get("acc")
    if library is not None:
        def child(tag: str):
            node = library.find(tag)
            if node is None:
                node = library.find(tag.upper())
            return None if node is None else node.text

        parsed["library_strategy"] = child("LIBRARY_STRATEGY")
        parsed["library_source"] = child("LIBRARY_SOURCE")
        parsed["library_selection"] = child("LIBRARY_SELECTION")
    return parsed


def ena_report(client: AuditClient, accession: str, prefix: str) -> pd.DataFrame:
    rec = client.fetch(
        ENA,
        dest_name=f"{prefix}.tsv",
        params={
            "accession": accession,
            "result": "read_run",
            "fields": ENA_FIELDS,
            "format": "tsv",
            "limit": 0,
        },
    )
    path = rec.get("raw_path")
    if not path or not Path(path).exists() or Path(path).stat().st_size == 0:
        return pd.DataFrame()
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if not text.startswith("run_accession"):
        return pd.DataFrame()
    try:
        frame = pd.read_csv(path, sep="\t")
    except Exception:
        return pd.DataFrame()
    if frame.empty or "run_accession" not in frame.columns:
        return pd.DataFrame()
    return frame


def _bytes_sum(series: pd.Series) -> int | None:
    total = 0
    seen = False
    for value in series.astype(str).replace({"nan": ""}):
        for part in str(value).split(";"):
            part = part.strip()
            if part.isdigit():
                total += int(part)
                seen = True
    return total if seen else None


def ena_openness(frame: pd.DataFrame) -> dict:
    if frame.empty:
        return {"n_runs": 0, "raw_fastq_open": False, "fastq_bytes": None, "library": None}
    ftp = frame["fastq_ftp"].astype(str).replace({"nan": ""}) if "fastq_ftp" in frame.columns else pd.Series(dtype=str)
    library_bits = []
    for column in ("library_strategy", "library_selection", "library_source"):
        if column in frame.columns:
            library_bits.extend(sorted(set(frame[column].dropna().astype(str))))
    return {
        "n_runs": int(len(frame)),
        "raw_fastq_open": bool(len(ftp) and ftp.str.len().gt(0).any()),
        "fastq_bytes": _bytes_sum(frame["fastq_bytes"]) if "fastq_bytes" in frame.columns else None,
        "library": ";".join(library_bits) if library_bits else None,
    }


def _read_json(path: str | None) -> dict:
    if not path:
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def elink_sra(client: AuditClient, gds_uid: str, prefix: str) -> list[str]:
    rec = client.fetch(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi",
        dest_name=f"{prefix}.json",
        params={
            "dbfrom": "gds",
            "db": "sra",
            "id": gds_uid,
            "retmode": "json",
            "tool": "kawasaki_causal_discovery",
            "email": "audit@localhost",
        },
    )
    payload = _read_json(rec.get("raw_path"))
    links = []
    for linkset in payload.get("linksets") or []:
        for db in linkset.get("linksetdbs") or []:
            if db.get("dbto") == "sra":
                links.extend(str(item) for item in db.get("links") or [])
    return links


def live_geo_uid(client: AuditClient, accession: str) -> str | None:
    found = esearch(client, "gds", f"{accession}[ACCN] AND GSE[ETYP]", f"gds_{accession}", retmax=5)
    ids = found.get("idlist") or []
    return ids[0] if ids else None


def summarize_sra_ids(client: AuditClient, ids: list[str], prefix: str) -> list[dict]:
    if not ids:
        return []
    return [parse_sra_summary(item) for item in esummary_batches(client, "sra", ids, prefix)]


def local_library_row(accession: str, samples: list[dict]) -> dict:
    classes = []
    for sample in samples:
        library = library_class(sample.get("prep") or "", sample.get("characteristics"), sample.get("protocols"), sample.get("selection"), sample.get("strategy"))
        disease = None
        match = re.search(r"disease: ([^|]+)", sample.get("characteristics") or "")
        if match:
            disease = match.group(1).strip()
        classes.append((disease or control_token(sample.get("title")), library, sample.get("srx") is not None, sample.get("source")))
    counts = Counter((disease, library, has_sra) for disease, library, has_sra, _source in classes)
    tissues = sorted({str(source) for _d, _l, _s, source in classes if source})
    depletion = [item for item in classes if item[1] == "ribosomal_or_globin_depletion"]
    same_prep = any(item[0] in {"Febrile control", "febrile_control", "healthy", "healthy_control"} for item in depletion) and any(
        item[0] in {"Kawasaki Disease", "kd"} for item in depletion
    )
    return {
        "record_type": "local_library_audit",
        "accession": accession,
        "query": "local family SOFT",
        "n_records": len(samples),
        "tissue": ";".join(tissues) if tissues else None,
        "library": "; ".join(f"{disease}|{library}|sra={has_sra}:{count}" for (disease, library, has_sra), count in sorted(counts.items())),
        "febrile_or_healthy_control": "; ".join(
            f"{token}={count}" for token, count in sorted(Counter(disease for disease, _l, _s, _src in classes).items())
        ),
        "raw_fastq_open": None,
        "fastq_bytes": None,
        "same_prep_non_kd_control": bool(same_prep),
        "status": "estimated",
        "evidence_label": "[O]",
        "notes": pathogen_boundary("ribosomal_or_globin_depletion" if depletion else library_class(*(sample.get("characteristics") for sample in samples[:1]))),
    }


def screen_rnaseq(audit: pd.DataFrame) -> pd.DataFrame:
    included = audit.loc[(audit["include_for_expression"] == True) & (audit["human"] == True)].drop_duplicates("accession")
    sequencing = included["gdstype"].fillna("").str.contains("sequencing|Other", case=False)
    array = included["gdstype"].fillna("").str.contains("array", case=False) & ~sequencing
    return included.loc[sequencing & ~array].copy()


def build() -> pd.DataFrame:
    client = _client()
    rows = []
    audit = pd.read_csv(TABLES / "m3_omics_metadata_audit.csv")
    rna = screen_rnaseq(audit)

    soft_178 = GEO / "GSE178491_family.soft.gz"
    samples_178 = parse_soft_samples(soft_178)
    rows.append(local_library_row("GSE178491", samples_178))

    for accession in ["GSE178491", *sorted(set(rna["accession"]) - {"GSE178491"})]:
        soft = GEO / f"{accession}_family.soft.gz"
        samples = parse_soft_samples(soft) if soft.exists() else []
        library_counts = Counter()
        control_counts = Counter()
        tissues = set()
        srx = []
        bioproject = series_bioproject(soft) if soft.exists() else None
        for sample in samples:
            library = library_class(sample.get("prep") or "", sample.get("characteristics"), sample.get("protocols"), sample.get("selection"), sample.get("strategy"))
            library_counts[library] += 1
            disease_match = re.search(r"disease: ([^|]+)", sample.get("characteristics") or "")
            token = control_token(disease_match.group(1) if disease_match else sample.get("title"))
            control_counts[token] += 1
            if sample.get("source"):
                tissues.add(sample["source"])
            if sample.get("srx"):
                srx.append(sample["srx"])
        kinds = set(library_counts)
        if kinds == {"ribosomal_or_globin_depletion"}:
            screen_library = "ribosomal_or_globin_depletion"
        elif kinds == {"single_cell"}:
            screen_library = "single_cell"
        elif kinds == {"polya"}:
            screen_library = "polya"
        elif kinds <= {"unreported"}:
            screen_library = "unreported"
        elif kinds:
            screen_library = "mixed_or_partial"
        else:
            screen_library = "unreported"
        nonpoly = screen_library in {"ribosomal_or_globin_depletion", "unreported", "mixed_or_partial"}
        same_prep = False
        if samples:
            depletion_tokens = []
            for sample in samples:
                library = library_class(sample.get("prep") or "", sample.get("characteristics"), sample.get("protocols"), sample.get("selection"))
                if library != "ribosomal_or_globin_depletion":
                    continue
                disease_match = re.search(r"disease: ([^|]+)", sample.get("characteristics") or "")
                depletion_tokens.append(control_token(disease_match.group(1) if disease_match else sample.get("title")))
            cell_line = any("huvec" in str(sample.get("source") or "").lower() or "cell line" in str(sample.get("characteristics") or "").lower() for sample in samples)
            same_prep = (not cell_line) and ("kd" in depletion_tokens) and any(token in {"febrile_control", "healthy_control"} for token in depletion_tokens)

        ena = pd.DataFrame()
        query = None
        if bioproject:
            query = bioproject
            ena = ena_report(client, bioproject, f"ena_{accession}_{bioproject}")
        if ena.empty and bioproject:
            sra_count, sra_ids = collect_ids(client, "sra", f"{bioproject}[BioProject]", f"sra_bioproject_{accession}", page=200)
            summaries = summarize_sra_ids(client, sra_ids, f"sra_bioproject_{accession}")
            runs = [run for item in summaries for run in str(item.get("runs") or "").split(";") if run]
            frames = [ena_report(client, ",".join(runs[start : start + 40]), f"ena_{accession}_biop_{start}") for start in range(0, len(runs), 40)]
            frames = [frame for frame in frames if not frame.empty]
            if frames:
                ena = pd.concat(frames, ignore_index=True)
            query = f"{bioproject};sra_bioproject_count={sra_count}"
        if ena.empty:
            uid = live_geo_uid(client, accession)
            sra_ids = elink_sra(client, uid, f"elink_{accession}") if uid else []
            summaries = summarize_sra_ids(client, sra_ids, f"sra_{accession}")
            runs = [run for item in summaries for run in str(item.get("runs") or "").split(";") if run]
            query = f"gds_elink:{accession}"
            if runs:
                ena = ena_report(client, ",".join(runs[:40]), f"ena_{accession}_runs")
                # Remaining run batches are metadata only.
                extra = []
                for start in range(40, len(runs), 40):
                    extra.append(ena_report(client, ",".join(runs[start : start + 40]), f"ena_{accession}_runs_{start}"))
                if extra:
                    ena = pd.concat([ena, *extra], ignore_index=True) if not ena.empty else pd.concat(extra, ignore_index=True)
        open_info = ena_openness(ena)
        rows.append(
            {
                "record_type": "rnaseq_fastq_feasibility",
                "accession": accession,
                "query": query,
                "n_records": open_info["n_runs"] or len(srx) or len(samples),
                "tissue": ";".join(sorted(tissues)) if tissues else None,
                "library": open_info["library"] or ";".join(f"{key}={value}" for key, value in sorted(library_counts.items())) or "unreported",
                "febrile_or_healthy_control": ";".join(f"{key}={value}" for key, value in sorted(control_counts.items())) if control_counts else "sample_labels_unparsed",
                "raw_fastq_open": open_info["raw_fastq_open"],
                "fastq_bytes": open_info["fastq_bytes"],
                "same_prep_non_kd_control": same_prep if samples else None,
                "status": "estimated" if open_info["n_runs"] or samples else "unidentifiable",
                "evidence_label": "[O]" if open_info["n_runs"] or samples else "[U]",
                "notes": (
                    f"screen_library={screen_library}; nonpolyA_screen={'yes' if nonpoly else 'no'}; "
                    f"local_soft={'yes' if samples else 'no'}; local_srx={len(srx)}; "
                    f"ena_runs={open_info['n_runs']}; fastq_ftp_present={open_info['raw_fastq_open']}; "
                    f"{pathogen_boundary(screen_library if screen_library != 'mixed_or_partial' else 'unreported')}. "
                    "No FASTQ files were downloaded."
                    + ("" if open_info["n_runs"] else " Live ENA project report and SRA BioProject search returned no run records.")
                    + ("" if same_prep or not nonpoly else " Same-prep non-KD control was not identified from local sample tokens.")
                ),
            }
        )

    searches = [
        ("bcr_repertoire", "sra", '"Kawasaki disease"[All Fields] AND "Homo sapiens"[Organism] AND (CDR3[All Fields] OR "B cell receptor"[All Fields] OR "BCR repertoire"[All Fields] OR VDJ[All Fields])'),
        ("bcr_repertoire", "gds", '"Kawasaki disease"[All Fields] AND (CDR3[All Fields] OR "B cell receptor"[All Fields] OR "BCR repertoire"[All Fields] OR VDJ[All Fields] OR BCR[All Fields])'),
        ("iga", "sra", '"Kawasaki disease"[All Fields] AND "Homo sapiens"[Organism] AND IgA[All Fields]'),
        ("iga", "gds", '"Kawasaki disease"[All Fields] AND IgA[All Fields]'),
        ("metagenome", "sra", '"Kawasaki disease"[All Fields] AND (metagenome[All Fields] OR metagenomic[All Fields] OR virome[All Fields])'),
        ("metagenome", "gds", '"Kawasaki disease"[All Fields] AND (metagenome[All Fields] OR metagenomic[All Fields] OR virome[All Fields])'),
        ("16s", "sra", '"Kawasaki disease"[All Fields] AND (16S[All Fields] OR "16S rRNA"[All Fields])'),
        ("16s", "gds", '"Kawasaki disease"[All Fields] AND (16S[All Fields] OR "16S rRNA"[All Fields])'),
        ("tissue_sites", "gds", '"Kawasaki disease"[All Fields] AND (nasopharynx[All Fields] OR nasopharyngeal[All Fields] OR stool[All Fields] OR feces[All Fields] OR pharyn*[All Fields])'),
        ("tissue_sites", "sra", '"Kawasaki disease"[All Fields] AND (nasopharynx[All Fields] OR nasopharyngeal[All Fields] OR stool[All Fields] OR feces[All Fields] OR pharyngeal[All Fields])'),
    ]
    retained_studies = {}
    for name, db, term in searches:
        count, ids = collect_ids(client, db, term, f"{db}_{name}", page=200)
        rows.append(
            {
                "record_type": "search_count",
                "accession": f"{db}:{name}",
                "query": term,
                "n_records": count,
                "tissue": None,
                "library": None,
                "febrile_or_healthy_control": None,
                "raw_fastq_open": None,
                "fastq_bytes": None,
                "same_prep_non_kd_control": None,
                "status": "estimated",
                "evidence_label": "[O]",
                "notes": f"live {db} count={count}; returned ids={len(ids)}. Broad All Fields queries can include non-Kawasaki records; retained studies are classified below.",
            }
        )
        if db == "sra" and ids:
            summaries = summarize_sra_ids(client, ids, f"{db}_{name}_summary")
            studies: dict[str, list[dict]] = {}
            for item in summaries:
                key = item.get("study_acc") or item.get("uid")
                studies.setdefault(str(key), []).append(item)
            for study, items in studies.items():
                study_name = items[0].get("study_name")
                titles = " ".join(str(item.get("title") or "") for item in items)
                organism_hint = " ".join(str(item.get("organism") or "") for item in items)
                if (not study_mentions_kawasaki(study_name)) or ("mus musculus" in organism_hint.lower()) or ("mouse" in str(study_name or "").lower()):
                    rows.append(
                        {
                            "record_type": "search_hit_excluded",
                            "accession": study,
                            "query": name,
                            "n_records": len(items),
                            "tissue": None,
                            "library": items[0].get("library_strategy"),
                            "febrile_or_healthy_control": None,
                            "raw_fastq_open": None,
                            "fastq_bytes": None,
                            "same_prep_non_kd_control": None,
                            "status": "estimated",
                            "evidence_label": "[O]",
                            "notes": f"returned by the live query but not retained as a human Kawasaki study: study={study_name}; organism={organism_hint[:180]}",
                        }
                    )
                    continue
                retained_studies[study] = {"query": name, "items": items, "study_name": study_name}
        if db == "gds" and ids:
            summaries = [flatten_geo(item) for item in esummary_batches(client, "gds", ids, f"{db}_{name}_summary")]
            for item in summaries:
                accession = item.get("accession")
                if item.get("entrytype") not in {None, "GSE"} and not str(accession or "").startswith("GSE"):
                    continue
                if not study_mentions_kawasaki(item.get("title"), item.get("summary")):
                    rows.append(
                        {
                            "record_type": "search_hit_excluded",
                            "accession": accession,
                            "query": name,
                            "n_records": item.get("n_samples"),
                            "tissue": None,
                            "library": item.get("gdstype"),
                            "febrile_or_healthy_control": None,
                            "raw_fastq_open": None,
                            "fastq_bytes": None,
                            "same_prep_non_kd_control": None,
                            "status": "estimated",
                            "evidence_label": "[O]",
                            "notes": f"GEO record returned by the live query but title/summary do not contain Kawasaki: {item.get('title')}",
                        }
                    )
                    continue
                rows.append(
                    {
                        "record_type": "geo_candidate",
                        "accession": accession,
                        "query": name,
                        "n_records": item.get("n_samples"),
                        "tissue": None,
                        "library": item.get("gdstype"),
                        "febrile_or_healthy_control": "unverified_until_sample_metadata",
                        "raw_fastq_open": None,
                        "fastq_bytes": None,
                        "same_prep_non_kd_control": None,
                        "status": "estimated",
                        "evidence_label": "[O]",
                        "notes": item.get("title"),
                    }
                )
                if str(accession or "").startswith("GSE") and str(accession) not in retained_studies:
                    retained_studies[str(accession)] = {"query": name, "geo": item}

    # Study-level openness and undecoded control tokens.
    for study, payload in retained_studies.items():
        ena = ena_report(client, study, f"ena_candidate_{study}")
        if ena.empty and str(study).startswith("GSE"):
            uid = live_geo_uid(client, study)
            sra_ids = elink_sra(client, uid, f"elink_candidate_{study}") if uid else []
            summaries = summarize_sra_ids(client, sra_ids, f"sra_candidate_{study}")
            payload["items"] = summaries
            runs = [run for item in summaries for run in str(item.get("runs") or "").split(";") if run]
            frames = []
            for start in range(0, len(runs), 40):
                frames.append(ena_report(client, ",".join(runs[start : start + 40]), f"ena_candidate_{study}_{start}"))
            frames = [frame for frame in frames if not frame.empty]
            if frames:
                ena = pd.concat(frames, ignore_index=True)
        open_info = ena_openness(ena)
        tokens = Counter()
        organisms = set()
        if not ena.empty:
            if "scientific_name" in ena.columns:
                organisms = set(ena["scientific_name"].dropna().astype(str))
            if organisms and all(("mouse" in item.lower()) or ("mus musculus" in item.lower()) for item in organisms):
                rows.append(
                    {
                        "record_type": "search_hit_excluded",
                        "accession": study,
                        "query": payload.get("query"),
                        "n_records": open_info["n_runs"],
                        "tissue": None,
                        "library": open_info["library"],
                        "febrile_or_healthy_control": None,
                        "raw_fastq_open": open_info["raw_fastq_open"],
                        "fastq_bytes": open_info["fastq_bytes"],
                        "same_prep_non_kd_control": None,
                        "status": "estimated",
                        "evidence_label": "[O]",
                        "notes": f"ENA scientific_name is non-human: {';'.join(sorted(organisms))}",
                    }
                )
                continue
            for _, run in ena.iterrows():
                text = " ".join(str(run.get(column) or "") for column in ("sample_alias", "sample_title"))
                tokens[control_token(text)] += 1
        items = payload.get("items") or []
        if ena.empty:
            for item in items:
                tokens[control_token(item.get("title"))] += 1
        geo = payload.get("geo") or {}
        rows.append(
            {
                "record_type": "candidate_study",
                "accession": study,
                "query": payload.get("query"),
                "n_records": open_info["n_runs"] or geo.get("n_samples") or len(items),
                "tissue": geo.get("title") if geo else None,
                "library": open_info["library"] or geo.get("gdstype"),
                "febrile_or_healthy_control": ";".join(f"{key}={value}" for key, value in sorted(tokens.items())) if tokens else "control_identity_undecoded",
                "raw_fastq_open": open_info["raw_fastq_open"],
                "fastq_bytes": open_info["fastq_bytes"],
                "same_prep_non_kd_control": None,
                "status": "estimated" if open_info["n_runs"] or geo else "unidentifiable",
                "evidence_label": "[O]" if open_info["n_runs"] or geo else "[U]",
                "notes": (
                    f"study_name={payload.get('study_name') or geo.get('title')}; organism={';'.join(sorted(organisms)) or 'unreported'}. "
                    "NC, CONTROL, and afebrile tokens are not decoded as febrile controls unless the public sample text says febrile. "
                    "No FASTQ files were downloaded."
                    + (" GEO sample aliases match SRP555507." if study == "GSE285935" else "")
                ),
            }
        )
        pathogen_query = payload.get("query") in {"metagenome", "16s", "tissue_sites"}
        if pathogen_query and open_info["n_runs"] and not any(token in tokens for token in ("febrile_control", "healthy_control")):
            rows.append(
                {
                    "record_type": "contamination_boundary",
                    "accession": study,
                    "query": payload.get("query"),
                    "n_records": open_info["n_runs"],
                    "tissue": None,
                    "library": open_info["library"],
                    "febrile_or_healthy_control": "no_explicit_febrile_or_healthy_token",
                    "raw_fastq_open": open_info["raw_fastq_open"],
                    "fastq_bytes": open_info["fastq_bytes"],
                    "same_prep_non_kd_control": False,
                    "status": "unidentifiable",
                    "evidence_label": "[U]",
                    "notes": "No same-batch febrile or healthy control was identified from public sample titles or aliases. Pathogen calls cannot be separated from reagent contamination on metadata alone.",
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    ensure_directories()
    RAW.mkdir(parents=True, exist_ok=True)
    table = build()
    table.to_csv(TABLES / "m3_antigen_pathogen_feasibility.csv", index=False)


if __name__ == "__main__":
    main()
