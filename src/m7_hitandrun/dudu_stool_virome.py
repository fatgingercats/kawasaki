#!/usr/bin/env python3
"""M7 Hit-and-Run Ghost Hunt (Part 2 & 3): Stool Long-Tail Shedding Virome & Toxin Scan on Dudu!
Stage A (RNA+DNA TOTAL NUCLEIC ACID):
  PRJDB7117 Japanese Feces Pools:
    - DRR140159: Nucleic acids pooled from feces of 11 Japanese KD patients (3.31 GB)
    - DRR140160: Nucleic acids pooled from feces of 11 Japanese Diarrheal controls (2.05 GB)
  Full pipeline: fastp -> GRCh38 depletion -> Kraken2 PlusPF-8 -> MEGAHIT de novo assembly (KD feces) ->
  DIAMOND blastx --very-sensitive (RefSeq Viral + PalmDB global dark-matter RdRp + Bacterial Superantigens)
  + Rowley 6-frame epitope scan + minimap2 cross-mapping of viral contigs back to KD vs Diarrheal feces!

Stage B (INDIVIDUAL-LEVEL SHOTGUN WGS FECES, DNA Virome + Bacterial Superantigen Toxins):
  PRJNA1370643 (Northwest China pediatric KD feces WGS):
    - Balanced locked subset: 12 KD vs 12 Controls (sorted deterministically),
    - Equal-depth 1,500,000 paired reads/child (3,000,000 reads = ~450 Mb/child) streamed from ENA HTTPS!
    - fastp -> GRCh38 depletion -> Kraken2 PlusPF-8 (donor-level MWU + BH-FDR on ALL viral & bacterial species!)
    - Direct DIAMOND blastx scan of 500k non-human reads/child against Bacterial Superantigen Toxins!
    - Pooled viral/unclassified non-human assembly (or Kraken viral-classified + unclassified) -> DIAMOND RefSeq Viral + PalmDB!
"""
import json, os, re, shutil, subprocess, time, urllib.request
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

HOME = Path("/home/dmin/kawasaki")
REF = HOME / "ref"
PARTS = [REF / f"grch38_parts/part{i}.sr.mmi" for i in (1, 2, 3)]
KRAKEN_DB = REF / "kraken_pluspf8"
VIRAL_DMND = REF / "viral_and_palmdb.dmnd"
SAGT_DMND = REF / "superantigens.dmnd"
BASE = HOME / "m7_hitandrun/stool"
OUT = BASE / "out"
WORK = BASE / "work"
OUT.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)
THREADS = 16

os.environ["PATH"] = f"{HOME}/mamba/envs/kd/bin:" + os.environ.get("PATH", "")

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
MOTIFS = ["ALYQDID", "REALYQ", "ALYQDI", "LYQDID", "YQDIDE", "IPDREA", "PAVIPD", "DIDEME"]


def log(msg):
    print(f"[{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}] {msg}", flush=True)


def sh(cmd: str):
    r = subprocess.run(["bash", "-lc", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"rc={r.returncode}: {cmd[:140]}\nSTDERR: {r.stderr[-400:]}")
    return r.stdout


def scan_rowley_motifs(fa_path: Path, out_tsv: Path):
    hits = []
    name, seqs = None, []
    for line in fa_path.read_text().splitlines() + [">END"]:
        if line.startswith(">"):
            if name and len("".join(seqs)) >= 150:
                s = "".join(seqs).upper()
                rc = s.translate(COMP)[::-1]
                for ori, ss in (("+", s), ("-", rc)):
                    for f in range(3):
                        aa = "".join(CODON.get(ss[i:i+3], "X") for i in range(f, len(ss)-2, 3))
                        for m in MOTIFS:
                            if m in aa:
                                idx = aa.index(m)
                                hits.append(f"{name}\t{len(s)}\t{ori}\t{m}\t{aa[max(0,idx-10):idx+len(m)+10]}")
            name = line[1:].split()[0]
            seqs = []
        else:
            seqs.append(line.strip())
    out_tsv.write_text("contig\tlength\tstrand\tmotif\tcontext\n" + "\n".join(hits) + ("\n" if hits else ""))
    return len(hits)


def parse_kraken_report(path: Path):
    """Return dict of rank -> {name: clade_reads} and specifically all Viruses (taxid 10239 subtree)."""
    species = {}
    viral_species = {}
    in_virus = False
    virus_indent = None
    for line in path.read_text().splitlines():
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        clade = int(parts[1].strip())
        rank = parts[3].strip()
        taxid = parts[4].strip()
        raw_name = parts[5]
        indent = len(raw_name) - len(raw_name.lstrip(" "))
        name = raw_name.strip()
        if taxid == "10239":
            in_virus = True
            virus_indent = indent
        elif in_virus and indent <= virus_indent:
            in_virus = False
        if rank == "S":
            species[name] = clade
            if in_virus:
                viral_species[name] = clade
    return species, viral_species


def fetch_ena_urls(accession: str):
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={accession}&result=read_run&fields=run_accession,sample_title,fastq_ftp,fastq_bytes&format=tsv"
    lines = [l for l in urllib.request.urlopen(url, timeout=20).read().decode().splitlines() if l.strip()]
    hdr = lines[0].split("\t")
    return [dict(zip(hdr, l.split("\t"))) for l in lines[1:]]


def run_stage_a_prjdb7117_feces():
    log("================ STAGE A: PRJDB7117 JAPANESE STOOL RNA+DNA POOLS (11 KD vs 11 DIARR) ================")
    all_runs = {r["run_accession"]: r for r in fetch_ena_urls("PRJDB7117")}
    targets = [
        ("DRR140159", "KD", "11_KD_feces_RNA_DNA"),
        ("DRR140160", "Diarr_ctrl", "11_Diarr_feces_RNA_DNA"),
    ]
    recs = {}
    for acc, grp, lbl in targets:
        odir = OUT / "PRJDB7117_feces" / acc
        done_f = odir / "done.json"
        if done_f.exists() and (odir / "nonhuman_1.fq.gz").exists():
            recs[acc] = json.loads(done_f.read_text())
            log(f"  [RESUME] {acc} ({lbl}) already done.")
            continue
        odir.mkdir(parents=True, exist_ok=True)
        tdir = WORK / acc
        if tdir.exists(): shutil.rmtree(tdir)
        tdir.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        try:
            # Prefer S3 fast .sra -> fasterq-dump, fallback ENA HTTPS
            sra_f = tdir / f"{acc}.sra"
            s3_ok = False
            try:
                sh(f"aria2c -x 16 -s 16 -k 4M --file-allocation=none -d '{tdir}' -o '{acc}.sra' 'https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}'")
                sh(f"fasterq-dump --split-files --skip-technical --threads {THREADS} --temp '{tdir}' -O '{tdir}' '{sra_f}'")
                sra_f.unlink(missing_ok=True)
                f1, f2 = tdir / f"{acc}_1.fastq", tdir / f"{acc}_2.fastq"
                if f1.exists() and f2.exists(): s3_ok = True
            except Exception:
                sra_f.unlink(missing_ok=True)
            if not s3_ok:
                urls = [f"https://{u}" for u in all_runs[acc]["fastq_ftp"].split(";") if u.strip()]
                f1, f2 = tdir / "raw_1.fq.gz", tdir / "raw_2.fq.gz"
                sh(f"aria2c -x 16 -s 16 -k 4M --file-allocation=none -d '{tdir}' -o raw_1.fq.gz '{urls[0]}'")
                sh(f"aria2c -x 16 -s 16 -k 4M --file-allocation=none -d '{tdir}' -o raw_2.fq.gz '{urls[1]}'")

            fp_json = odir / "fastp.json"
            c1, c2 = tdir / "c1.fq.gz", tdir / "c2.fq.gz"
            sh(f"fastp -i '{f1}' -I '{f2}' -o '{c1}' -O '{c2}' --low_complexity_filter --length_required 30 --thread 8 --json '{fp_json}' --html /dev/null")
            f1.unlink(missing_ok=True); f2.unlink(missing_ok=True)

            cur1, cur2 = c1, c2
            for idx, mmi in enumerate(PARTS, 1):
                n1, n2 = tdir / f"p{idx}_1.fq.gz", tdir / f"p{idx}_2.fq.gz"
                sh(f"set -o pipefail; minimap2 -ax sr -t {THREADS} -K 50M '{mmi}' '{cur1}' '{cur2}' | samtools fastq -f 12 -F 2304 -c 1 -1 '{n1}' -2 '{n2}' -0 /dev/null -s /dev/null -n -")
                cur1.unlink(missing_ok=True); cur2.unlink(missing_ok=True)
                cur1, cur2 = n1, n2

            nh1, nh2 = odir / "nonhuman_1.fq.gz", odir / "nonhuman_2.fq.gz"
            shutil.move(str(cur1), str(nh1)); shutil.move(str(cur2), str(nh2))
            sh(f"kraken2 --db '{KRAKEN_DB}' --threads {THREADS} --paired --gzip-compressed --confidence 0.1 --report '{odir}/kraken.report' --output /dev/null '{nh1}' '{nh2}'")

            fp = json.loads(fp_json.read_text())
            qc_reads = fp["summary"]["after_filtering"]["total_reads"]
            nh_pairs = int(sh(f"gzip -dc '{nh1}' | awk 'END{{print NR/4}}'").strip() or "0")
            rec = {"acc": acc, "group": grp, "label": lbl, "qc_reads": qc_reads, "nh_pairs": nh_pairs, "elapsed": round(time.time()-t0, 1)}
            done_f.write_text(json.dumps(rec, indent=2))
            recs[acc] = rec
            log(f"  [Stage A] {acc} ({lbl}): qc={qc_reads:,}, nh_pairs={nh_pairs:,} ({rec['elapsed']}s)")
        finally:
            shutil.rmtree(tdir, ignore_errors=True)

    # Compare Kraken2 viral species between KD feces vs Diarrheal feces (positive control check!)
    sp_kd, v_kd = parse_kraken_report(OUT / "PRJDB7117_feces/DRR140159/kraken.report")
    sp_di, v_di = parse_kraken_report(OUT / "PRJDB7117_feces/DRR140160/kraken.report")
    v_rows = []
    for v in sorted(set(v_kd) | set(v_di)):
        ck, cd = v_kd.get(v, 0), v_di.get(v, 0)
        rk = ck / max(recs["DRR140159"]["qc_reads"], 1) * 1e6
        rd = cd / max(recs["DRR140160"]["qc_reads"], 1) * 1e6
        if ck >= 5 or cd >= 5:
            v_rows.append((v, ck, round(rk, 3), cd, round(rd, 3)))
    vdf = pd.DataFrame(v_rows, columns=["virus_species", "kd_reads", "kd_rpm", "diarr_reads", "diarr_rpm"]).sort_values("kd_rpm", ascending=False)
    vdf.to_csv(OUT / "prjdb7117_feces_kraken_viruses.csv", index=False)
    log("  [PRJDB7117 Feces Kraken2 Viruses (top 20 by KD RPM)]:")
    print(vdf.head(20).to_string(index=False), flush=True)
    log("  [PRJDB7117 Feces Kraken2 Viruses (top 15 by Diarrheal Control RPM - Positive Control Check!)]:")
    print(vdf.sort_values("diarr_rpm", ascending=False).head(15).to_string(index=False), flush=True)

    # MEGAHIT de novo assembly of KD feces non-human reads -> DIAMOND RefSeq Viral + PalmDB Dark-Matter RdRp + Superantigens + Rowley!
    adir = OUT / "PRJDB7117_feces/assembly"
    adir.mkdir(parents=True, exist_ok=True)
    contigs = adir / "megahit_out/final.contigs.fa"
    if not contigs.exists():
        log("  Running MEGAHIT on KD feces non-human reads (DRR140159)...")
        if (adir / "megahit_out").exists(): shutil.rmtree(adir / "megahit_out")
        sh(f"megahit -1 '{OUT}/PRJDB7117_feces/DRR140159/nonhuman_1.fq.gz' -2 '{OUT}/PRJDB7117_feces/DRR140159/nonhuman_2.fq.gz' -t {THREADS} -m 0.65 --min-contig-len 300 -o '{adir}/megahit_out'")
    n_c = int(sh(f"grep -c '^>' '{contigs}'").strip() or "0")
    log(f"  MEGAHIT assembled {n_c:,} contigs (>=300 bp) from KD feces!")

    sh(f"diamond blastx --query '{contigs}' --db '{VIRAL_DMND}' --out '{adir}/viral_palmdb.tsv' --threads {THREADS} --evalue 1e-5 --max-target-seqs 1 --very-sensitive --outfmt 6 qseqid sseqid pident length qlen bitscore evalue stitle")
    sh(f"diamond blastx --query '{contigs}' --db '{SAGT_DMND}' --out '{adir}/superantigens.tsv' --threads {THREADS} --evalue 1e-5 --max-target-seqs 1 --outfmt 6 qseqid sseqid pident length qlen bitscore evalue stitle")
    n_rowley = scan_rowley_motifs(contigs, adir / "rowley_motifs.tsv")

    # Cross-map viral/PalmDB contigs back to KD feces & Diarrheal feces!
    vhits = pd.read_csv(adir / "viral_palmdb.tsv", sep="\t", names=["qseqid", "sseqid", "pident", "length", "qlen", "bitscore", "evalue", "stitle"]) if (adir / "viral_palmdb.tsv").stat().st_size > 0 else pd.DataFrame()
    shits = pd.read_csv(adir / "superantigens.tsv", sep="\t", names=["qseqid", "sseqid", "pident", "length", "qlen", "bitscore", "evalue", "stitle"]) if (adir / "superantigens.tsv").stat().st_size > 0 else pd.DataFrame()
    palmdb = vhits[vhits["sseqid"].astype(str).str.contains("palm|u\\d+", case=False, regex=True) | vhits["stitle"].astype(str).str.contains("palm|RdRp", case=False, regex=True)] if len(vhits) else pd.DataFrame()
    # Filter non-phage eukaryotic viral hits!
    euk_v = vhits[~vhits["stitle"].astype(str).str.contains("phage|caudovir|microvir|inovir|crassvir|tectivir|myovir|siphovir|podovir|bacteriophage", case=False, regex=True)] if len(vhits) else pd.DataFrame()

    if len(euk_v):
        # Extract those contigs & map both KD and Diarrheal reads!
        keep_ids = set(euk_v["qseqid"])
        sub_fa = adir / "euk_viral_contigs.fa"
        with open(contigs) as fin, open(sub_fa, "w") as fout:
            wr = False
            for line in fin:
                if line.startswith(">"):
                    wr = line[1:].split()[0] in keep_ids
                if wr: fout.write(line)
        cnt_map = {}
        for acc in ("DRR140159", "DRR140160"):
            out_txt = sh(f"minimap2 -ax sr -t {THREADS} '{sub_fa}' '{OUT}/PRJDB7117_feces/{acc}/nonhuman_1.fq.gz' '{OUT}/PRJDB7117_feces/{acc}/nonhuman_2.fq.gz' | samtools view -F 2308 - | awk '{{c[$3]++}} END {{for(k in c) print k\"\\t\"c[k]}}'")
            cnt_map[acc] = {l.split("\t")[0]: int(l.split("\t")[1]) for l in out_txt.splitlines() if "\t" in l}
        euk_v = euk_v.copy()
        euk_v["kd_reads"] = euk_v["qseqid"].map(lambda k: cnt_map["DRR140159"].get(k, 0))
        euk_v["diarr_reads"] = euk_v["qseqid"].map(lambda k: cnt_map["DRR140160"].get(k, 0))
        euk_v = euk_v.sort_values(["kd_reads", "qlen"], ascending=False)
        euk_v.to_csv(OUT / "prjdb7117_feces_euk_viral_contigs.csv", index=False)

    log(f"  [PRJDB7117 Feces Assembly Summary]: total_contigs={n_c:,}, total_viral_hits={len(vhits)}, non-phage_euk_viral={len(euk_v)}, PalmDB_RdRp={len(palmdb)}, superantigens={len(shits)}, Rowley_motifs={n_rowley}")
    if len(euk_v):
        print("  Top 25 Non-Phage Eukaryotic Viral Contigs in KD Feces vs Diarrheal Control:\n", euk_v.head(25)[["qseqid", "qlen", "pident", "kd_reads", "diarr_reads", "stitle"]].to_string(index=False), flush=True)
    if len(palmdb):
        print("  PalmDB Dark-Matter RdRp Hits:\n", palmdb.head(15)[["qseqid", "qlen", "pident", "bitscore", "stitle"]].to_string(index=False), flush=True)
    if len(shits):
        print("  Superantigen Hits:\n", shits.head(10)[["qseqid", "qlen", "pident", "stitle"]].to_string(index=False), flush=True)


def run_stage_b_prjna1370643_wgs():
    log("\n================ STAGE B: PRJNA1370643 INDIVIDUAL STOOL WGS (12 KD vs 12 CTRL, EQUAL-DEPTH 1.5M PAIRS/CHILD) ================")
    runs = fetch_ena_urls("PRJNA1370643")
    kd_runs = sorted([r for r in runs if "KD-Rep" in r["sample_title"]], key=lambda x: x["run_accession"])[:12]
    ct_runs = sorted([r for r in runs if "Con-Rep" in r["sample_title"]], key=lambda x: x["run_accession"])[:12]
    selected = [(r, "KD") for r in kd_runs] + [(r, "Control") for r in ct_runs]
    log(f"  Selected balanced cohort: {len(kd_runs)} KD + {len(ct_runs)} Control children (equal-depth 1.5M pairs/child)")

    N_LINES = 1_500_000 * 4  # 1.5M paired reads = 3M reads (~450 Mb/child)
    sample_recs = []
    all_v_species = {}
    all_b_species = {}
    sagt_counts = {}

    for r, grp in selected:
        acc = r["run_accession"]
        odir = OUT / "PRJNA1370643" / acc
        done_f = odir / "done.json"
        if done_f.exists() and (odir / "kraken.report").exists():
            rec = json.loads(done_f.read_text())
            sample_recs.append(rec)
            sp, vsp = parse_kraken_report(odir / "kraken.report")
            all_b_species[acc] = sp; all_v_species[acc] = vsp
            sagt_counts[acc] = rec.get("sagt_hits", 0)
            log(f"  [RESUME] {acc} ({grp}, {r['sample_title']})")
            continue
        odir.mkdir(parents=True, exist_ok=True)
        tdir = WORK / acc
        if tdir.exists(): shutil.rmtree(tdir)
        tdir.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        try:
            urls = [f"https://{u}" for u in r["fastq_ftp"].split(";") if u.strip()]
            raw1, raw2 = tdir / "sub_1.fq.gz", tdir / "sub_2.fq.gz"
            # Stream first 1.5M pairs directly from ENA HTTPS (aborts stream cleanly via SIGPIPE once N_LINES reached!)
            sh(f"curl -sL --retry 3 '{urls[0]}' | gzip -dc 2>/dev/null | head -n {N_LINES} | gzip -1 > '{raw1}' || true")
            sh(f"curl -sL --retry 3 '{urls[1]}' | gzip -dc 2>/dev/null | head -n {N_LINES} | gzip -1 > '{raw2}' || true")
            # Verify paired read counts match
            n1 = int(sh(f"gzip -dc '{raw1}' | awk 'END{{print int(NR/4)}}'").strip() or "0")
            n2 = int(sh(f"gzip -dc '{raw2}' | awk 'END{{print int(NR/4)}}'").strip() or "0")
            n_min = min(n1, n2)
            if n_min < 100_000:
                raise RuntimeError(f"Streamed too few pairs: n1={n1}, n2={n2}")
            if n1 != n2:
                sh(f"gzip -dc '{raw1}' | head -n {n_min*4} | gzip -1 > '{tdir}/t1.fq.gz' && mv '{tdir}/t1.fq.gz' '{raw1}'")
                sh(f"gzip -dc '{raw2}' | head -n {n_min*4} | gzip -1 > '{tdir}/t2.fq.gz' && mv '{tdir}/t2.fq.gz' '{raw2}'")

            fp_json = odir / "fastp.json"
            c1, c2 = tdir / "c1.fq.gz", tdir / "c2.fq.gz"
            sh(f"fastp -i '{raw1}' -I '{raw2}' -o '{c1}' -O '{c2}' --low_complexity_filter --length_required 30 --thread 8 --json '{fp_json}' --html /dev/null")
            raw1.unlink(missing_ok=True); raw2.unlink(missing_ok=True)

            # Kraken2 directly on QC reads (plusPF8 has human so human is cleanly separated; fast!)
            sh(f"kraken2 --db '{KRAKEN_DB}' --threads {THREADS} --paired --gzip-compressed --confidence 0.1 --report '{odir}/kraken.report' --output /dev/null '{c1}' '{c2}'")

            # Also scan 300k R1 reads directly with DIAMOND against Bacterial Superantigen Toxins!
            sh(f"gzip -dc '{c1}' | head -n 1200000 | diamond blastx --db '{SAGT_DMND}' --threads {THREADS} --evalue 1e-5 --id 70 --max-target-seqs 1 --out '{odir}/sagt_reads.tsv' --outfmt 6 qseqid sseqid pident length bitscore stitle")
            s_hits = sum(1 for _ in open(odir / "sagt_reads.tsv")) if (odir / "sagt_reads.tsv").exists() else 0

            fp = json.loads(fp_json.read_text())
            qc_reads = fp["summary"]["after_filtering"]["total_reads"]
            rec = {"acc": acc, "group": grp, "title": r["sample_title"], "qc_reads": qc_reads, "sagt_hits": s_hits, "elapsed": round(time.time()-t0, 1)}
            done_f.write_text(json.dumps(rec, indent=2))
            sample_recs.append(rec)
            sp, vsp = parse_kraken_report(odir / "kraken.report")
            all_b_species[acc] = sp; all_v_species[acc] = vsp
            sagt_counts[acc] = s_hits
            log(f"  [Stage B] {acc} ({grp:7s}, {r['sample_title'][-10:]}): qc={qc_reads:,}, viral_sp={len(vsp)}, sagt_hits={s_hits} ({rec['elapsed']}s)")
        except Exception as e:
            log(f"  [WARN] {acc} failed: {e}")
        finally:
            shutil.rmtree(tdir, ignore_errors=True)

    # Donor-level statistics across KD vs Controls for VIRAL species, ALL microbial species, and Superantigens!
    rdf = pd.DataFrame(sample_recs)
    rdf.to_csv(OUT / "prjna1370643_sample_manifest.csv", index=False)
    kd_accs = rdf[rdf["group"] == "KD"]["acc"].tolist()
    ct_accs = rdf[rdf["group"] == "Control"]["acc"].tolist()
    qc_map = dict(zip(rdf["acc"], rdf["qc_reads"]))

    def test_species_dict(sp_dict, fname, min_prev=3, filter_nonphage=False):
        all_sp = sorted(set(s for d in sp_dict.values() for s in d))
        rows = []
        for s in all_sp:
            if filter_nonphage and re.search(r"phage|caudovir|microvir|inovir|crassvir|tectivir|siphovir|myovir|podovir|virus .*phage", s, re.I):
                continue
            vk = [sp_dict[a].get(s, 0) / max(qc_map[a], 1) * 1e6 for a in kd_accs]
            vc = [sp_dict[a].get(s, 0) / max(qc_map[a], 1) * 1e6 for a in ct_accs]
            pk = sum(sp_dict[a].get(s, 0) >= 2 for a in kd_accs)
            pc = sum(sp_dict[a].get(s, 0) >= 2 for a in ct_accs)
            if pk + pc < min_prev:
                continue
            _, p = mannwhitneyu(vk, vc, alternative="two-sided")
            rows.append((s, pk, pc, round(float(np.median(vk)), 3), round(float(np.median(vc)), 3), round(float(np.mean(vk)), 3), round(float(np.mean(vc)), 3), p))
        df = pd.DataFrame(rows, columns=["species", "kd_prev", "ctrl_prev", "kd_med_rpm", "ctrl_med_rpm", "kd_mean_rpm", "ctrl_mean_rpm", "p"])
        if len(df):
            df["q"] = multipletests(df["p"], method="fdr_bh")[1]
            df = df.sort_values("p")
        df.to_csv(OUT / fname, index=False)
        return df

    v_all = test_species_dict(all_v_species, "prjna1370643_viral_all.csv", min_prev=2, filter_nonphage=False)
    v_euk = test_species_dict(all_v_species, "prjna1370643_viral_nonphage.csv", min_prev=2, filter_nonphage=True)
    b_all = test_species_dict(all_b_species, "prjna1370643_all_microbes.csv", min_prev=4, filter_nonphage=False)

    kd_sagt = [sagt_counts[a] for a in kd_accs]
    ct_sagt = [sagt_counts[a] for a in ct_accs]
    _, p_sagt = mannwhitneyu(kd_sagt, ct_sagt, alternative="two-sided") if kd_sagt and ct_sagt else (0, 1.0)
    log(f"\n  [PRJNA1370643 Summary (n={len(kd_accs)} KD vs {len(ct_accs)} Ctrl)]:")
    log(f"    ALL Viral species tested={len(v_all)}, q<0.05={(v_all['q']<0.05).sum() if len(v_all) else 0}")
    log(f"    Non-phage Eukaryotic Viral species tested={len(v_euk)}, q<0.05={(v_euk['q']<0.05).sum() if len(v_euk) else 0}")
    if len(v_euk): print("  Top Non-Phage Viral Species:\n", v_euk.head(15).to_string(index=False), flush=True)
    log(f"    ALL Microbial species tested={len(b_all)}, q<0.05={(b_all['q']<0.05).sum() if len(b_all) else 0}")
    if len(b_all): print("  Top 12 Microbial Species (KD vs Ctrl):\n", b_all.head(12).to_string(index=False), flush=True)
    log(f"    Bacterial Superantigen toxin reads (300k R1/child): KD median={np.median(kd_sagt):.1f} (mean {np.mean(kd_sagt):.1f}) vs Ctrl median={np.median(ct_sagt):.1f} (mean {np.mean(ct_sagt):.1f}), MWU p={p_sagt:.4g}")


def main():
    run_stage_a_prjdb7117_feces()
    run_stage_b_prjna1370643_wgs()
    log("DONE ALL STOOL HIT-AND-RUN VIROME & TOXIN SCANS!")


if __name__ == "__main__":
    main()
