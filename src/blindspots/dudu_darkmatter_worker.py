#!/usr/bin/env python3
"""Dudu 20-thread i9 Dark-Matter Novel Virus (MEGAHIT + DIAMOND RefSeq Viral + PalmDB RdRp)
+ Bacterial Superantigen + Reverse Epitope (Rowley KPAVIPDREALYQDIDEMEEC) Pipeline.

Stage 1: DRP004680 Japanese Viral-Enriched Nuclease-Treated Nasopharyngeal Aspirate Pools
         (11 KD vs 11 Respiratory Infection vs 11 Diarrheal Controls)
Stage 2: ERP189738 Imperial Pharyngeal Shotgun Metagenomics (8 non-Fb vs 8 -Fb Febrile Controls)
"""
import json, os, shutil, subprocess, sys, time
from collections import Counter
from pathlib import Path

HOME = Path("/home/dmin/kawasaki")
REF = HOME / "ref"
PARTS = [REF / f"grch38_parts/part{i}.sr.mmi" for i in (1, 2, 3)]
KRAKEN_DB = REF / "kraken_pluspf8"
VIRAL_DMND = REF / "viral_and_palmdb.dmnd"
SAGT_DMND = REF / "superantigens.dmnd"
OUT = HOME / "out"
WORK = HOME / "work"
STATUS_F = HOME / "dudu_status.json"
THREADS = 16

os.environ["PATH"] = f"{HOME}/mamba/envs/kd/bin:" + os.environ.get("PATH", "")

DRP004680_NP = [
    {"cohort": "DRP004680", "run_accession": "DRR140170", "group": "KD", "label": "11_KD_NP_nuclease_viral"},
    {"cohort": "DRP004680", "run_accession": "DRR140172", "group": "Resp_ctrl", "label": "11_Resp_NP_nuclease_viral"},
    {"cohort": "DRP004680", "run_accession": "DRR140171", "group": "Diarr_ctrl", "label": "11_Diarr_NP_nuclease_viral"},
    {"cohort": "DRP004680", "run_accession": "DRR140167", "group": "KD", "label": "11_KD_NP_untreated"},
    {"cohort": "DRP004680", "run_accession": "DRR140169", "group": "Resp_ctrl", "label": "11_Resp_NP_untreated"},
    {"cohort": "DRP004680", "run_accession": "DRR140168", "group": "Diarr_ctrl", "label": "11_Diarr_NP_untreated"},
]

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


def save_status(st):
    st["updated_at"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    STATUS_F.write_text(json.dumps(st, indent=2))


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


def download_and_deplete(item: dict):
    coh, acc, grp = item["cohort"], item["run_accession"], item["group"]
    odir = OUT / coh / acc
    done_f = odir / "done.json"
    if done_f.exists() and (odir / "nonhuman_1.fq.gz").exists():
        return json.loads(done_f.read_text())

    odir.mkdir(parents=True, exist_ok=True)
    tdir = WORK / acc
    if tdir.exists():
        shutil.rmtree(tdir)
    tdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    try:
        # 1. Prefer fast AWS S3 (.sra -> fasterq-dump), fallback to ENA HTTPS fastq_ftp
        sra_f = tdir / f"{acc}.sra"
        s3_ok = False
        try:
            sh(f"aria2c -x 16 -s 16 -k 4M --file-allocation=none -d '{tdir}' -o '{acc}.sra' 'https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}'")
            sh(f"fasterq-dump --split-files --skip-technical --threads {THREADS} --temp '{tdir}' -O '{tdir}' '{sra_f}'")
            sra_f.unlink(missing_ok=True)
            f1, f2 = tdir / f"{acc}_1.fastq", tdir / f"{acc}_2.fastq"
            if f1.exists() and f2.exists():
                s3_ok = True
        except Exception:
            sra_f.unlink(missing_ok=True)
        if not s3_ok:
            ftp = item.get("fastq_ftp", "")
            urls = [f"https://{u}" for u in ftp.split(";") if u.strip()]
            f1, f2 = tdir / "raw_1.fq.gz", tdir / "raw_2.fq.gz"
            sh(f"aria2c -x 16 -s 16 -k 4M --file-allocation=none -d '{tdir}' -o raw_1.fq.gz '{urls[0]}'")
            sh(f"aria2c -x 16 -s 16 -k 4M --file-allocation=none -d '{tdir}' -o raw_2.fq.gz '{urls[1]}'")

        # 2. fastp QC
        fp_json = odir / "fastp.json"
        c1, c2 = tdir / "c1.fq.gz", tdir / "c2.fq.gz"
        sh(f"fastp -i '{f1}' -I '{f2}' -o '{c1}' -O '{c2}' --low_complexity_filter --length_required 30 --thread 8 --json '{fp_json}' --html /dev/null")
        f1.unlink(missing_ok=True); f2.unlink(missing_ok=True)

        # 3. 3-part GRCh38 host depletion (16 threads, low RAM!)
        cur1, cur2 = c1, c2
        for idx, mmi in enumerate(PARTS, 1):
            n1, n2 = tdir / f"p{idx}_1.fq.gz", tdir / f"p{idx}_2.fq.gz"
            sh(f"set -o pipefail; minimap2 -ax sr -t {THREADS} -K 50M '{mmi}' '{cur1}' '{cur2}' | samtools fastq -f 12 -F 2304 -c 1 -1 '{n1}' -2 '{n2}' -0 /dev/null -s /dev/null -n -")
            cur1.unlink(missing_ok=True); cur2.unlink(missing_ok=True)
            cur1, cur2 = n1, n2

        # Save compact nonhuman reads for assembly & cross-mapping
        nh1, nh2 = odir / "nonhuman_1.fq.gz", odir / "nonhuman_2.fq.gz"
        shutil.move(str(cur1), str(nh1))
        shutil.move(str(cur2), str(nh2))

        # 4. Kraken2 PlusPF-8
        sh(f"kraken2 --db '{KRAKEN_DB}' --threads {THREADS} --paired --gzip-compressed --confidence 0.1 --report '{odir}/kraken.report' --output /dev/null '{nh1}' '{nh2}'")

        fp = json.loads(fp_json.read_text())
        qc_reads = fp["summary"]["after_filtering"]["total_reads"]
        nh_pairs = int(sh(f"gzip -dc '{nh1}' | awk 'END{{print NR/4}}'").strip() or "0")
        elapsed = round(time.time() - t0, 1)
        rec = {
            "cohort": coh, "run_accession": acc, "group": grp, "label": item.get("label", item.get("alias", acc)),
            "qc_reads": qc_reads, "nonhuman_pairs": nh_pairs, "elapsed_sec": elapsed, "status": "completed",
        }
        done_f.write_text(json.dumps(rec, indent=2))
        log(f"  [{coh}] {acc} ({rec['label']}): qc={qc_reads:,}, nh_pairs={nh_pairs:,} ({elapsed}s)")
        return rec
    finally:
        shutil.rmtree(tdir, ignore_errors=True)


def run_darkmatter_assembly(cohort: str, items: list):
    """Pool KD non-human reads -> MEGAHIT -> DIAMOND blastx (RefSeq Viral + PalmDB RdRp + Superantigens)
    -> Rowley motif scan -> map EVERY sample back to viral/RdRp contigs for exact KD vs Control RPM!"""
    nv_dir = OUT / "darkmatter" / cohort
    nv_dir.mkdir(parents=True, exist_ok=True)
    sum_f = nv_dir / "summary.json"
    if sum_f.exists():
        log(f"[{cohort}] Dark-matter assembly already completed.")
        return

    kd_items = [x for x in items if x["group"] == "KD" or x["group"] == "KD_or_other"]
    kd_r1 = [str(OUT / cohort / x["run_accession"] / "nonhuman_1.fq.gz") for x in kd_items if (OUT / cohort / x["run_accession"] / "nonhuman_1.fq.gz").exists()]
    kd_r2 = [str(OUT / cohort / x["run_accession"] / "nonhuman_2.fq.gz") for x in kd_items if (OUT / cohort / x["run_accession"] / "nonhuman_2.fq.gz").exists()]
    if not kd_r1:
        log(f"[{cohort}] No KD nonhuman reads to assemble!")
        return

    log(f"[{cohort}] === MEGAHIT DE NOVO ASSEMBLY ({len(kd_r1)} KD pools/samples, {THREADS} threads) ===")
    mh_dir = nv_dir / "megahit_kd"
    if mh_dir.exists():
        shutil.rmtree(mh_dir)
    # Cap memory to 7 GB for 11 GB WSL2 safety
    sh(f"megahit -1 {','.join(kd_r1)} -2 {','.join(kd_r2)} -t {THREADS} -m 7000000000 --min-contig-len 300 -o '{mh_dir}'")
    contigs = mh_dir / "final.contigs.fa"
    n_ctgs = int(sh(f"grep -c '^>' '{contigs}'").strip() or "0")
    log(f"[{cohort}] Assembled {n_ctgs:,} contigs >=300bp")

    # 1. DIAMOND blastx vs RefSeq Viral + PalmDB Dark-Matter RdRp
    log(f"[{cohort}] === DIAMOND BLASTX vs RefSeq Viral + PalmDB Dark-Matter RdRp ===")
    v_tsv = nv_dir / "diamond_viral_palmdb.tsv"
    sh(f"diamond blastx -q '{contigs}' -d '{VIRAL_DMND}' -o '{v_tsv}' -p {THREADS} --very-sensitive -e 1e-5 --max-target-seqs 3 --outfmt 6 qseqid sseqid pident length evalue bitscore qlen stitle")

    # 2. DIAMOND blastx vs Bacterial Superantigens
    log(f"[{cohort}] === DIAMOND BLASTX vs Bacterial Superantigen Toxins ===")
    s_tsv = nv_dir / "diamond_superantigens.tsv"
    sh(f"diamond blastx -q '{contigs}' -d '{SAGT_DMND}' -o '{s_tsv}' -p {THREADS} --sensitive -e 1e-5 --max-target-seqs 2 --outfmt 6 qseqid sseqid pident length evalue bitscore qlen stitle")

    # 3. 6-frame Rowley KPAVIPDREALYQDIDEMEEC motif scan across ALL assembled contigs!
    n_epi = scan_rowley_motifs(contigs, nv_dir / "rowley_motif_hits.tsv")
    log(f"[{cohort}] Rowley epitope motif scan across {n_ctgs:,} contigs -> {n_epi} hits")

    # 4. Extract viral/RdRp + superantigen hit contigs & map ALL cohort samples back to quantify KD vs Control RPM!
    hit_ids = set()
    for p in (v_tsv, s_tsv):
        if p.exists():
            for line in p.read_text().splitlines():
                if line.strip():
                    hit_ids.add(line.split("\t")[0])
    hit_fa = nv_dir / "hit_contigs.fa"
    with hit_fa.open("w") as out_f:
        keep = False
        with contigs.open() as in_f:
            for line in in_f:
                if line.startswith(">"):
                    cid = line[1:].split()[0]
                    keep = cid in hit_ids
                if keep:
                    out_f.write(line)
    log(f"[{cohort}] Extracted {len(hit_ids):,} viral/RdRp/superantigen hit contigs; mapping all {len(items)} samples back...")

    rows = ["cohort,run_accession,group,label,contig_id,mapped_reads,rpm"]
    if len(hit_ids) > 0:
        for it in items:
            acc = it["run_accession"]
            odir = OUT / cohort / acc
            dn = odir / "done.json"
            if not dn.exists():
                continue
            meta = json.loads(dn.read_text())
            nh1, nh2 = odir / "nonhuman_1.fq.gz", odir / "nonhuman_2.fq.gz"
            paf = sh(f"minimap2 -x sr -t {THREADS} --secondary=no '{hit_fa}' '{nh1}' '{nh2}'")
            cnts = Counter()
            for line in paf.splitlines():
                ps = line.split("\t")
                if len(ps) >= 12 and int(ps[10]) >= 45 and int(ps[9]) / max(int(ps[10]), 1) >= 0.90:
                    cnts[ps[5]] += 1
            denom = max(meta["qc_reads"], 1.0)
            for cid, c in cnts.items():
                rows.append(f"{cohort},{acc},{it['group']},{meta['label']},{cid},{c},{c/denom*1e6:.4f}")
    (nv_dir / "hit_contig_sample_counts.csv").write_text("\n".join(rows) + "\n")

    # Remove bulky raw nonhuman fastqs after mapping to keep disk tidy
    for it in items:
        odir = OUT / cohort / it["run_accession"]
        (odir / "nonhuman_1.fq.gz").unlink(missing_ok=True)
        (odir / "nonhuman_2.fq.gz").unlink(missing_ok=True)
    # Remove intermediate megahit dirs except final.contigs.fa
    shutil.rmtree(mh_dir / "intermediate_contigs", ignore_errors=True)

    summary = {
        "cohort": cohort, "n_assembled_contigs": n_ctgs,
        "n_viral_palmdb_or_sagt_contigs": len(hit_ids),
        "n_rowley_motif_hits": n_epi, "n_mapped_rows": len(rows) - 1, "status": "completed",
    }
    sum_f.write_text(json.dumps(summary, indent=2))
    log(f"[{cohort}] DARK-MATTER ASSEMBLY COMPLETE: {summary}")


def main():
    st = {"status": "running", "stage": "DRP004680_NP_darkmatter", "completed": {}}
    save_status(st)

    # Stage 1: DRP004680 Viral-Enriched Nasopharyngeal Aspirates (6 pools)
    if (OUT / "darkmatter/DRP004680/summary.json").exists():
        log("=== STAGE 1 DRP004680 ALREADY COMPLETED (skipping directly to Stage 2!) ===")
        st["completed"]["DRP004680_NP"] = f"{len(DRP004680_NP)}/{len(DRP004680_NP)}"
        save_status(st)
    else:
        log("=== STAGE 1: DRP004680 JAPANESE VIRAL-ENRICHED NASOPHARYNGEAL ASPIRATES ===")
        done1 = 0
        for it in DRP004680_NP:
            try:
                download_and_deplete(it)
                done1 += 1
                st["completed"]["DRP004680_NP"] = f"{done1}/{len(DRP004680_NP)}"
                save_status(st)
            except Exception as e:
                log(f"ERROR DRP004680 {it['run_accession']}: {e}")
        run_darkmatter_assembly("DRP004680", DRP004680_NP)

    # Stage 2: ERP189738 Imperial Pharyngeal Shotgun Metagenomics (8 non-Fb vs 8 -Fb)
    erp_json = HOME / "scripts/erp189738_pilot16.json"
    if erp_json.exists():
        st["stage"] = "ERP189738_pharyngeal_darkmatter"
        save_status(st)
        erp_items = json.loads(erp_json.read_text())
        for x in erp_items:
            x["cohort"] = "ERP189738"
        log(f"=== STAGE 2: ERP189738 PHARYNGEAL SHOTGUN METAGENOMICS ({len(erp_items)} runs) ===")
        done2 = 0
        for it in erp_items:
            try:
                download_and_deplete(it)
                done2 += 1
                st["completed"]["ERP189738"] = f"{done2}/{len(erp_items)}"
                save_status(st)
            except Exception as e:
                log(f"ERROR ERP189738 {it['run_accession']}: {e}")
        run_darkmatter_assembly("ERP189738", erp_items)

    # Pack compact results tarball (excluding huge final.contigs.fa)
    sh(f"cd '{HOME}' && tar --exclude='nonhuman_*.fq.gz' --exclude='final.contigs.fa' -czf dudu_darkmatter_results.tar.gz out/")
    st["status"] = "completed"
    st["stage"] = "done"
    save_status(st)
    log("=== ALL DUDU DARK-MATTER STAGES COMPLETED! ===")


if __name__ == "__main__":
    main()
