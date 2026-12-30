#!/usr/bin/env python3
"""Build 14,968-locus Telescope HERV FASTA from local GRCh38 + polymorphic HERV-K113/K115,
and immediately scan 6-frame translations for Rowley KDpeptide1 epitope motifs!"""
import re, urllib.request
from collections import defaultdict
from pathlib import Path

REF = Path("/Volumes/NVME/kawasaki/data/ref")
GTF = REF / "blindspots/retro.hg38.v1.gtf"
GENOME = REF / "GRCh38.primary_assembly.genome.fa"
OUT_FA = REF / "blindspots/telescope_herv_hg38.fa"
OUT_META = REF / "blindspots/telescope_herv_meta.tsv"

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

def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]

def translate3(seq: str):
    seq = seq.upper()
    return ["".join(CODON.get(seq[i:i+3], "X") for i in range(f, len(seq)-2, 3)) for f in range(3)]

def main():
    # 1. Parse GTF -> locus intervals (chrom -> list of (locus, start, end, strand, repFamily, repName))
    loci = defaultdict(lambda: [None, 10**12, 0, "+", "", ""])
    with GTF.open() as f:
        for line in f:
            if line.startswith("#"): continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9: continue
            chrom, _, _, s, e, _, strand, _, attr = parts
            s, e = int(s), int(e)
            m_loc = re.search(r'locus "([^"]+)"', attr)
            if not m_loc: continue
            loc = m_loc.group(1)
            m_fam = re.search(r'repFamily "([^"]+)"', attr)
            m_rep = re.search(r'repName "([^"]+)"', attr)
            rec = loci[loc]
            rec[0] = chrom
            if s < rec[1]: rec[1] = s
            if e > rec[2]: rec[2] = e
            rec[3] = strand
            if m_fam and not rec[4]: rec[4] = m_fam.group(1)
            if m_rep and "int" in m_rep.group(1): rec[5] = m_rep.group(1)
            elif m_rep and not rec[5]: rec[5] = m_rep.group(1)

    by_chrom = defaultdict(list)
    for loc, (chrom, s, e, strand, fam, rep) in loci.items():
        by_chrom[chrom].append((loc, s, e, strand, fam, rep))
    print(f"Parsed {len(loci)} unique HERV loci across {len(by_chrom)} contigs")

    # 2. Stream GRCh38 chromosome-by-chromosome (low RAM!) and extract HERV sequences
    # Also scan 6-frame translations for Rowley epitope motifs!
    # KDpeptide1 = KPAVIPDREALYQDIDEMEEC (core ALYQ / REALYQ / YQDID / VIPDR)
    motifs = ["ALYQDID", "REALYQ", "ALYQDI", "LYQDID", "YQDIDE", "IPDREA", "PAVIPD", "DIDEME"]
    epi_hits = []
    written = 0

    with OUT_FA.open("w") as out_fa, OUT_META.open("w") as out_meta:
        out_meta.write("locus\tchrom\tstart\tend\tstrand\tlength\tfamily\trepName\n")
        cur_chr = None
        chunks = []

        def flush_chr(chrom, seq_chunks):
            nonlocal written
            if not chrom or chrom not in by_chrom:
                return
            seq = "".join(seq_chunks)
            slen = len(seq)
            for loc, s, e, strand, fam, rep in by_chrom[chrom]:
                s0 = max(0, s - 1)
                e0 = min(slen, e)
                if e0 - s0 < 100:
                    continue
                sub = seq[s0:e0].upper()
                if strand == "-":
                    sub = revcomp(sub)
                out_fa.write(f">{loc}\n{sub}\n")
                out_meta.write(f"{loc}\t{chrom}\t{s}\t{e}\t{strand}\t{len(sub)}\t{fam}\t{rep}\n")
                written += 1
                # Scan sense + antisense 3 frames for Rowley motifs
                for ori, ss in (("+", sub), ("-", revcomp(sub))):
                    for fidx, aa in enumerate(translate3(ss)):
                        for m in motifs:
                            if m in aa:
                                idx = aa.index(m)
                                epi_hits.append((loc, chrom, fam, rep, ori, m, aa[max(0,idx-10):idx+len(m)+10]))

        with GENOME.open() as gf:
            for line in gf:
                if line.startswith(">"):
                    flush_chr(cur_chr, chunks)
                    cur_chr = line[1:].split()[0]
                    chunks = []
                else:
                    if cur_chr in by_chrom:
                        chunks.append(line.strip())
            flush_chr(cur_chr, chunks)

        # 3. Also append non-reference polymorphic HERV-K113 (AY037928.1) & HERV-K115 (AY037929.1) from NCBI!
        for name, acc in [("HERVK113_polymorphic_19p12", "AY037928.1"), ("HERVK115_polymorphic_8p23.1", "AY037929.1")]:
            try:
                url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
                fa_txt = urllib.request.urlopen(url, timeout=20).read().decode()
                seq = "".join(l.strip() for l in fa_txt.splitlines() if not l.startswith(">")).upper()
                if len(seq) > 5000:
                    out_fa.write(f">{name}\n{seq}\n")
                    out_meta.write(f"{name}\tnonref\t1\t{len(seq)}\t+\t{len(seq)}\tERVK\t{acc}\n")
                    written += 1
                    print(f"Appended non-reference polymorphic {name} ({acc}, {len(seq)} bp)")
                    for ori, ss in (("+", seq), ("-", revcomp(seq))):
                        for fidx, aa in enumerate(translate3(ss)):
                            for m in motifs:
                                if m in aa:
                                    idx = aa.index(m)
                                    epi_hits.append((name, "nonref", "ERVK", acc, ori, m, aa[max(0,idx-10):idx+len(m)+10]))
            except Exception as ex:
                print(f"Warning fetching {name}: {ex}")

    print(f"Wrote {written} HERV proviral loci to {OUT_FA} ({OUT_FA.stat().st_size/1e6:.1f} MB)")
    print(f"\n=== ROWLEY KDpeptide1 MOTIF SCAN ACROSS ALL {written} HUMAN HERV LOCI (6-FRAME) ===")
    print(f"Total motif hits: {len(epi_hits)}")
    for h in epi_hits[:30]:
        print(" ", h)

if __name__ == "__main__":
    main()
