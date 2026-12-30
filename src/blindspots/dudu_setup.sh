#!/usr/bin/env bash
set -euo pipefail
mkdir -p ~/kawasaki/bin ~/kawasaki/ref/grch38_parts ~/kawasaki/ref/kraken_pluspf8 ~/kawasaki/work ~/kawasaki/out
cd ~/kawasaki

echo "[$(date -u +%FT%TZ)] === 1. INSTALL MICROMAMBA + BIOINFO ENV (20-THREAD i9) ==="
if [ ! -x ~/kawasaki/bin/micromamba ]; then
  curl -fSL -o /tmp/mm.tar.bz2 https://micro.mamba.pm/api/micromamba/linux-64/latest
  python3 -c 'import tarfile; tf=tarfile.open("/tmp/mm.tar.bz2","r:bz2"); m=tf.getmember("bin/micromamba"); m.name="micromamba"; tf.extract(m, "/home/dmin/kawasaki/bin")'
  chmod +x ~/kawasaki/bin/micromamba
  rm -f /tmp/mm.tar.bz2
fi
export MAMBA_ROOT_PREFIX=~/kawasaki/mamba
if [ ! -d "$MAMBA_ROOT_PREFIX/envs/kd" ]; then
  ~/kawasaki/bin/micromamba create -y -n kd -c conda-forge -c bioconda \
    minimap2 samtools fastp kraken2 megahit diamond aria2 sra-tools python=3.11 pandas scipy statsmodels
fi
export PATH="$MAMBA_ROOT_PREFIX/envs/kd/bin:$PATH"
echo "Tools ready:"
for t in minimap2 samtools fastp kraken2 megahit diamond aria2c fasterq-dump; do
  echo "  $t: $(which $t)"
done

echo "[$(date -u +%FT%TZ)] === 2. DOWNLOAD REFSEQ VIRAL + PALMDB DARK-MATTER RDRP + SUPERANTIGENS ==="
cd ~/kawasaki/ref
if [ ! -f viral_refseq.faa ]; then
  aria2c -x 8 -s 8 -o viral.1.protein.faa.gz https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.protein.faa.gz
  gzip -dc viral.1.protein.faa.gz > viral_refseq.faa
  rm -f viral.1.protein.faa.gz
fi

# PalmDB global RNA virus RdRp palmprints (~296k divergent RNA viruses from Edgar/Serratus Nature 2022!)
if [ ! -f palmdb_rdrp.faa ]; then
  curl -fSL --max-time 60 -o palmdb_rdrp.faa \
    "https://raw.githubusercontent.com/rcedgar/palmdb/main/2021-03-14/uniques.fa" || \
  curl -fSL --max-time 60 -o palmdb_rdrp.faa \
    "https://raw.githubusercontent.com/rcedgar/palmdb/main/2021-03-02/uniques.fa" || true
fi

# Build combined DIAMOND DB (RefSeq Viral + PalmDB Dark-Matter RdRp)
if [ ! -f viral_and_palmdb.dmnd ]; then
  if [ -s palmdb_rdrp.faa ] && head -n 1 palmdb_rdrp.faa | grep -q "^>"; then
    awk '/^>/{print ">PALMDB_" substr($0,2); next}{print}' palmdb_rdrp.faa > palmdb_prefixed.faa
    cat viral_refseq.faa palmdb_prefixed.faa > combined_viral.faa
    echo "Combined RefSeq Viral + PalmDB RdRp: $(grep -c '^>' combined_viral.faa) proteins"
  else
    cp viral_refseq.faa combined_viral.faa
    echo "RefSeq Viral only: $(grep -c '^>' combined_viral.faa) proteins"
  fi
  diamond makedb --in combined_viral.faa -d viral_and_palmdb
fi

# Reviewed bacterial superantigens (Staph/Strep/Yersinia) protein + nucleotide DB
if [ ! -f bacterial_superantigens.faa ]; then
  curl -fSL --max-time 30 -o bacterial_superantigens.faa \
    "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=(superantigen+OR+enterotoxin+OR+exotoxin+OR+%22toxic+shock+syndrome+toxin%22)+AND+(taxonomy_id:1279+OR+taxonomy_id:1301+OR+taxonomy_id:632)+AND+reviewed:true"
  diamond makedb --in bacterial_superantigens.faa -d superantigens
fi

echo "[$(date -u +%FT%TZ)] === 3. BUILD 3-PART GRCh38 INDEX (LOW-RAM FAST HOST DEPLETION) ==="
if [ ! -f grch38_parts/part3.sr.mmi ]; then
  if [ ! -f GRCh38.primary_assembly.genome.fa ]; then
    aria2c -x 16 -s 16 -k 4M -o GRCh38.fa.gz \
      https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz
    gzip -dc GRCh38.fa.gz > GRCh38.primary_assembly.genome.fa
    rm -f GRCh38.fa.gz
  fi
  python3 - <<'PY'
from pathlib import Path
src = Path("/home/dmin/kawasaki/ref/GRCh38.primary_assembly.genome.fa")
out_dir = Path("/home/dmin/kawasaki/ref/grch38_parts")
# Stream split into 3 balanced files
fhs = [open(out_dir / f"part{i}.fa", "w") for i in (1, 2, 3)]
sizes = [0, 0, 0]
cur_i = 0
with src.open() as f:
    for line in f:
        if line.startswith(">"):
            cur_i = sizes.index(min(sizes))
        fhs[cur_i].write(line)
        if not line.startswith(">"):
            sizes[cur_i] += len(line) - 1
for fh in fhs: fh.close()
print("Split GRCh38 sizes:", sizes)
PY
  for i in 1 2 3; do
    minimap2 -x sr -t 16 -d "grch38_parts/part${i}.sr.mmi" "grch38_parts/part${i}.fa"
    rm -f "grch38_parts/part${i}.fa"
  done
  rm -f GRCh38.primary_assembly.genome.fa
fi

echo "[$(date -u +%FT%TZ)] === 4. DOWNLOAD KRAKEN2 PLUSPF-8 ==="
if [ ! -f kraken_pluspf8/hash.k2d ]; then
  aria2c -x 16 -s 16 -k 4M -o k2.tar.gz \
    https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_08gb_20250402.tar.gz
  tar -xzf k2.tar.gz -C kraken_pluspf8
  rm -f k2.tar.gz
fi

echo "[$(date -u +%FT%TZ)] === DUDU SETUP COMPLETE! ==="
