#!/usr/bin/env bash
set -euo pipefail

export DEBIAN_FRONTEND=noninteractive
mkdir -p /work/ref/grch38_parts /work/out /work/tmp /work/logs
cd /work

echo "[$(date -u +%FT%TZ)] === 0. ADD 4GB SWAP SAFETY NET (FOR 8GB RAM INSTANCE) ==="
if [ ! -f /swapfile ] && [ "$(free -m | awk '/Mem:/{print $2}')" -lt 12000 ]; then
  sudo fallocate -l 4G /swapfile && sudo chmod 600 /swapfile && sudo mkswap /swapfile && sudo swapon /swapfile
fi

echo "[$(date -u +%FT%TZ)] === 1. APT INSTALL BIOINFO STACK ==="
sudo apt-get update -qq
sudo apt-get install -y -qq \
  minimap2 samtools fastp kraken2 megahit diamond-aligner \
  git g++ zlib1g-dev libbz2-dev liblzma-dev make curl wget pigz aria2 \
  python3-pandas python3-scipy python3-numpy

echo "[$(date -u +%FT%TZ)] === 2. INSTALL SRATOOLKIT & TRUST4 ==="
if [ ! -x /work/sratoolkit/bin/fasterq-dump ]; then
  curl -sL "https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-ubuntu64.tar.gz" -o /work/sratoolkit.tar.gz
  tar -xzf /work/sratoolkit.tar.gz -C /work
  ln -sfn /work/sratoolkit.*-ubuntu64 /work/sratoolkit
  rm -f /work/sratoolkit.tar.gz
fi

if [ ! -x /work/TRUST4/trust4 ]; then
  rm -rf /work/TRUST4
  git clone --depth 1 https://github.com/liulab-dfci/TRUST4.git /work/TRUST4
  make -C /work/TRUST4 -j "$(nproc)"
fi

echo "[$(date -u +%FT%TZ)] === 3. BUILD 3-PART ZERO-SWAP GRCh38 INDEX (~2.7GB EACH) ==="
if [ ! -f /work/ref/grch38_parts/part3.sr.mmi ]; then
  rm -f /work/ref/GRCh38.fa.gz /work/ref/grch38_parts/part*.fa /work/ref/grch38_parts/part*.sr.mmi
  aria2c -x 8 -s 8 --min-split-size=1M --file-allocation=none --max-tries=5 --summary-interval=0 \
    -d /work/ref -o GRCh38.fa.gz \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/GRCh38.primary_assembly.genome.fa.gz"
  python3 - <<'PY'
import gzip, pathlib, subprocess
pdir = pathlib.Path("/work/ref/grch38_parts")
outs = [open(pdir / f"part{i}.fa", "w") for i in (1, 2, 3)]
sizes = [0, 0, 0]
cur = 0
with gzip.open("/work/ref/GRCh38.fa.gz", "rt") as f:
    for line in f:
        if line.startswith(">"):
            cur = min(range(3), key=lambda i: sizes[i])
            outs[cur].write(line)
        else:
            outs[cur].write(line)
            sizes[cur] += len(line) - 1
for o in outs:
    o.close()
print("Partition bp:", [round(s/1e9, 3) for s in sizes])
for i in (1, 2, 3):
    pfa = pdir / f"part{i}.fa"
    pmmi = pdir / f"part{i}.sr.mmi"
    subprocess.run(["minimap2", "-x", "sr", "-t", "2", "-d", str(pmmi), str(pfa)], check=True)
    pfa.unlink()
    print(f"Built {pmmi.name}: {pmmi.stat().st_size/1e9:.2f} GB")
PY
  rm -f /work/ref/GRCh38.fa.gz
fi

echo "[$(date -u +%FT%TZ)] === 4. DOWNLOAD KRAKEN2 PlusPF-8 (SAME AWS US-EAST-1 S3!) ==="
if [ ! -f /work/ref/kraken_pluspf8/hash.k2d ]; then
  mkdir -p /work/ref/kraken_pluspf8
  rm -f /work/ref/k2_pluspf8.tar.gz
  curl -fL --retry 5 "https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_08gb_20250402.tar.gz" -o /work/ref/k2_pluspf8.tar.gz
  tar -xzf /work/ref/k2_pluspf8.tar.gz -C /work/ref/kraken_pluspf8
  rm -f /work/ref/k2_pluspf8.tar.gz
fi

echo "[$(date -u +%FT%TZ)] === 5. DOWNLOAD NCBI REFSEQ VIRAL PROTEOME FOR DIAMOND RdRp ==="
if [ ! -f /work/ref/viral_refseq.dmnd ]; then
  curl -fL --retry 5 "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.protein.faa.gz" -o /work/ref/viral.1.faa.gz
  curl -fL --retry 5 "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.2.protein.faa.gz" -o /work/ref/viral.2.faa.gz || true
  zcat /work/ref/viral.*.faa.gz > /work/ref/viral_all.faa
  diamond makedb --in /work/ref/viral_all.faa -d /work/ref/viral_refseq --threads "$(nproc)"
  rm -f /work/ref/viral.*.faa.gz /work/ref/viral_all.faa
fi

echo "[$(date -u +%FT%TZ)] === SETUP COMPLETE ==="
df -h /work
ls -lh /work/ref/grch38_parts/ /work/ref/kraken_pluspf8/hash.k2d /work/ref/viral_refseq.dmnd /work/TRUST4/trust4 /work/sratoolkit/bin/fasterq-dump
