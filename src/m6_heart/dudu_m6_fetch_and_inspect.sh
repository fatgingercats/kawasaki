#!/usr/bin/env bash
set -euo pipefail
export MAMBA_ROOT_PREFIX=/home/dmin/kawasaki/mamba
export PATH=/home/dmin/kawasaki/mamba/envs/kd/bin:$PATH

mkdir -p /home/dmin/kawasaki/m6_heart
cd /home/dmin/kawasaki/m6_heart

echo "[$(date -u +%FT%TZ)] === 1. INSTALL H5PY + ANNDATA IN KD ENV ==="
if ! python -c "import h5py, anndata" 2>/dev/null; then
  /home/dmin/kawasaki/bin/micromamba install -y -n kd -c conda-forge h5py anndata
fi

echo "[$(date -u +%FT%TZ)] === 2. DOWNLOAD 5 HUMAN INFANT/PEDIATRIC/CORONARY/VALVE HEART H5ADs ==="
aria2c -x 16 -s 16 -k 4M --file-allocation=none -c -o hill2022_infant_heart.h5ad https://datasets.cellxgene.cziscience.com/beb6ae0c-c47b-4a8d-9f8d-39a43f5853bd.h5ad
aria2c -x 16 -s 16 -k 4M --file-allocation=none -c -o sim2021_maturation_heart.h5ad https://datasets.cellxgene.cziscience.com/59c9aa5c-ee73-4252-b149-5cb011f924b1.h5ad
aria2c -x 16 -s 16 -k 4M --file-allocation=none -c -o integrated_fetal_adult_heart.h5ad https://datasets.cellxgene.cziscience.com/85f6cdae-10c2-4c97-8a95-cf03f87ecd2e.h5ad
aria2c -x 16 -s 16 -k 4M --file-allocation=none -c -o valve_oft_heart.h5ad https://datasets.cellxgene.cziscience.com/9cb5a0e2-1c02-400b-8ffe-9a69d9b26a35.h5ad
aria2c -x 16 -s 16 -k 4M --file-allocation=none -c -o spatial_rca.h5ad https://datasets.cellxgene.cziscience.com/07b8dad0-0d94-4028-97d1-1b88a6162768.h5ad
ls -lh /home/dmin/kawasaki/m6_heart/

echo "[$(date -u +%FT%TZ)] === 3. INSPECT EXACT DONOR x AGE x DISEASE x CELL_TYPE METADATA ==="
python - <<'PY'
import anndata as ad
import pandas as pd
from pathlib import Path

for fn in ["hill2022_infant_heart.h5ad", "sim2021_maturation_heart.h5ad", "integrated_fetal_adult_heart.h5ad", "valve_oft_heart.h5ad", "spatial_rca.h5ad"]:
    p = Path("/home/dmin/kawasaki/m6_heart") / fn
    a = ad.read_h5ad(p, backed="r")
    obs = a.obs
    print(f"\n================ {fn}: shape={a.shape} ================")
    print("  obs cols:", list(obs.columns))
    print("  var cols:", list(a.var.columns)[:8])
    for col in ["donor_id", "development_stage", "disease", "tissue", "cell_type"]:
        if col in obs.columns:
            vc = obs[col].value_counts()
            print(f"  {col} ({len(vc)}): {dict(list(vc.items())[:12])}")
    # Print donor x age x disease table!
    dcols = [c for c in ["donor_id", "development_stage", "disease", "sex", "tissue"] if c in obs.columns]
    if "donor_id" in dcols:
        dt = obs[dcols].drop_duplicates()
        print(f"  Donors ({len(dt)}):")
        print(dt.head(25).to_string(index=False))
    # Also check sub-celltype columns!
    for subc in [c for c in obs.columns if any(w in c.lower() for w in ["sub", "cluster", "annot", "cell_state", "lineage", "author"])][:3]:
        print(f"  {subc}: {dict(list(obs[subc].value_counts().items())[:15])}")
    a.file.close()
PY
echo "[$(date -u +%FT%TZ)] === M6 FETCH & INSPECT COMPLETE ==="
