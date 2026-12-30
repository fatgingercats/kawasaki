#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p outputs/host12
.venv/bin/python src/host12.py >outputs/host12/log
for f in audit paths wall; do
  .venv/bin/python src/host12_$f.py >outputs/host12/$f.log
done
.venv/bin/python -m pytest -q >outputs/host12/tests.log
