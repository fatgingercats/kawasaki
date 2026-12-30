#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p outputs/host09
.venv/bin/python src/host09_scan.py >outputs/host09/scan.log
.venv/bin/python src/host09_shared.py >outputs/host09/shared.log
.venv/bin/python src/host09_geo.py >outputs/host09/geo.log
.venv/bin/python src/host09_family.py >outputs/host09/family.log
