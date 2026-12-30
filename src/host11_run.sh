#!/bin/bash
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p outputs/host11
.venv/bin/python src/host11.py >outputs/host11/run.log
.venv/bin/python src/host11_joint.py >outputs/host11/joint.log
.venv/bin/python src/host11_sensitivity.py >outputs/host11/sensitivity.log
.venv/bin/python -m pytest -q >outputs/host11/tests.log
