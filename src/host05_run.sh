#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p outputs/host05
.venv/bin/python src/host05_joint.py >outputs/host05/joint.log
.venv/bin/python src/host05_shared.py >outputs/host05/shared.log
.venv/bin/python src/host05_transition.py >outputs/host05/transition.log
.venv/bin/python src/host05_strata.py >outputs/host05/strata.log
.venv/bin/python src/host05_counter.py >outputs/host05/counter.log
.venv/bin/python src/host05_early.py >outputs/host05/early.log
.venv/bin/python src/host05_gwas.py >outputs/host05/gwas.log
