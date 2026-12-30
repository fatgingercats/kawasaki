#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p outputs/host06
.venv/bin/python src/host06_regions.py >outputs/host06/regions.log &
pid=$!
.venv/bin/python src/host06_donor.py >outputs/host06/donor.log
wait "$pid"
.venv/bin/python src/host06_paths.py >outputs/host06/paths.log &
pid=$!
.venv/bin/python src/host06_pair.py >outputs/host06/pair.log
wait "$pid"
.venv/bin/python src/host06_within.py >outputs/host06/within.log
.venv/bin/python src/host06_chart.py
