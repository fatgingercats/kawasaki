#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
.venv/bin/python src/host07_panel.py >outputs/host07/panel.log
.venv/bin/python src/host07_local.py >outputs/host07/local.log &
pid=$!
.venv/bin/python src/host07_sensitivity.py >outputs/host07/models.log
wait "$pid"
.venv/bin/python src/host07_full.py >outputs/host07/full.log
.venv/bin/python src/host07_adjust.py >outputs/host07/adjust.log
shasum -a 256 -c outputs/host07/SHA256SUMS
.venv/bin/python src/host07_jecs.py
.venv/bin/python src/host07_windows.py
.venv/bin/python src/host07_compare.py >outputs/host07/compare.log
