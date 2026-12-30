#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p outputs/host03
for task in "$@"; do
 .venv/bin/python "src/host03_$task.py" >"outputs/host03/$task.log" &
 jobsids="${jobsids:-} $!"
done
rc=0
for pid in $jobsids; do wait "$pid" || rc=1; done
exit "$rc"
