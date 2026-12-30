#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0
mkdir -p outputs/host04
if [ "$#" = 0 ]; then
 for pair in 'national history' 'joint ancestry' 'contrast geo' 'long wall' 'exposure specific' 'cluster stability' 'blood external' 'follow rep' 'overlap clinical' 'development plasma' 'boot interaction' 'predict panelcv' 'inventory ivig'; do
  bash "$0" $pair
 done
 exit 0
fi
if [ "$#" -gt 2 ]; then echo "最多同时运行两项" >&2; exit 2; fi
jobsids=""
for task in "$@"; do
 .venv/bin/python "src/host04_$task.py" >"outputs/host04/$task.log" &
 jobsids="$jobsids $!"
done
rc=0
for pid in $jobsids; do wait "$pid" || rc=1; done
exit "$rc"
