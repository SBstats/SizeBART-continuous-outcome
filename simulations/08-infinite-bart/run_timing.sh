#!/bin/bash
# Local timing study (see timing_fit.R): 12 fits, one after another, each in a fresh R process, one core.
#   From simulations/:  nohup caffeinate -i bash 08-infinite-bart/run_timing.sh > logs/infinite_bart_timing.log 2>&1 &
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in 1 2 3 4; do
  for m in TS IBART_paper IBART_cal; do
    Rscript 08-infinite-bart/timing_fit.R "$s" "$m" || echo "FAILED: setting $s $m"
  done
done
echo "=== all timing fits done $(date) ==="
