#!/bin/bash
# Real-data application with the SizeBART 0.0.0 model (with intercept) and default sampler (local machine only; cohort data never leave it).
# Waits until the machine is idle (no other R process above 30% CPU, >= 85% idle over 5 s) so that wall times are
# those of an idle computer, then runs, one after another: the 20 x 5-fold CV (one core), the Appendix E checks (small-ensemble checks and full-data count diagnostics),
# the table and the figure.   SIZEBART_APP_DATA=real bash run_all.sh      (logs in logs/)
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
export R_LIBS="$(cd .. && pwd)/Rlib_SizeBART" SIZEBART_APP_CORES=1
[[ "${SIZEBART_APP_DATA:-}" == "real" ]] || { echo "set SIZEBART_APP_DATA=real" >&2; exit 1; }
foreign() { ps -Ao pid,%cpu,command | awk '$2 > 30 && /exec\/R|Rscript/ && !/02_cv_compare|verify_small_ensemble|full_data_count/' ; }
idle_pct() { top -l 2 -n 0 -s 5 | grep "CPU usage" | tail -1 | sed -E 's/.* ([0-9.]+)% idle.*/\1/'; }
until [ -z "$(foreign)" ] && [ "$(idle_pct | awk '{print ($1 >= 85)}')" = 1 ]; do sleep 30; done
echo "idle at $(date)" > logs/wait.log
Rscript 02_cv_compare.R > logs/cv.log 2>&1
Rscript diagnostics/verify_small_ensemble.R > logs/verify.log 2>&1
Rscript diagnostics/full_data_count.R > logs/count.log 2>&1
Rscript 03_app_cv_table.R > logs/table.log 2>&1
Rscript 04_app_figure.R > logs/figure.log 2>&1
echo "finished at $(date)" >> logs/wait.log
