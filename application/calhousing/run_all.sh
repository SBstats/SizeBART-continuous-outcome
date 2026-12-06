#!/bin/bash
# Second application (California housing): 20 x 5-fold CV of SizeBART (SizeBART 0.0.0 defaults), BART-200, BART-50
# (dbarts) and linear regression, then the table and the figure. Uses the shared scripts in ../ with this folder's
# config.R. Waits until the machine is idle (no other R process above 30% CPU, >= 85% idle over 5 s) so that wall
# times are those of an idle computer, and runs everything on one core.   bash run_all.sh      (logs in logs/)
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
export R_LIBS="$(cd ../.. && pwd)/Rlib_SizeBART" SIZEBART_APP_CORES=1
[[ -f data/calhousing_analysis_data.rds ]] || Rscript 00_prepare_data.R > logs/prepare.log 2>&1
foreign() { ps -Ao pid,%cpu,command | awk '$2 > 30 && /exec\/R|Rscript/ && !/02_cv_compare/' ; }
idle_pct() { top -l 2 -n 0 -s 5 | grep "CPU usage" | tail -1 | sed -E 's/.* ([0-9.]+)% idle.*/\1/'; }
until [ -z "$(foreign)" ] && [ "$(idle_pct | awk '{print ($1 >= 85)}')" = 1 ]; do sleep 30; done
echo "idle at $(date)" > logs/wait.log
Rscript ../02_cv_compare.R > logs/cv.log 2>&1
Rscript ../03_app_cv_table.R > logs/table.log 2>&1
Rscript ../04_app_figure.R > logs/figure.log 2>&1
echo "finished at $(date)" >> logs/wait.log
