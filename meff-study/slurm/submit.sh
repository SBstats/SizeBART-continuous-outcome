#!/bin/bash
# Submit the count-mixing study (60 array tasks, no throttle). From meff-study/:   bash slurm/submit.sh
#   bash slurm/submit.sh 5,17,42     resubmit only the listed tasks (e.g. after a failure)
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/cluster_env.sh
export R_LIBS="$(pwd)/Rlib"
Rscript slurm/check_env.R
Rscript slurm/stamp_code.R check
mkdir -p logs output
if [[ $# -ge 1 ]]; then sbatch --array="$1" slurm/meff.sbatch; else sbatch slurm/meff.sbatch; fi
echo "Monitor with:  squeue -u \$USER   and   Rscript slurm/check_progress.R"
