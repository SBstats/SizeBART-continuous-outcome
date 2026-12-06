#!/bin/bash
# Submit the infinite BART comparator (400 tasks, whole array). From simulations/:  bash 08-infinite-bart/submit_ibart.sh
# Resubmitting is safe: a task whose result file exists exits at once.
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/cluster_env.sh
[[ -d 08-infinite-bart/ibart_src/.git ]] || { echo "run 'bash 08-infinite-bart/setup_ibart.sh' first" >&2; exit 1; }
if [[ -n "$(squeue -u "$USER" -h -n ts_ibart -o %i 2>/dev/null)" ]]; then echo "ts_ibart is still queued or running" >&2; exit 1; fi
mkdir -p logs/infinite_bart
sbatch 08-infinite-bart/infinite_bart.sbatch
