#!/bin/bash
#==============================================================================
# Submit the simulation studies on the cluster (SLURM). Run from simulations/ after the
# one-time setup (bash slurm/setup.sh). Every array is submitted whole, with no %N throttle.
#   bash slurm/submit_all.sh all            # the five studies below (1580 tasks)
#   bash slurm/submit_all.sh motivating     # 400 tasks
#   bash slurm/submit_all.sh prediction     # 400 tasks
#   bash slurm/submit_all.sh sensitivity    # 500 tasks
#   bash slurm/submit_all.sh scaling        # 240 tasks
#   bash slurm/submit_all.sh convergence    # 40 tasks
# A study whose job is still queued or running is not submitted again (two tasks would write the same files).
#==============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/cluster_env.sh
[[ $# -gt 0 ]] || { sed -n '2,13p' "$0"; exit 1; }
Rscript slurm/check_env.R || { echo "check_env failed: run 'bash slurm/setup.sh' first." >&2; exit 1; }
Rscript slurm/stamp_code.R check || { echo "CODE_VERSION does not match the code: run 'Rscript slurm/stamp_code.R' and re-upload." >&2; exit 1; }
ALL=(motivating prediction sensitivity scaling convergence)
items=()
for a in "$@"; do
  case "$a" in
    all) items+=("${ALL[@]}") ;;
    motivating|prediction|sensitivity|scaling|convergence) items+=("$a") ;;
    *) echo "unknown study '$a' (all, ${ALL[*]})" >&2; exit 1 ;;
  esac
done
jobname() { grep -m1 '^#SBATCH --job-name=' "slurm/$1.sbatch" | sed 's/.*=//'; }
for it in "${items[@]}"; do
  jn=$(jobname "$it")
  if [[ -n "$(squeue -u "$USER" -h -n "$jn" -o %i 2>/dev/null)" ]]; then
    echo "Job $jn ($it) is still queued or running; not submitting it (squeue -u $USER -n $jn)." >&2; exit 1
  fi
done
for it in "${items[@]}"; do mkdir -p "logs/$it"; sbatch "slurm/$it.sbatch"; done
squeue -u "$USER" -h -o "%.18i %.12j %.8T %.10M" | head -20
