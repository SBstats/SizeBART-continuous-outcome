#!/bin/bash
#==============================================================================
# Motivating example: tasks 1-200 n = 1000, 201-400 n = 3000; BART with 5-500 trees and SizeBART on one data set (a few minutes per task).
# Submit from simulations/:  bash slurm/submit_all.sh motivating      (or: bash slurm/submit_all.sh all)
#==============================================================================
#SBATCH --job-name=ts_motiv
# Set the account and QOS of your SLURM allocation before submitting.
#SBATCH --account=<your_account>
#SBATCH --qos=<your_qos>
#SBATCH --array=1-400
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=06:00:00
# Optional e-mail notification: delete one leading '#' on the next two lines to enable.
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=<your_email>
#SBATCH --output=logs/motivating/%A_%a.out
#SBATCH --error=logs/motivating/%A_%a.err

set -uo pipefail
# sbatch exports the submitting shell's environment: never let a test setting leak into a production run
unset SIZEBART_QUICK_TEST SIZEBART_OUT_ROOT
cd "${SLURM_SUBMIT_DIR}" || { echo "cannot cd to ${SLURM_SUBMIT_DIR}" >&2; exit 1; }
[[ -f protocol.R && -d 01-motivating && -f slurm/check_env.R ]] || { echo "not in simulations/: $(pwd)" >&2; exit 1; }
source slurm/cluster_env.sh || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SIZEBART_CODE_VERSION="$(cat CODE_VERSION 2>/dev/null || echo unknown)"
t="${SLURM_ARRAY_TASK_ID}"
Rscript slurm/check_env.R || exit 1
echo "motivating | task ${t} | job ${SLURM_JOB_ID} | $(hostname) | code ${SIZEBART_CODE_VERSION} | start $(date)"
rc=0; Rscript 01-motivating/run_task.R "${t}" || rc=1
echo "motivating | task ${t} | end $(date) | exit ${rc}"; exit ${rc}
