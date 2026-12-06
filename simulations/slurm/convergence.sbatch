#!/bin/bash
#==============================================================================
# Study 07, convergence check: one (cell, replication) x 4 dispersed chains x 3 lengths (1x, 5x, 20x), one core.
# Submit from simulations/:  bash slurm/submit_all.sh convergence      (or: bash slurm/submit_all.sh all)
#==============================================================================
#SBATCH --job-name=ts_conv
# Set the account and QOS of your SLURM allocation before submitting.
#SBATCH --account=<your_account>
#SBATCH --qos=<your_qos>
#SBATCH --array=1-40
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=04:00:00
# Optional e-mail notification: delete one leading '#' on the next two lines to enable.
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=<your_email>
#SBATCH --output=logs/convergence/%A_%a.out
#SBATCH --error=logs/convergence/%A_%a.err

set -uo pipefail
unset SIZEBART_QUICK_TEST SIZEBART_OUT_ROOT
cd "${SLURM_SUBMIT_DIR}" || { echo "cannot cd to ${SLURM_SUBMIT_DIR}" >&2; exit 1; }
[[ -f protocol.R && -d 07-convergence && -f slurm/check_env.R ]] || { echo "not in simulations/: $(pwd)" >&2; exit 1; }
source slurm/cluster_env.sh || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SIZEBART_CODE_VERSION="$(cat CODE_VERSION 2>/dev/null || echo unknown)"
t="${SLURM_ARRAY_TASK_ID}"
Rscript slurm/check_env.R || exit 1
echo "convergence | task ${t} | job ${SLURM_JOB_ID} | $(hostname) | code ${SIZEBART_CODE_VERSION} | start $(date)"
rc=0; Rscript 07-convergence/run_task.R "${t}" || rc=1
echo "convergence | task ${t} | end $(date) | exit ${rc}"; exit ${rc}
