#!/bin/bash
#==============================================================================
# Count-mixing study (meff-study): one (cell, data set) per task, one core.
# Tasks 1-20 Friedman, 21-40 piecewise, 41-60 additive (protocol.R). No array throttle.
# Submit from meff-study/:  bash slurm/submit.sh
#==============================================================================
#SBATCH --job-name=ts_meff
# Set the account and QOS of your SLURM allocation before submitting.
#SBATCH --account=<your_account>
#SBATCH --qos=<your_qos>
#SBATCH --array=1-60
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6gb
#SBATCH --time=06:00:00
# Optional e-mail notification: delete one leading '#' on the next two lines to enable.
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=<your_email>
#SBATCH --output=logs/%A_%a.out
#SBATCH --error=logs/%A_%a.err

set -uo pipefail
unset MEFF_QUICK MEFF_OUT_ROOT
cd "${SLURM_SUBMIT_DIR}" || { echo "cannot cd to ${SLURM_SUBMIT_DIR}" >&2; exit 1; }
[[ -f protocol.R && -f run_task.R && -f slurm/check_env.R ]] || { echo "not in meff-study/: $(pwd)" >&2; exit 1; }
source slurm/cluster_env.sh || exit 1
export R_LIBS="$(pwd)/Rlib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MEFF_CODE_VERSION="$(cat CODE_VERSION 2>/dev/null || echo unknown)"
t="${SLURM_ARRAY_TASK_ID}"
Rscript slurm/check_env.R || exit 1
echo "meff | task ${t} | job ${SLURM_JOB_ID} | $(hostname) | code ${MEFF_CODE_VERSION} | start $(date)"
rc=0; Rscript run_task.R "${t}" || rc=1
echo "meff | task ${t} | end $(date) | exit ${rc}"; exit ${rc}
