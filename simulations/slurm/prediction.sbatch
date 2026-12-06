#!/bin/bash
#==============================================================================
# Prediction: tasks 1-200 one Friedman replication over 6 settings (with CV-Fix for r <= 50 and the equal-time arm for r <= 50), 201-400 one contrasting replication over 12 settings (roughly 0.5-3 h per task).
# Submit from simulations/:  bash slurm/submit_all.sh prediction      (or: bash slurm/submit_all.sh all)
#==============================================================================
#SBATCH --job-name=ts_pred
# Set the account and QOS of your SLURM allocation before submitting.
#SBATCH --account=<your_account>
#SBATCH --qos=<your_qos>
#SBATCH --array=1-400
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=24:00:00
# Optional e-mail notification: delete one leading '#' on the next two lines to enable.
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=<your_email>
#SBATCH --output=logs/prediction/%A_%a.out
#SBATCH --error=logs/prediction/%A_%a.err

set -uo pipefail
# sbatch exports the submitting shell's environment: never let a test setting leak into a production run
unset SIZEBART_QUICK_TEST SIZEBART_OUT_ROOT
cd "${SLURM_SUBMIT_DIR}" || { echo "cannot cd to ${SLURM_SUBMIT_DIR}" >&2; exit 1; }
[[ -f protocol.R && -d 02-prediction && -f slurm/check_env.R ]] || { echo "not in simulations/: $(pwd)" >&2; exit 1; }
source slurm/cluster_env.sh || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SIZEBART_CODE_VERSION="$(cat CODE_VERSION 2>/dev/null || echo unknown)"
t="${SLURM_ARRAY_TASK_ID}"
Rscript slurm/check_env.R || exit 1
echo "prediction | task ${t} | job ${SLURM_JOB_ID} | $(hostname) | code ${SIZEBART_CODE_VERSION} | start $(date)"
rc=0; Rscript 02-prediction/run_task.R "${t}" || rc=1
echo "prediction | task ${t} | end $(date) | exit ${rc}"; exit ${rc}
