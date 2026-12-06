#!/bin/bash
#==============================================================================
# Infinite BART comparator: 400 tasks = 2 configurations x 4 Study 1 settings x replications 1-50, one fit per task
# (about 0.5 h at n = 1500 and 1.5-3 h at n = 5000 on one core).
# Submit from simulations/:  bash 08-infinite-bart/submit_ibart.sh
#==============================================================================
#SBATCH --job-name=ts_ibart
# Set the account and QOS of your SLURM allocation before submitting.
#SBATCH --account=<your_account>
#SBATCH --qos=<your_qos>
#SBATCH --array=1-400
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb
#SBATCH --time=12:00:00
# Optional e-mail notification: delete one leading '#' on the next two lines to enable.
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=<your_email>
#SBATCH --output=logs/infinite_bart/%A_%a.out
#SBATCH --error=logs/infinite_bart/%A_%a.err

set -uo pipefail
unset IBART_NBURN IBART_NPOST IBART_NTHIN IBART_OUT_ROOT IBART_SRC IBART_CONFIG SIZEBART_QUICK_TEST SIZEBART_OUT_ROOT
cd "${SLURM_SUBMIT_DIR}" || { echo "cannot cd to ${SLURM_SUBMIT_DIR}" >&2; exit 1; }
[[ -f protocol.R && -f 08-infinite-bart/run_task.R ]] || { echo "not in simulations/: $(pwd)" >&2; exit 1; }
source slurm/cluster_env.sh || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
t="${SLURM_ARRAY_TASK_ID}"
echo "infinite_bart | task ${t} | job ${SLURM_JOB_ID} | $(hostname) | start $(date)"
rc=0; Rscript 08-infinite-bart/run_task.R "${t}" || rc=1
echo "infinite_bart | task ${t} | end $(date) | exit ${rc}"; exit ${rc}
