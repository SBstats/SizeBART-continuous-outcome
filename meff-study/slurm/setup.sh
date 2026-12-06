#!/bin/bash
# One-time setup on a SLURM cluster for the count-mixing study. From meff-study/:   bash slurm/setup.sh
# Installs the CRAN dependencies (user library), builds ../SizeBART into the study library ./Rlib, checks the build
# and the code version. Run on a login / dev node before submitting, never while tasks are running.
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/cluster_env.sh
export R_LIBS="$(pwd)/Rlib"
Rscript slurm/install_packages.R
Rscript slurm/check_env.R
Rscript slurm/stamp_code.R check
Rscript slurm/check_seeds.R
echo "Setup done. Now run:  bash slurm/submit.sh"
