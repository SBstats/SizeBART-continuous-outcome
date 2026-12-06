#!/bin/bash
# One-time setup on a SLURM cluster (installs dbarts etc. and builds ../SizeBART). From simulations/:  bash slurm/setup.sh
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/cluster_env.sh
Rscript slurm/install_packages.R
Rscript slurm/check_env.R
Rscript slurm/check_seeds.R
Rscript 07-convergence/check_seeds_07.R
Rscript slurm/stamp_code.R check
echo "Setup done. Now run:  bash slurm/submit_all.sh all"
