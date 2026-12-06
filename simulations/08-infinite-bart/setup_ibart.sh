#!/bin/bash
# One-time setup on a SLURM cluster for the infinite BART comparator. From simulations/:  bash 08-infinite-bart/setup_ibart.sh
# Clones the authors' code at the pinned commit into 08-infinite-bart/ibart_src/ and checks that R can compile their
# Rcpp kernel. Needs no SizeBART and no dbarts.
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/cluster_env.sh
COMMIT=$(Rscript -e 'sys.source("08-infinite-bart/protocol_08.R", envir = globalenv()); cat(IBART$commit)')
REPO=$(Rscript -e 'sys.source("08-infinite-bart/protocol_08.R", envir = globalenv()); cat(IBART$repo)')
DEST=08-infinite-bart/ibart_src
if [[ ! -d "$DEST/.git" ]]; then git clone "$REPO" "$DEST"; fi
git -C "$DEST" fetch --quiet origin
git -C "$DEST" checkout --quiet "$COMMIT"
echo "ibart_src at $(git -C "$DEST" rev-parse HEAD)"
Rscript -e 'if (!requireNamespace("Rcpp", quietly = TRUE)) install.packages("Rcpp", repos = "https://cloud.r-project.org"); if (!requireNamespace("coda", quietly = TRUE)) install.packages("coda", repos = "https://cloud.r-project.org")'
Rscript -e 'setwd("08-infinite-bart/ibart_src"); suppressMessages(source("myBART-IBP.R")); cat("Rcpp kernel compiled:", exists(".ibp_row_kernel_cpp", mode = "function"), "\n")'
echo "Setup done. Now run:  bash 08-infinite-bart/submit_ibart.sh"
