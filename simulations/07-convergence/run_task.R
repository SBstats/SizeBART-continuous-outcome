#!/usr/bin/env Rscript
# =============================================================================
# 07 Convergence check (Appendix C, "Convergence check"). One (cell, replication) per task:
# 4 chains with dispersed starts x 3 lengths (1x, 5x, 20x the standard schedule), single core.
# Cells and design: 07-convergence/protocol_07.R. Summaries only (no draws) are saved.
#   Rscript 07-convergence/run_task.R <task>    task in 1..80 = (cell, replication)
# Output: output/convergence/<cell>/r<rrr>.rds
# =============================================================================
source((function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]
  file.path(dirname(normalizePath(sub("^--file=", "", f))), "..", "R", "common.R") })())
enter_sims_dir(); load_common()
for (s in c("07-convergence/protocol_07.R", "07-convergence/conv_common.R")) sys.source(s, envir = globalenv())
if (!requireNamespace("posterior", quietly = TRUE)) stop("package 'posterior' is missing: run Rscript slurm/install_packages.R (or bash slurm/setup.sh)", call. = FALSE)
P <- PROTOCOL_07; C <- P$cells
task <- as.integer(commandArgs(TRUE)[1]); if (is.na(task) || task < 1 || task > nrow(C) * P$reps) stop("task must be in 1..", nrow(C) * P$reps, call. = FALSE)
ci <- (task - 1L) %/% P$reps + 1L; r <- (task - 1L) %% P$reps + 1L; cc <- C[ci, ]
cell <- conv_cell_name(cc)
f <- file.path(out_root(), "convergence", cell, sprintf("r%03d.rds", r)); tag <- list(study = "convergence", protocol = P$version, quick = is_quick())
if (done_file(f, tag)) { cat("already done:", f, "\n"); quit(save = "no") }
if (is_quick()) P$lengths <- lapply(P$lengths, function(L) list(n.burn = 40L, n.iter = 40L, thin = 1L))
PROTOCOL_07 <- P
cat(sprintf("=== convergence | %s | replication %d | %s ===\n", cell, r, format(Sys.time())))
code_md5 <- tools::md5sum(c("07-convergence/protocol_07.R", "07-convergence/conv_common.R", "07-convergence/run_task.R"))
res <- conv_run(cc, r, stream = "convergence", cores = 1L)
save_result_atomic(c(res, list(tag = tag, code_md5 = code_md5, posterior = as.character(packageVersion("posterior")),
                               meta = run_meta(study = "convergence"))), f)
cat(sprintf("=== task %d complete | %s ===\n", task, format(Sys.time())))
