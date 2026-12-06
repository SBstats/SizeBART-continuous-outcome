#!/usr/bin/env Rscript
# Which tasks of the count-mixing study are done? From meff-study/:   Rscript slurm/check_progress.R
# Prints the missing task numbers in the form that slurm/submit.sh accepts.
sys.source("protocol.R", envir = globalenv())
done <- vapply(seq_len(PROTOCOL$n_tasks), function(t) {
  tc <- task_cell(t); file.exists(file.path("output", cell_name(tc$cell), sprintf("r%02d.rds", tc$r))) }, TRUE)
cat(sprintf("%d of %d tasks done\n", sum(done), length(done)))
for (ci in seq_len(nrow(PROTOCOL$cells))) {
  ix <- (ci - 1L) * PROTOCOL$reps + seq_len(PROTOCOL$reps)
  cat(sprintf("  %-24s %2d / %d\n", cell_name(PROTOCOL$cells[ci, ]), sum(done[ix]), PROTOCOL$reps))
}
if (any(!done)) cat("missing tasks:", paste(which(!done), collapse = ","), "\n")
