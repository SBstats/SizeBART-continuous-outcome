#!/usr/bin/env Rscript
# Seeds of study 07 (run from simulations/): distinct, and not shared with studies 01, 02, 04, 05 (slurm/check_seeds.R).
source("slurm/check_seeds.R")                    # defines v (seeds of 01, 02, 04, 05) and stops if they are not distinct
sys.source("07-convergence/protocol_07.R", envir = globalenv())
key_seeds <- function(stream, reps) unlist(lapply(seq_len(nrow(PROTOCOL_07$cells)), function(i) { cc <- PROTOCOL_07$cells[i, ]
  unlist(lapply(seq_len(reps), function(r) {
    key <- c(cc$signal, cc$n, paste0("s", cc$sigma), r)
    vapply(c("data", "test"), function(z) hash_seed("v5", stream, z, key), 0L) })) }))
s07 <- key_seeds("convergence", PROTOCOL_07$reps)
if (anyDuplicated(s07)) stop("[check_seeds_07] duplicated seeds within study 07", call. = FALSE)
if (length(intersect(s07, v))) stop("[check_seeds_07] seeds shared with the other studies", call. = FALSE)
cat(sprintf("[check_seeds_07] OK: %d seeds, distinct, none shared with the other studies\n", length(s07)))
