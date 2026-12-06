#!/usr/bin/env Rscript
# =============================================================================
# full_data_count.R -- count diagnostics of the full-data SizeBART fit of log beta-2 microglobulin (Appendix E):
# four chains with dispersed starts (1 and 34 stumps; 100 and 200 trees drawn from the prior), standard schedule
# and 5x that length (as study 07 of the simulations), M.max 200, (a, b) = (1, 5), SizeBART default model and sampler.
# Reports, per length: posterior mean count, its 5% / 95% quantiles, the empty-ensemble probability, rank-normalized
# split-Rhat and bulk / tail ESS of M_eff and sigma, and the per-chain means.  Local machine only; aggregates only.
# Run from SizeBART-continuous-outcome/application:  SIZEBART_APP_DATA=real Rscript diagnostics/full_data_count.R
# Output: results/real/verification/full_data_count.rds and .txt
# =============================================================================
source("config.R")
suppressPackageStartupMessages({ library(SizeBART); library(parallel); library(posterior) })
stopifnot(app_mode == "real", packageVersion("SizeBART") >= "0.0.0")
d <- load_analysis_data(); d <- d[!is.na(d$log_b2m), ]
X <- design_matrix(d); y <- d$log_b2m
out_dir <- file.path(results_dir, "verification"); dir.create(out_dir, showWarnings = FALSE)
starts <- list(list(init = "stumps", M.init = 1L), list(init = "stumps", M.init = 34L),
               list(init = "prior", M.init = 100L), list(init = "prior", M.init = 200L))
lengths <- list(standard = list(n.burn = 1000L, n.iter = 1000L, thin = 5L), long = list(n.burn = 5000L, n.iter = 1000L, thin = 25L))
cores <- as.integer(Sys.getenv("SIZEBART_APP_CORES", "1"))
diag1 <- function(x) if (length(unique(as.vector(x))) < 2) c(rhat = NA, ess_bulk = NA, ess_tail = NA) else
  c(rhat = rhat(x), ess_bulk = ess_bulk(x), ess_tail = ess_tail(x))
res <- lapply(names(lengths), function(L) {
  sc <- lengths[[L]]
  ch <- mclapply(seq_along(starts), function(k) {
    f <- SizeBART(X, y, M.max = ts_prior$M.max, a.theta = ts_prior$a.theta, b.theta = ts_prior$b.theta,
                n.burn = sc$n.burn, n.iter = sc$n.iter, thin = sc$thin, verbose = FALSE, seed = 20261029L + 100L * k,
                store.train = FALSE, store.w = FALSE, control = SizeBART_control(init = starts[[k]]$init, M.init = starts[[k]]$M.init))
    list(M = as.integer(f$M_eff_samples), sigma = sqrt(f$sigma2_samples), wall = f$time) }, mc.cores = cores)
  Mm <- sapply(ch, `[[`, "M"); Sm <- sapply(ch, `[[`, "sigma")
  list(length = L,
       pooled = c(mean = mean(Mm), q05 = quantile(Mm, 0.05, type = 1, names = FALSE), q95 = quantile(Mm, 0.95, type = 1, names = FALSE),
                  P_empty = mean(Mm == 0), setNames(diag1(Mm), paste0("M_", c("rhat", "ess_bulk", "ess_tail"))),
                  setNames(diag1(Sm), paste0("sigma_", c("rhat", "ess_bulk", "ess_tail")))),
       chains = data.frame(start = sapply(starts, function(s) paste(s$init, s$M.init)), M_mean = colMeans(Mm),
                           P_empty = colMeans(Mm == 0), M_q95 = apply(Mm, 2, quantile, 0.95, type = 1), wall = sapply(ch, `[[`, "wall")))
})
saveRDS(res, file.path(out_dir, "full_data_count.rds"))
sink(file.path(out_dir, "full_data_count.txt"))
cat("full_data_count.R  ", format(Sys.time()), " SizeBART", as.character(packageVersion("SizeBART")), " n =", nrow(X), "\n\n")
for (r in res) { cat("==", r$length, "==\n"); print(round(r$pooled, 3)); print(r$chains, digits = 3, row.names = FALSE); cat("\n") }
sink()
cat(readLines(file.path(out_dir, "full_data_count.txt")), sep = "\n")
