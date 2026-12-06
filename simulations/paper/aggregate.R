#!/usr/bin/env Rscript
# =============================================================================
# Aggregate the result files of the studies (01, 02, 04, 05, 07) into tidy summaries (run locally, from simulations/, after the
# cluster output/ is merged into the local one):   Rscript paper/aggregate.R
# Writes output/summaries/<study>.rds. Stops on quick-test files (unless SIZEBART_QUICK_TEST is set, in which case it
# reads and writes under tmp/quicktest_output/).
# =============================================================================
source("R/common.R"); source("R/dgp.R"); source("protocol.R")
root <- out_root(); sdir <- file.path(root, "summaries"); dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) { x <- readRDS(f); if (!identical(x$tag$protocol, PROTOCOL$version) || !identical(x$tag$quick, is_quick()))
  stop(f, ": result of another protocol or of quick mode", call. = FALSE); x }
files <- function(...) list.files(file.path(root, ...), pattern = "^r[0-9]+.*[.]rds$", full.names = TRUE, recursive = TRUE)
# test RMSE, log predictive density (NA when not computed), time, count
met_row <- function(x) c(rmse = x$metrics[["rmse"]], lpd = if ("lpd" %in% names(x$metrics)) x$metrics[["lpd"]] else NA_real_, wall = x$wall, M = x$M[["mean"]])
se <- function(v) stats::sd(v) / sqrt(length(v))

# ---- 01 motivating ----
f <- files("motivating")
if (length(f)) {
  X <- lapply(f, rd); Xt <- NULL
  rows <- do.call(rbind, lapply(X, function(x) do.call(rbind, lapply(names(x$fits), function(m)
    data.frame(n = x$n, r = x$replication, method = m, t(met_row(x$fits[[m]])))))))
  # integrated squared bias and variance of the posterior mean across replications (fixed test grid)
  f0 <- motiv_f0(motiv_test_grid())
  bv <- do.call(rbind, lapply(split(seq_along(X), vapply(X, `[[`, 0, "n")), function(ix) {
    n <- X[[ix[1]]]$n
    do.call(rbind, lapply(names(X[[ix[1]]]$fits), function(m) {
      mu <- do.call(rbind, lapply(X[ix], function(x) x$fits[[m]]$point$mean)); mbar <- colMeans(mu)
      data.frame(n = n, method = m, reps = nrow(mu), mse = mean(sweep(mu, 2, f0)^2), bias2 = mean((mbar - f0)^2),
                 variance = mean(apply(mu, 2, stats::var) * (nrow(mu) - 1) / nrow(mu))) })) }))
  saveRDS(list(rows = rows, bias_variance = bv), file.path(sdir, "motivating.rds")); cat("motivating:", nrow(rows), "fits\n")
}

# ---- 02 prediction ----
f <- files("prediction")
if (length(f)) {
  rows <- do.call(rbind, lapply(f, function(p) { x <- rd(p)
    data.frame(cell = x$cell, signal = x$signal, n = x$n, sigma = x$sigma, snr = x$snr, r = x$replication,
               method = x$method, arm = if (!is.null(x$budget)) paste0("eqtime_", x$budget) else "standard",
               sweeps = x$sweeps %||% NA, cv_choice = x$cv_choice %||% NA, t(met_row(x)), stringsAsFactors = FALSE) }))
  saveRDS(rows, file.path(sdir, "prediction.rds")); cat("prediction:", nrow(rows), "fits\n")
}

# ---- 04 sensitivity ----
f <- list.files(file.path(root, "sensitivity"), pattern = "^r[0-9]+[.]rds$", full.names = TRUE)
if (length(f)) {
  rows <- do.call(rbind, lapply(f, function(p) { x <- rd(p); do.call(rbind, lapply(x$fits, function(z)
    data.frame(r = x$replication, z$config, t(met_row(z)), M_long = z$count_long[["mean"]], M_long_q025 = z$count_long[["q025"]],
               M_long_q975 = z$count_long[["q975"]], ess_M_long = z$count_long[["ess"]], P_boundary_long = z$count_long[["P_boundary"]]))) }))
  saveRDS(rows, file.path(sdir, "sensitivity.rds")); cat("sensitivity:", nrow(rows), "fits\n")
}

# ---- 05 scaling ----
f <- files("scaling")
if (length(f)) {
  rows <- do.call(rbind, lapply(f, function(p) { x <- rd(p)
    data.frame(signal = x$signal, n = x$n, r = x$replication, method = x$method, t(met_row(x)), stringsAsFactors = FALSE) }))
  saveRDS(rows, file.path(sdir, "scaling.rds")); cat("scaling:", nrow(rows), "fits\n")
}

# ---- 07 convergence ----
f <- list.files(file.path(root, "convergence"), pattern = "^r[0-9]+[.]rds$", full.names = TRUE, recursive = TRUE)
if (length(f)) {
  for (s in c("07-convergence/protocol_07.R", "07-convergence/summarise_07.R")) sys.source(s, envir = globalenv())
  X <- lapply(f, function(p) { x <- readRDS(p)
    if (!identical(x$tag$protocol, PROTOCOL_07$version) || !identical(x$tag$quick, is_quick()))
      stop(p, ": result of another protocol or of quick mode", call. = FALSE); x })
  saveRDS(conv_tables(X), file.path(sdir, "convergence.rds")); cat("convergence:", length(X), "data sets\n")
}
