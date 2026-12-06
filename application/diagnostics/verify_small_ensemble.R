#!/usr/bin/env Rscript
# =============================================================================
# verify_small_ensemble.R -- is the small SizeBART ensemble for log beta-2 microglobulin real?
# (local machine only; prints and saves aggregates only, no patient-level rows)
#
# Checks, all with 5-fold CV on the analysis data and the sampler/settings of Section 5
# (default sampler, standard schedule, M.max 200, (a, b) = (1, 5)); BART-200 from dbarts:
#   real      the observed outcome (CV repetition 1 of 02_cv_compare.R's folds)
#   perm      the outcome permuted across patients (3 permutations): no covariate signal by construction
#   inject    permuted outcome + a known function g(X) of the real covariates, scaled so that g explains
#             R2 in {0.05, 0.10, 0.25, 0.50} of the outcome variance; two shapes:
#               smooth: sin(pi u_age u_wt) + 2 (u_ht - 1/2)^2 + male u_age          (u = rank / (n+1))
#               step:   1{age > 65} + 1{weight > 90} male + 1/2 Black
#             the oracle RMSE is the noise SD, and an adequate method should approach it
#   fixed200  fixed-size SizeBART with 200 trees (posterior conditional on M_eff = 200) on real and on inject
#   prior11   real data with the flatter inclusion prior (a, b) = (1, 1) (prior mean count 100)
# Run from SizeBART-continuous-outcome/application:  SIZEBART_APP_DATA=real Rscript diagnostics/verify_small_ensemble.R
# Output: results/real/verification/verify_small_ensemble.rds and .txt
# =============================================================================
source("config.R")
suppressPackageStartupMessages({ library(SizeBART); library(dbarts); library(parallel) })
stopifnot(app_mode == "real")
d <- load_analysis_data(); d <- d[!is.na(d$log_b2m), ]
X <- design_matrix(d); y0 <- d$log_b2m; n <- nrow(X)
out_dir <- file.path(results_dir, "verification"); dir.create(out_dir, showWarnings = FALSE)
cores <- as.integer(Sys.getenv("VERIFY_CORES", "4"))

set.seed(cv$seed + 1000L * 1L + 1L); fold <- sample(rep_len(seq_len(cv$folds), n))   # = CV repetition 1
u <- function(v) rank(v, ties.method = "average") / (length(v) + 1)
g_smooth <- sin(pi * u(d$age) * u(d$weight)) + 2 * (u(d$height) - 0.5)^2 + d$male * u(d$age)
g_step <- (d$age > 65) + (d$weight > 90) * d$male + 0.5 * (d$race == "Black")
make_y <- function(kind, perm = 0L, shape = NULL, R2 = 0) {
  if (kind == "real") return(list(y = y0, f = rep(mean(y0), n), noise_sd = NA))
  set.seed(777L + perm); e <- sample(y0)
  if (kind == "perm") return(list(y = e, f = rep(mean(e), n), noise_sd = sd(e)))
  g <- if (shape == "smooth") g_smooth else g_step; g <- g - mean(g)
  cfac <- sqrt(R2 / (1 - R2) * var(e) / var(g))
  list(y = e + cfac * g, f = mean(e) + cfac * g, noise_sd = sd(e))
}

scen <- rbind(data.frame(kind = "real", perm = 0L, shape = NA, R2 = 0, ab = "1,5", fixed200 = TRUE),
              data.frame(kind = "real", perm = 0L, shape = NA, R2 = 0, ab = "1,1", fixed200 = FALSE),
              data.frame(kind = "perm", perm = 1:3, shape = NA, R2 = 0, ab = "1,5", fixed200 = FALSE),
              expand.grid(kind = "inject", perm = 1L, shape = c("smooth", "step"), R2 = c(0.05, 0.10, 0.25, 0.50),
                          ab = "1,5", fixed200 = FALSE, stringsAsFactors = FALSE))
scen$fixed200[scen$kind == "inject" & scen$R2 %in% c(0.10, 0.25)] <- TRUE
jobs <- merge(cbind(sid = seq_len(nrow(scen)), scen), data.frame(fold = seq_len(cv$folds)))

run_job <- function(j) {
  s <- jobs[j, ]; dat <- make_y(s$kind, s$perm, s$shape, s$R2); y <- dat$y
  tr <- fold != s$fold; te <- !tr; ab <- as.numeric(strsplit(s$ab, ",")[[1]])
  seed <- 9100000L + 1000L * s$sid + s$fold
  rmse <- function(m) sqrt(mean((m - y[te])^2)); rmse_f <- function(m) sqrt(mean((m - dat$f[te])^2))
  ts <- function(ctl, sd) {
    t0 <- proc.time()[["elapsed"]]
    f <- SizeBART(X[tr, ], y[tr], X[te, , drop = FALSE], M.max = ts_prior$M.max, a.theta = ab[1], b.theta = ab[2],
                n.iter = mcmc$iter, n.burn = mcmc$burn, thin = mcmc$thin, verbose = FALSE, seed = sd,
                store.train = FALSE, store.w = FALSE, control = do.call(SizeBART_control, ctl))
    m <- colMeans(f$f_test_samples)
    c(rmse = rmse(m), rmse_f = rmse_f(m), M_mean = mean(f$M_eff_samples), P_M0 = mean(f$M_eff_samples == 0),
      M_q90 = unname(quantile(f$M_eff_samples, 0.9)), sec = proc.time()[["elapsed"]] - t0)
  }
  res <- list(TS = ts(list(), seed))
  if (s$fixed200) res$TS_fixed200 <- ts(list(ensemble = "fixed", M.fixed = 200L), seed + 1L)
  if (s$ab == "1,5") {
    set.seed(seed + 2L); t0 <- proc.time()[["elapsed"]]
    b <- do.call(dbarts::bart, c(list(x.train = X[tr, ], y.train = y[tr], x.test = X[te, , drop = FALSE]), bart_args(200L)))
    m <- colMeans(b$yhat.test)
    res$BART200 <- c(rmse = rmse(m), rmse_f = rmse_f(m), M_mean = 200, P_M0 = 0, M_q90 = 200, sec = proc.time()[["elapsed"]] - t0)
  }
  do.call(rbind, lapply(names(res), function(k) data.frame(s, method = k, t(res[[k]]), mean_rmse = rmse(rep(mean(y[tr]), sum(te))),
                                                          oracle = if (is.na(dat$noise_sd)) NA else sqrt(mean((y[te] - dat$f[te])^2)))))
}
t0 <- Sys.time()
R <- mclapply(seq_len(nrow(jobs)), function(j) tryCatch(run_job(j), error = function(e) conditionMessage(e)), mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(R, is.character, TRUE); if (any(bad)) stop(paste(unique(unlist(R[bad])), collapse = "\n"))
R <- do.call(rbind, R)
attr(R, "provenance") <- list(SizeBART = as.character(packageVersion("SizeBART")), dbarts = as.character(packageVersion("dbarts")),
                              finished = format(Sys.time()), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
saveRDS(R, file.path(out_dir, "verify_small_ensemble.rds"))

# ---- aggregate summary (fold-averaged) ----
R$label <- with(R, ifelse(kind == "inject", sprintf("inject %-6s R2=%.2f", shape, R2),
                   ifelse(kind == "perm", sprintf("perm %d", perm), sprintf("real (a,b)=(%s)", ab))))
A <- aggregate(cbind(rmse, rmse_f, M_mean, P_M0, M_q90, mean_rmse, oracle, sec) ~ label + method, R, mean, na.action = na.pass)
A <- A[order(A$label, A$method), ]
options(width = 250); sink(file.path(out_dir, "verify_small_ensemble.txt"), split = TRUE)
cat("verify_small_ensemble.R  ", format(Sys.time()), " SizeBART", attr(R, "provenance")$SizeBART, " dbarts", attr(R, "provenance")$dbarts, "\n")
cat("n =", n, "; 5-fold CV (folds of CV repetition 1); fold means. rmse = test RMSE vs observed y; rmse_f = RMSE vs the true\n",
    "regression function (inject/perm only; meaningless for real); mean_rmse = training-mean predictor; oracle = RMSE of the true f\n\n")
print(format(A, digits = 3), row.names = FALSE)
cat("\nPer-fold posterior mean count, default sampler, real data (1,5):",
    paste(round(R$M_mean[R$label == "real (a,b)=(1,5)" & R$method == "TS"], 1), collapse = ", "), "\n")
sink()
