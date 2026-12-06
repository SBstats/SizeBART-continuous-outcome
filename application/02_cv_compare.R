#!/usr/bin/env Rscript
# =============================================================================
# 02_cv_compare.R -- repeated 5-fold cross-validation: SizeBART (SizeBART >= 0.0.0 model with intercept and default sampler, as in the
# simulations), BART-200 and BART-50 (dbarts), and Bayesian linear regression.
#
# Run from the folder whose config.R defines the application (application/ for Section 5; a subfolder such as
# application/calhousing/ for another data set: Rscript ../02_cv_compare.R).
#
# For each outcome (complete cases), cv$repeats random partitions into 5 folds.
# In each fold the methods are fitted to the same training data, one
# after another on the same core. All use the MCMC settings of Section 4 (1000 burn-in +
# 5000 iterations thinned by 5; dbarts at matched iterations). Run with cores = 1 on an
# otherwise idle machine so that the wall times are comparable.
# Out-of-sample metrics on the held-out fold:
#   rmse      root mean squared error of the posterior mean of f
#   crps      continuous ranked probability score of the posterior predictive of y
#   cover95   coverage of the central 95% posterior predictive interval of y
#   width95   mean width of that interval
#   seconds   wall time of the fit
# SizeBART also records the posterior mean of M_eff of the fold fit.
# Linear regression: main effects of the same design matrix plus an intercept, reference prior
# p(beta, sigma^2) proportional to 1 / sigma^2, exact posterior draws (as many as the MCMC methods keep). Its
# posterior mean is the least-squares fit and its predictive intervals are the classical prediction intervals.
# SIZEBART_APP_METHODS (comma-separated, e.g. "Linear") fits only those methods on the same folds and replaces their
# rows in an existing cv_results.rds. Every method sets its own seed, so the other methods are unaffected.
# Output: <results_dir>/cv_results.rds (one row per outcome x repeat x fold x method).
# =============================================================================
source("config.R")
suppressPackageStartupMessages({ library(SizeBART); library(dbarts); library(parallel) })
stopifnot(packageVersion("SizeBART") >= "0.0.0")
d <- load_analysis_data()
all_methods <- c("SizeBART", "BART-200", "BART-50", "Linear")
methods <- if (nzchar(Sys.getenv("SIZEBART_APP_METHODS"))) trimws(strsplit(Sys.getenv("SIZEBART_APP_METHODS"), ",")[[1]]) else all_methods
stopifnot(length(methods) > 0, methods %in% all_methods)

# CRPS of a sample x for observation y: E|X - y| - E|X - X'| / 2 (exact for the sample)
crps_sample <- function(x, y) { m <- length(x); s <- sort(x)
  mean(abs(x - y)) - sum((2 * seq_len(m) - m - 1) * s) / m^2 }
metrics <- function(fdraws, sigma, y) {            # fdraws: draws x n_test; sigma: draws
  yrep <- fdraws + sigma * matrix(rnorm(length(fdraws)), nrow(fdraws))
  lo <- apply(yrep, 2, quantile, 0.025); hi <- apply(yrep, 2, quantile, 0.975)
  c(rmse = sqrt(mean((colMeans(fdraws) - y)^2)),
    crps = mean(vapply(seq_along(y), function(i) crps_sample(yrep[, i], y[i]), numeric(1))),
    cover95 = mean(y >= lo & y <= hi), width95 = mean(hi - lo))
}
# Bayesian linear regression, reference prior: sigma^2 | y ~ RSS / chi^2_{n-q}, beta | sigma^2, y ~ N(beta_hat, sigma^2 (X'X)^-1).
# Columns that are constant or collinear in the training fold are dropped (as lm() does). Returns draws x n_test of f and sigma.
fit_linear <- function(Xtr, ytr, Xte, ndraw) {
  A <- cbind(1, Xtr); B <- cbind(1, Xte); qa <- qr(A); keep <- sort(qa$pivot[seq_len(qa$rank)])
  A <- A[, keep, drop = FALSE]; B <- B[, keep, drop = FALSE]; q <- ncol(A); df <- nrow(A) - q
  stopifnot(df > 0)
  Rq <- qr.R(qr(A)); bhat <- drop(backsolve(Rq, backsolve(Rq, crossprod(A, ytr), transpose = TRUE)))
  rss <- sum((ytr - drop(A %*% bhat))^2)
  sigma <- sqrt(rss / rchisq(ndraw, df))
  Z <- matrix(rnorm(ndraw * q), q, ndraw)
  beta <- bhat + backsolve(Rq, Z) * rep(sigma, each = q)         # q x ndraw
  list(f = t(B %*% beta), sigma = sigma)
}

jobs <- do.call(rbind, lapply(names(outcomes), function(o) {
  n <- sum(!is.na(d[[outcomes[[o]]]]))
  do.call(rbind, lapply(seq_len(cv$repeats), function(r) data.frame(outcome = o, rep = r, fold = seq_len(cv$folds))))
}))

run_job <- function(j) {
  o <- jobs$outcome[j]; r <- jobs$rep[j]; k <- jobs$fold[j]
  dd <- d[!is.na(d[[outcomes[[o]]]]), ]
  set.seed(cv$seed + 1000L * r + match(o, names(outcomes)))
  fold <- sample(rep_len(seq_len(cv$folds), nrow(dd)))
  X <- design_matrix(dd); y <- dd[[outcomes[[o]]]]
  tr <- fold != k; te <- !tr
  seed <- cv$seed + 100000L * r + 1000L * k + match(o, names(outcomes))
  out <- list()
  # SizeBART
  if ("SizeBART" %in% methods) {
  t0 <- proc.time()[["elapsed"]]
  f <- SizeBART(X[tr, ], y[tr], X[te, , drop = FALSE], M.max = ts_prior$M.max, a.theta = ts_prior$a.theta, b.theta = ts_prior$b.theta,
              n.iter = mcmc$iter, n.burn = mcmc$burn, thin = mcmc$thin, verbose = FALSE, seed = seed,
              store.train = FALSE, store.w = FALSE)
  secs <- proc.time()[["elapsed"]] - t0
  set.seed(seed + 1L)
  out[[1]] <- data.frame(method = "SizeBART", t(metrics(f$f_test_samples, sqrt(f$sigma2_samples), y[te])), seconds = secs,
                         M_eff = mean(f$M_eff_samples))
  }
  # BART-200 and BART-50 (dbarts)
  for (K in c(200L, 50L)) {
    if (!paste0("BART-", K) %in% methods) next
    set.seed(seed + K)
    t0 <- proc.time()[["elapsed"]]
    b <- do.call(dbarts::bart, c(list(x.train = X[tr, ], y.train = y[tr], x.test = X[te, , drop = FALSE]), bart_args(K)))
    secs <- proc.time()[["elapsed"]] - t0
    stopifnot(nrow(b$yhat.test) == mcmc$iter)
    set.seed(seed + K + 1L)
    out[[length(out) + 1]] <- data.frame(method = paste0("BART-", K), t(metrics(b$yhat.test, b$sigma, y[te])), seconds = secs, M_eff = K)
  }
  # Bayesian linear regression (no trees: M_eff = NA)
  if ("Linear" %in% methods) {
    set.seed(seed + 7L)
    t0 <- proc.time()[["elapsed"]]
    l <- fit_linear(X[tr, , drop = FALSE], y[tr], X[te, , drop = FALSE], mcmc$iter)
    secs <- proc.time()[["elapsed"]] - t0
    set.seed(seed + 8L)
    out[[length(out) + 1]] <- data.frame(method = "Linear", t(metrics(l$f, l$sigma, y[te])), seconds = secs, M_eff = NA_real_)
  }
  cbind(outcome = o, rep = r, fold = k, n_train = sum(tr), n_test = sum(te), do.call(rbind, out))
}

t_start <- Sys.time()
res <- mclapply(seq_len(nrow(jobs)), function(j) tryCatch(run_job(j), error = function(e) conditionMessage(e)),
                mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, is.character, TRUE)
if (any(bad)) { print(unique(unlist(res[bad]))); stop(sum(bad), " CV jobs failed") }
res <- do.call(rbind, res)
prov <- list(SizeBART = as.character(packageVersion("SizeBART")), SizeBART_lib = dirname(find.package("SizeBART")),
             dbarts = as.character(packageVersion("dbarts")), R = R.version.string, cores = cores,
             data_file = basename(data_file), finished = format(Sys.time()))
out_file <- file.path(results_dir, "cv_results.rds")
if (!setequal(methods, all_methods)) {             # partial run: replace these methods' rows in the existing results
  stopifnot(file.exists(out_file))
  old <- read_result(out_file); prov_old <- attr(old, "provenance")
  key <- function(z) paste(z$outcome, z$rep, z$fold)
  stopifnot(setequal(unique(key(old)), unique(key(res))))
  res <- rbind(old[!old$method %in% methods, names(res)], res)
  res <- res[order(match(res$outcome, names(outcomes)), res$rep, res$fold, match(res$method, all_methods)), ]
  rownames(res) <- NULL
  prov <- c(prov_old[setdiff(names(prov_old), "added")],
            added = sprintf("%s (%s)", paste(methods, collapse = ", "), format(Sys.time())))
}
attr(res, "provenance") <- prov
saveRDS(res, out_file)
cat(sprintf("CV done (%s data): %d fits in %s\n", app_mode, nrow(res), format(Sys.time() - t_start, digits = 3)))
print(aggregate(cbind(rmse, crps, cover95, width95, seconds) ~ outcome + method, res, mean), digits = 3)
