# =============================================================================
# Methods. Every SizeBART fit uses the SizeBART 0.0.0 model with intercept (SizeBART() default) and default sampler
# (SizeBART_control() defaults: internal cut-point
# redraws H.I = 3 per sweep, count warm-up over the first half of the burn-in) unless `ctl` says otherwise.
#   TS          SizeBART, learned ensemble size, M_max = 200
#   Fix_<m>     fixed-size SizeBART (posterior conditioned on M_eff = m), same implementation
#   BART_<m>    dbarts::bart with m trees (default priors), one thread, training fits not kept
#   CV_Fix      fixed size selected by 5-fold CV of the training data over PROTOCOL$cv_grid, refitted on all data
# Standard schedule (PROTOCOL$schedule): 1000 burn-in + 5000 sweeps, every 5th kept; dbarts the same.
# run_method(method, d, seed, schedule = NULL, sweeps = NULL, ...): one fit and its summaries; `sweeps` = total
#   sweeps / iterations of an equal-time fit (first sixth burn-in, thin 5).
# =============================================================================
schedule_from_sweeps <- function(total, thin = 5L) {
  burn <- as.integer(round(total / 6)); list(n.burn = burn, n.iter = as.integer(max(1L, round((total - burn) / thin))), thin = as.integer(thin))
}
quick_schedule <- function() list(n.burn = 40L, n.iter = 40L, thin = 2L)
std_schedule <- function() if (is_quick()) quick_schedule() else PROTOCOL$schedule

fit_ts <- function(d, seed, schedule = std_schedule(), ctl = list(), M.max = PROTOCOL$M.max, keep_draws = FALSE, ...) {
  control <- do.call(SizeBART::SizeBART_control, ctl)
  t0 <- proc.time()[["elapsed"]]
  f <- SizeBART::SizeBART(d$X, d$y, d$Xt, M.max = M.max, n.burn = schedule$n.burn, n.iter = schedule$n.iter, thin = schedule$thin,
                      verbose = FALSE, seed = seed, store.train = FALSE, store.w = FALSE, control = control, ...)
  wall <- proc.time()[["elapsed"]] - t0
  adaptive <- !identical(ctl$ensemble, "fixed")
  list(kind = "ts", fit = if (keep_draws) f else NULL, f_draws = f$f_test_samples, sigma_draws = sqrt(f$sigma2_samples),
       wall = wall, schedule = schedule,
       M = if (adaptive) meff_summary(f$M_eff_samples, M.max) else c(mean = ctl$M.fixed),
       M_draws = if (adaptive) as.integer(f$M_eff_samples) else NULL, ess_M = if (adaptive) ess_safe(f$M_eff_samples) else NA_real_,
       leaves = mean(f$Nleaf_samples), sigma_post = mean(sqrt(f$sigma2_samples)), ess_sigma2 = ess_safe(f$sigma2_samples),
       accept = f$accept, ids = f$ids[c("target_id", "kernel_id")], kernel = f$ids$kernel)
}
fit_bart <- function(d, ntree, seed, schedule = NULL) {
  sc <- schedule %||% (if (is_quick()) list(nskip = 40L, ndpost = 80L, keepevery = 2L) else PROTOCOL$bart)
  set.seed(seed); t0 <- proc.time()[["elapsed"]]
  b <- dbarts::bart(d$X, d$y, d$Xt, ntree = ntree, nskip = sc$nskip, ndpost = sc$ndpost, keepevery = sc$keepevery,
                    verbose = FALSE, nthread = 1L, keeptrainfits = FALSE)
  wall <- proc.time()[["elapsed"]] - t0
  list(kind = "bart", f_draws = b$yhat.test, sigma_draws = b$sigma, wall = wall, schedule = sc, M = c(mean = ntree),
       sigma_post = mean(b$sigma), ess_sigma2 = ess_safe(b$sigma^2),
       ids = list(target_id = "dbarts-defaults", kernel_id = sprintf("dbarts-%d", ntree)))
}
# summaries of a fit on the test points of d; drops the draws unless keep = TRUE
summarise_fit <- function(res, d, keep_point = FALSE) {
  res$metrics <- fn_metrics(res$f_draws, d$f0t, res$sigma_draws, d$y_test)
  res$ess_mean_f <- ess_safe(rowMeans(res$f_draws))
  if (keep_point) res$point <- list(mean = colMeans(res$f_draws), sd = apply(res$f_draws, 2, stats::sd))
  res$f_draws <- NULL; res$sigma_draws <- NULL
  res
}
parse_method <- function(m) {
  if (m == "TS") return(list(kind = "ts", ctl = list()))
  if (grepl("^Fix_[0-9]+$", m)) return(list(kind = "ts", ctl = list(ensemble = "fixed", M.fixed = as.integer(sub("^Fix_", "", m)))))
  if (grepl("^BART_[0-9]+$", m)) return(list(kind = "bart", ntree = as.integer(sub("^BART_", "", m))))
  stop("unknown method ", m, call. = FALSE)
}
run_method <- function(m, d, seed, sweeps = NULL, keep_point = FALSE, ...) {
  pm <- parse_method(m)
  res <- if (pm$kind == "ts") fit_ts(d, seed, schedule = if (is.null(sweeps)) std_schedule() else schedule_from_sweeps(sweeps), ctl = pm$ctl, ...)
         else fit_bart(d, pm$ntree, seed, schedule = if (is.null(sweeps)) NULL else
                         list(nskip = as.integer(round(sweeps / 6)), ndpost = as.integer(round(sweeps * 5 / 6)), keepevery = 5L))
  res <- summarise_fit(res, d, keep_point = keep_point)
  res$method <- m; res$seed <- seed; res$sweeps <- sweeps
  res
}
# fixed size chosen by 5-fold CV of the training data (held-out squared error of the posterior mean; ties -> smaller m),
# refitted on all training data; the reported time includes every candidate fit (select_only: the choice only)
run_cv_fix <- function(d, seed, grid = PROTOCOL$cv_grid, keep_point = FALSE, select_only = FALSE) {
  set.seed(seed); fold <- sample(rep_len(1:5, length(d$y)))
  t0 <- proc.time()[["elapsed"]]
  score <- vapply(grid, function(mm) sum(vapply(1:5, function(k) {
    tr <- fold != k; dk <- list(X = d$X[tr, , drop = FALSE], y = d$y[tr], Xt = d$X[!tr, , drop = FALSE])
    f <- fit_ts(dk, seed + 1000L * k + mm, ctl = list(ensemble = "fixed", M.fixed = mm))
    sum((colMeans(f$f_draws) - d$y[!tr])^2) }, 0)) / length(d$y), 0)
  cv_wall <- proc.time()[["elapsed"]] - t0
  best <- grid[which.min(score)]
  if (select_only) return(list(cv_grid = grid, cv_score = score, cv_choice = best, cv_wall = cv_wall))
  res <- run_method(paste0("Fix_", best), d, seed, keep_point = keep_point)
  res$method <- "CV_Fix"; res$cv_grid <- grid; res$cv_score <- score; res$cv_choice <- best
  res$cv_wall <- cv_wall; res$wall_fit <- res$wall; res$wall <- res$wall + cv_wall
  res
}
