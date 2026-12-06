# =============================================================================
# Data-generating processes.
#   friedman_f0(X)            Friedman (1991): 10 sin(pi x1 x2) + 20 (x3 - 0.5)^2 + 10 x4 + 5 x5, p = 10 uniform covariates
#   cf_f(signal, X)           the standardized contrasting signals (p = 20 uniform covariates; only x1..x4 enter):
#                               piecewise  1.5 I(x1 < 0.35) - 0.8 I(x2 > 0.60) + 1.2 I(x3 < 0.40, x4 > 0.65)
#                               additive   2 (x1 - 0.5) + sin(2 pi x2) + 1.5 [(x3 - 0.5)^2 - 1/12]
#                               localized  3 exp{-40 [(x1 - 0.30)^2 + (x2 - 0.70)^2]} + 2 (x3 - 0.5)(x4 - 0.5)
#                             each centred and scaled to mean 0, variance 1 with constants from a fixed reference
#                             sample (10^6 points, seed 20261006; R/signal_constants.csv)
#   motiv_f0(X)               the sum of the ten trees of Appendix A (p = 5 uniform covariates; left child x_j <= c)
#   pred_data(), motiv_data(), sens_data(), scale_data()   data sets of the studies (seed family "v5")
# =============================================================================
friedman_f0 <- function(X) 10 * sin(pi * X[, 1] * X[, 2]) + 20 * (X[, 3] - 0.5)^2 + 10 * X[, 4] + 5 * X[, 5]

CF_P <- 20L
cf_raw <- function(signal, X) switch(signal,
  piecewise = 1.5 * (X[, 1] < 0.35) - 0.8 * (X[, 2] > 0.60) + 1.2 * (X[, 3] < 0.40 & X[, 4] > 0.65),
  additive  = 2 * (X[, 1] - 0.5) + sin(2 * pi * X[, 2]) + 1.5 * ((X[, 3] - 0.5)^2 - 1 / 12),
  localized = 3 * exp(-40 * ((X[, 1] - 0.30)^2 + (X[, 2] - 0.70)^2)) + 2 * (X[, 3] - 0.5) * (X[, 4] - 0.5),
  stop("unknown signal ", signal))
.cf_cst <- NULL
cf_constants <- function() {
  if (is.null(.cf_cst)) .cf_cst <<- utils::read.csv(file.path("R", "signal_constants.csv"), stringsAsFactors = FALSE)
  .cf_cst
}
cf_f <- function(signal, X) { k <- cf_constants(); k <- k[k$signal == signal, ]; (cf_raw(signal, X) - k$mean) / k$sd }

# ---- the ten generating trees of the motivating example (Appendix A, Table Tab:MotivatingTrees) ----
motiv_f0 <- function(X) {
  x <- function(j) X[, j]
  s <- function(j, c, a, b) ifelse(x(j) <= c, a, b)          # S_{j,c}(a, b): left child if x_j <= c
  s(1, 0.5, 0.82, -0.38) + s(3, 0.55, -0.35, 0.61) + s(2, 0.5, 0.33, s(4, 0.6, -0.27, 0.54)) +
    s(1, 0.4, -0.48, s(3, 0.55, 0.46, -0.31)) + s(5, 0.5, 0.51, s(1, 0.5, -0.34, 0.48)) +
    s(4, 0.45, 0.39, s(2, 0.5, -0.43, 0.41)) + s(3, 0.5, 0.61, s(5, 0.6, -0.47, 0.36)) +
    s(2, 0.55, -0.39, s(4, 0.5, 0.74, -0.33)) + s(5, 0.4, -0.55, s(1, 0.4, 0.62, s(2, 0.5, -0.09, 0.57))) +
    s(1, 0.35, 0.44, s(3, 0.5, -0.33, s(4, 0.55, 0.36, -0.49)))
}

# one data set: training X, y; test points Xt with f0t and new responses y_test
make_data <- function(f, p, n, sigma, data_seed, test_seed, n_test, Xt = NULL) {
  set.seed(data_seed); X <- matrix(stats::runif(n * p), n, p); y <- f(X) + stats::rnorm(n, sd = sigma)
  set.seed(test_seed); if (is.null(Xt)) Xt <- matrix(stats::runif(n_test * p), n_test, p)
  f0t <- f(Xt)
  list(X = X, y = y, Xt = Xt, f0t = f0t, y_test = f0t + stats::rnorm(length(f0t), sd = sigma), sigma = sigma, seed = data_seed)
}
signal_fun <- function(signal) switch(signal, friedman = friedman_f0, motivating = motiv_f0, function(X) cf_f(signal, X))
signal_p <- function(signal) switch(signal, friedman = 10L, motivating = 5L, CF_P)
# noise sd: Friedman and motivating give sigma; contrasting signals give SNR (variance of f0 is 1)
noise_sd <- function(signal, sigma = NA, snr = NA) if (signal %in% c("friedman", "motivating")) sigma else 1 / sqrt(snr)

study_data <- function(study, signal, n, r, sigma = NA, snr = NA, n_test = 1000L, Xt = NULL) {
  key <- c(signal, n, if (is.na(sigma)) paste0("snr", snr) else paste0("s", sigma), r)
  make_data(signal_fun(signal), signal_p(signal), n, noise_sd(signal, sigma, snr),
            hash_seed("v5", study, "data", key), hash_seed("v5", study, "test", key), n_test, Xt = Xt)
}
# fixed test grid of the motivating study (2000 points, drawn once, shared by every replication)
motiv_test_grid <- function() { set.seed(hash_seed("v5", "motivating", "grid")); matrix(stats::runif(2000 * 5), 2000, 5) }
