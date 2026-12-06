# Exact reference quantities for the optional kernels
# (not described in the paper), independent of the package's C++ code (uses helper-reference.R and helper-enumerate.R).
#
# enum_exact(): the extended-target posterior of a tiny problem by full enumeration of ordered tree
# configurations (counted through their multiplicities), with sigma^2 integrated on a fine log grid,
# for the likelihood raised to the power beta (beta = 1: the posterior; beta = 0: the prior).  Under
# L^beta the leaves integrate to
#   (2 pi s)^{(1 - beta) n / 2} beta^{-n/2} N(Y; 0, (s / beta) I + tau^2 Z Z'),
# and the factor is exactly 1 at beta = 0.  Returns the count masses, the posterior mean of f at the
# training rows, the sigma^2 CDF at given points, and the probabilities of every unordered configuration
# (multiset of tree indices) keyed by canonical tree strings.

tree_key <- function(spec, k = 1L) {        # canonical string of a tree (structure only)
  if (spec$left[k] < 0) return("L")
  paste0("(", spec$var[k], ":", spec$cut[k], " ", tree_key(spec, spec$left[k] + 1L), " ", tree_key(spec, spec$right[k] + 1L), ")")
}
config_key <- function(keys) if (length(keys) == 0) "<empty>" else paste(sort(keys), collapse = " + ")

enum_exact <- function(cfg, Yc, ybar = 0, beta = 1, s2_at = NULL, sigma2_fixed = NULL,
                       grid = exp(seq(log(0.002), log(60), length.out = 6000)), keep_M = NULL) {
  # keep_M: restrict to these counts (the conditional posterior given M in keep_M, e.g. the fixed-size target)
  et <- enum_trees(cfg); trees <- et$trees
  lpi <- et$lpR - log(et$Z)
  Zs <- lapply(trees, ref_Z, Xb = cfg$Xb); keys <- vapply(trees, tree_key, "")
  n <- length(Yc); nT <- length(trees)
  s2 <- if (is.null(sigma2_fixed)) grid else sigma2_fixed
  lprior_s2 <- if (is.null(sigma2_fixed)) dgamma(1 / s2, cfg$nu / 2, cfg$nu * cfg$lambda / 2, log = TRUE) - log(s2) else 0
  entries <- list()
  for (M in if (is.null(keep_M)) 0:cfg$Mmax else keep_M) {
    combs <- if (M == 0) matrix(integer(0), 1, 0) else {
      g <- as.matrix(expand.grid(rep(list(seq_len(nT)), M)))
      g[apply(g, 1, function(r) all(diff(r) >= 0)), , drop = FALSE]
    }
    tau2 <- cfg$sigma_mu2 / max(M, 1)
    lbb <- ref_logBB(M, cfg$Mmax, cfg$a, cfg$b)
    for (r in seq_len(nrow(combs))) {
      ids <- combs[r, ]
      mult <- if (M == 0) 0 else lfactorial(M) - sum(lfactorial(table(ids)))
      if (M == 0) { lam <- rep(0, n); U <- diag(n) } else {
        Z <- do.call(cbind, Zs[ids]); e <- eigen(Z %*% t(Z), symmetric = TRUE); lam <- pmax(e$values, 0); U <- e$vectors
      }
      uy <- drop(crossprod(U, Yc))
      if (beta > 0) {
        Dm <- outer(s2 / beta, tau2 * lam, "+")
        ll <- -0.5 * rowSums(log(2 * pi * Dm)) - 0.5 * drop((1 / Dm) %*% uy^2) + (1 - beta) * n / 2 * log(2 * pi * s2) - n / 2 * log(beta)
      } else ll <- rep(0, length(s2))
      lw <- lbb + sum(lpi[ids]) + mult + ll + lprior_s2
      entries[[length(entries) + 1]] <- list(M = M, lw = lw, U = U, uy = uy, lam = lam, tau2 = tau2,
                                             key = config_key(keys[ids]))
    }
  }
  mx <- max(vapply(entries, function(e) max(e$lw), numeric(1)))
  tot <- 0; pM <- numeric(cfg$Mmax + 1); Ef <- numeric(n); ws2 <- numeric(length(s2)); conf <- list()
  for (e in entries) {
    w <- exp(e$lw - mx); sw <- sum(w); tot <- tot + sw
    pM[e$M + 1] <- pM[e$M + 1] + sw; ws2 <- ws2 + w
    conf[[e$key]] <- (if (is.null(conf[[e$key]])) 0 else conf[[e$key]]) + sw
    if (e$M > 0 && beta > 0) {
      shr <- (e$tau2 * e$lam) / t(outer(s2 / beta, e$tau2 * e$lam, "+"))
      Ef <- Ef + drop(e$U %*% (drop(shr %*% w) * e$uy))
    }
  }
  cdf <- if (!is.null(s2_at) && is.null(sigma2_fixed)) {
    # grid points are equally spaced in log s2; integrate the density in u = log s2 by the trapezoid rule
    u <- log(s2); dens <- ws2 / tot; cw <- c(0, cumsum((dens[-1] + dens[-length(dens)]) / 2)); cw <- cw / max(cw)
    vapply(s2_at, function(q) stats::approx(u, cw, xout = log(q), rule = 2)$y, numeric(1))
  } else NULL
  list(pM = pM / tot, Ef = Ef / tot + ybar, s2_cdf = cdf, s2_at = s2_at,
       conf = unlist(conf) / tot, Z = et$Z, ntrees = nT)
}

# configurations (unordered multisets of canonical tree strings) of the stored draws of a fit
fit_config_keys <- function(fit) {
  tr <- fit$trees; ds <- tr$draw_start; ts <- tr$tree_start
  vapply(seq_len(length(ds) - 1), function(d) {
    tk <- character(0)
    for (t in seq(ds[d] + 1L, length.out = ds[d + 1] - ds[d])) {
      b <- ts[t] + 1L; e <- ts[t + 1L]
      spec <- list(var = tr$var[b:e], cut = tr$cut[b:e], left = tr$left[b:e], right = tr$right[b:e])
      tk <- c(tk, tree_key(spec))
    }
    config_key(tk)
  }, "")
}

# z-scores of chain estimates against exact values (batch-means standard errors)
z_vs_exact <- function(x, target) (mean(x) - target) / max(bm_se(x), 1e-12)

# a tiny configuration with Z_X < 1 (or Z_X = 1 on a fixed grid with every cell occupied)
optional_cfg <- function(n = 8, nmin = 2, Mmax = 3, a = 1.5, b = 2, sigma_mu2 = 2, nu = 3, lambda = 0.3, grid = FALSE) {
  if (!grid) return(enum_cfg(n = n, nmin = nmin, Mmax = Mmax, a = a, b = b, sigma_mu2 = sigma_mu2, nu = nu, lambda = lambda))
  # fixed grid {1/4, 1/2, 3/4} on one covariate, n/4 points per cell: every cell holds >= n_min points
  x <- (rep(0:3, length.out = n) + seq(0.2, 0.8, length.out = n)) / 4
  X <- matrix(sort(x), n, 1)
  cuts <- SizeBART:::ts_cutpoints(X, "grid", C = 3)
  Xb <- SizeBART:::ts_bin(X, cuts)
  list(X = X, Xb = Xb, C = vapply(cuts, length, integer(1)), nmin = nmin, alpha = 0.95, beta = 2,
       Mmax = Mmax, a = a, b = b, sigma_mu2 = sigma_mu2, nu = nu, lambda = lambda, grid = TRUE)
}

optional_small <- function(n = 150, seed = 1, round = FALSE) {      # as friedman_small() of test-sampler.R
  set.seed(seed)
  X <- matrix(runif(n * 5), n, 5)
  if (round) X <- round(X * 4) / 4
  y <- 10 * sin(pi * X[, 1] * X[, 2]) + 20 * (X[, 3] - 0.5)^2 + 10 * X[, 4] + 5 * X[, 5] + rnorm(n)
  list(X = X, y = y)
}
check_debug_optional <- function(fit, tol = 1e-8) {
  d <- fit$debug
  testthat::expect_lt(d[["max_R_err"]], tol); testthat::expect_equal(d[["segment_errs"]], 0); testthat::expect_equal(d[["struct_errs"]], 0)
  testthat::expect_lt(d[["Smu_err"]], tol); testthat::expect_equal(d[["Nleaf_err"]], 0); testthat::expect_lt(d[["S_cache_err"]], tol)
}
