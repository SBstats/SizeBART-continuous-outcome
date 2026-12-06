# Test of the in-scan partner-stump kernel.

test_that("Lemma PsiStump: closed-form Psi_2 and the O(K) joint draw match dense linear algebra", {
  set.seed(71)
  for (rep in 1:6) {
    K <- sample(1:6, 1); nk <- sample(1:15, K, replace = TRUE); n <- sum(nk)
    leaf <- rep(seq_len(K), nk); Z <- outer(leaf, seq_len(K), "==") * 1
    v <- rnorm(n, sd = 2) + rnorm(K)[leaf]
    t2 <- runif(1, 0.05, 2); s2 <- runif(1, 0.2, 2)
    sk <- as.numeric(tapply(v, leaf, sum))
    got <- SizeBART:::.ts_test_psistump(nk, sk, t2, s2, 0L)$logPsi2
    ref <- ref_logPsi(v, cbind(Z, 1), t2, s2)
    expect_equal(got, ref, tolerance = 1e-9)
  }
  # joint draw: mean and covariance of (mu, c) against N(A^{-1} Z'v / s2, A^{-1})
  K <- 4; nk <- c(3, 7, 1, 12); leaf <- rep(1:4, nk); Z <- cbind(outer(leaf, 1:4, "==") * 1, 1)
  v <- rnorm(sum(nk)) + c(1, -1, 2, 0)[leaf]; t2 <- 0.3; s2 <- 0.8
  A <- crossprod(Z) / s2 + diag(K + 1) / t2; V <- solve(A); mu <- drop(V %*% crossprod(Z, v)) / s2
  set.seed(5)
  dr <- SizeBART:::.ts_test_psistump(nk, as.numeric(tapply(v, leaf, sum)), t2, s2, 200000L)$draws
  zm <- (colMeans(dr) - mu) / sqrt(diag(V) / nrow(dr))
  expect_true(all(abs(zm) < 4.5), info = paste(round(zm, 2), collapse = " "))
  expect_lt(max(abs(cov(dr) - V)), 0.01 * max(abs(V)) + 4 * max(diag(V)) / sqrt(nrow(dr)))
})

test_that("in-scan stump birth ratio (Eq. ScanStumpApp) matches brute force", {
  for (rep in 1:8) {
    cfg <- ref_make_cfg(seed = 500 + rep, Mmax = 6)
    for (M in 1:4) {
      st <- make_state(cfg, M, minleaf = 1)
      if (M >= 2 && rep %% 2) st$trees[[2]] <- ref_stump(rnorm(1))
      for (m in seq_len(M)) {
        ref <- ref_sbirth(st$trees, m, st$Yc, cfg)
        expect_equal(ref_sbirth(st$trees, m, st$Yc, cfg), ref, tolerance = 1e-8)   # free of mu', c
        got <- cpp_scan(cfg, st$trees, st$Yc, list(type = "sbirth", m = m - 1L))
        expect_equal(got, ref, tolerance = 1e-8)
      }
    }
  }
})

test_that("in-scan stump death ratio, incl. u = m, matches brute force", {
  for (rep in 1:8) {
    cfg <- ref_make_cfg(seed = 600 + rep, Mmax = 6)
    for (Mp in 2:5) {
      st <- make_state(cfg, Mp)
      su <- sample.int(Mp, min(Mp, 2))                       # one or two stumps
      for (u in su) st$trees[[u]] <- ref_stump(rnorm(1))
      for (u in su) for (m in seq_len(Mp - 1)) {             # partner index in del_u(x') (m < M')
        ref <- ref_sdeath(st$trees, u, m, st$Yc, cfg)
        got <- cpp_scan(cfg, st$trees, st$Yc, list(type = "sdeath", u = u - 1L, m = m - 1L))
        expect_equal(got, ref, tolerance = 1e-8)
      }
    }
  }
})

test_that("in-scan ratio under the fixed-variance variant (Lambda = 1)", {
  cfg <- ref_make_cfg(seed = 701, Mmax = 6)
  st <- make_state(cfg, 3)
  prm <- cfg$params; prm$fixed_tau <- TRUE
  for (m in 1:3) {
    ref <- ref_sbirth(st$trees, m, st$Yc, cfg, tau_fixed = prm$tau2_fixed)
    got <- cpp_scan(cfg, st$trees, st$Yc, list(type = "sbirth", m = m - 1L), params = prm)
    expect_equal(got, ref, tolerance = 1e-8)
  }
})

test_that("in-scan bookkeeping: deferred residual and partner sums stay exact", {
  set.seed(1); n <- 120
  X <- matrix(runif(n * 4), n, 4)
  y <- 10 * sin(pi * X[, 1] * X[, 2]) + 5 * X[, 3] + rnorm(n)
  for (ctl in list(SizeBART_control(debug.check = TRUE, H.S = 6L),
                   SizeBART_control(debug.check = TRUE, H.S = 3L, M.init = 2L, table.max = 0),
                   SizeBART_control(debug.check = TRUE, H.S = 8L, H = 0L, H.p = 0L, H.A = 0L, eps.p = 1e-9))) {
    fit <- SizeBART(X, y, M.max = 60L, n.iter = 60L, n.burn = 40L, verbose = FALSE, seed = 2, control = ctl)
    d <- fit$debug
    expect_lt(d[["max_R_err"]], 1e-8); expect_lt(d[["scan_R_err"]], 1e-8)
    expect_lt(d[["scan_partner_err"]], 1e-7); expect_lt(d[["S_cache_err"]], 1e-8)
    expect_equal(d[["segment_errs"]], 0); expect_equal(d[["struct_errs"]], 0); expect_equal(d[["Nleaf_err"]], 0)
    a <- fit$accept
    expect_gt(a[["sbirth_acc"]], 0); expect_gt(a[["sdeath_acc"]], 0); expect_gt(a[["scan_um_pass"]], 0)
  }
})

test_that("in-scan moves only (H = H_p = 0, coin always on): prior recovery and exact posterior", {
  skip_on_cran()
  # likelihood off: M ~ BB(M | M >= 1), tree sizes ~ pi_X, mu | M ~ N(0, sigma_mu^2/M)
  set.seed(11)
  n <- 50; X <- matrix(runif(n * 3), n, 3)
  cuts <- SizeBART:::ts_cutpoints(X, "data", C = 8)
  data <- SizeBART:::ts_prepare_data(X, NULL, cuts, 5L, 0.95, 2)
  cfg <- list(Xb = data$Xb, C = data$C, nmin = 5L, alpha = 0.95, beta = 2)
  Mmax <- 6; a <- 1.5; b <- 2.5; smu2 <- 1.7
  prm <- SizeBART:::ts_params(Mmax, a, b, 0.95, 2, smu2, 3, 0.4, sigma2.init = 1,
                            control = suppressWarnings(SizeBART_control(lik.off = TRUE, H = 0L, H.p = 0L, H.A = 0L, eps.p = 0, H.S = 1L, M.init = 2L)))
  set.seed(1)
  res <- SizeBART:::.ts_run(data, prm, numeric(n), 1000L, 20000L, 5L, FALSE, FALSE, FALSE, FALSE)
  bb <- exp(sapply(0:Mmax, ref_logBB, Mmax = Mmax, a = a, b = b)); bb1 <- bb[-1] / sum(bb[-1])
  expect_true(all(res$M >= 1))
  zM <- vapply(1:Mmax, function(m) { x <- as.numeric(res$M == m); (mean(x) - bb1[m]) / bm_se(x) }, numeric(1))
  expect_true(all(abs(zM) < 4.5), info = paste(round(zM, 2), collapse = " "))
  set.seed(2)
  # exact draws from pi_X; 60000 (not 6000) so that the reference's own MC error (sd about 0.001) is well below the tolerance
  Kref <- vapply(1:60000, function(i) ref_nleaves(ref_rand_tree(cfg)), numeric(1))
  pref <- tabulate(pmin(Kref, 4), 4) / length(Kref)
  lh <- res$leaf_hist[2:5]; lh[4] <- sum(res$leaf_hist[5:64]); lh <- lh / sum(lh)
  expect_equal(as.numeric(lh), pref, tolerance = 0.03)
  u <- res$Smu * res$M / (smu2 * res$Nleaf)
  expect_lt(abs(mean(u) - 1) / bm_se(u), 4.5)
  # exact posterior by enumeration, restricted to M >= 1
  ecfg <- enum_cfg(n = 8)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  ex <- enum_posterior(ecfg, y - mean(y), mean(y), Ms = 1:ecfg$Mmax)
  fit <- SizeBART(ecfg$X, y, M.max = ecfg$Mmax, a.theta = ecfg$a, b.theta = ecfg$b, sigma_mu2 = ecfg$sigma_mu2,
                nu = ecfg$nu, lambda = ecfg$lambda, n.iter = 100000L, n.burn = 1000L, n.min = ecfg$nmin,
                verbose = FALSE, seed = 3, store.w = FALSE,
                control = suppressWarnings(SizeBART_control(H = 0L, H.p = 0L, H.A = 0L, eps.p = 0, H.S = 2L, M.init = 1L)))
  z <- c(vapply(1:ecfg$Mmax, function(m) {
           x <- as.numeric(fit$M_eff_samples == m); (mean(x) - ex$pM[m + 1]) / bm_se(x) }, numeric(1)),
         vapply(c(1, 5, 8), function(i) {
           x <- fit$f_train_samples[, i]; (mean(x) - ex$Ef[i]) / bm_se(x) }, numeric(1)),
         (mean(fit$sigma2_samples) - ex$Esig2) / bm_se(fit$sigma2_samples))
  expect_true(all(abs(z) < 4.5), info = paste(round(z, 2), collapse = " "))
})
