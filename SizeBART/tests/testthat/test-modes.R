# The default sampler and the fixed-size mode (ensemble = "fixed").

modes_data <- function(n, seed) {
  set.seed(seed); X <- matrix(runif(n * 5), n, 5)
  list(X = X, y = 10 * sin(pi * X[, 1] * X[, 2]) + 20 * (X[, 3] - 0.5)^2 + 10 * X[, 4] + 5 * X[, 5] + rnorm(n))
}

test_that("the default sampler is the only setting; removed kernels and options are not available", {
  expect_error(SizeBART_control(mixing = "enhanced"), "unused argument")
  expect_error(SizeBART_control(H.bs = 10L), "unused argument")
  expect_error(SizeBART_control(mix = list(H_bs = 10L)), "unused argument")
  expect_identical(SizeBART_schedule(), list(n.burn = 1000L, n.iter = 1000L, thin = 5L))
  expect_false(exists("SizeBART_rank", envir = asNamespace("SizeBART"), inherits = FALSE))
  expect_false(exists("SizeBART_tilt", envir = asNamespace("SizeBART"), inherits = FALSE))
})

test_that("fixed-size mode keeps M = M.fixed, switches off every count-changing move, and is exact", {
  d <- modes_data(200, 4)
  for (m in c(1L, 7L, 40L)) {
    f <- SizeBART(d$X, d$y, M.max = 40L, n.iter = 80L, n.burn = 20L, verbose = FALSE, seed = 6,
                control = SizeBART_control(ensemble = "fixed", M.fixed = m, debug.check = TRUE))
    expect_true(all(f$M_trace == m)); expect_true(all(f$M_eff_samples == m))
    expect_lt(max(f$debug), 1e-8)
    acc <- f$accept[grepl("_acc$", names(f$accept)) & !grepl("^(grow|prune|change)", names(f$accept))]
    expect_true(all(acc == 0), info = paste(names(acc)[acc != 0], collapse = " "))
  }
  expect_error(SizeBART_control(ensemble = "fixed"), "M.fixed")
  expect_error(SizeBART_control(M.fixed = 5L), "fixed")
  expect_error(SizeBART(d$X, d$y, M.max = 10L, n.iter = 5L, n.burn = 5L, verbose = FALSE,
                      control = SizeBART_control(ensemble = "fixed", M.fixed = 20L)), "M.max")
})

test_that("fixed-size mode matches the exact posterior conditional on M = m (small problem)", {
  skip_on_cran()
  ecfg <- enum_cfg(n = 8)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  for (m in c(1L, 2L)) {
    ex <- enum_posterior(ecfg, y - mean(y), mean(y), Ms = m)
    fit <- SizeBART(ecfg$X, y, M.max = ecfg$Mmax, a.theta = ecfg$a, b.theta = ecfg$b, sigma_mu2 = ecfg$sigma_mu2,
                  nu = ecfg$nu, lambda = ecfg$lambda, n.iter = 80000L, n.burn = 1000L, n.min = ecfg$nmin,
                  verbose = FALSE, seed = 3, store.w = FALSE, control = SizeBART_control(ensemble = "fixed", M.fixed = m))
    z <- c(vapply(c(1, 4, 8), function(i) { x <- fit$f_train_samples[, i]; (mean(x) - ex$Ef[i]) / bm_se(x) }, numeric(1)),
           (mean(fit$sigma2_samples) - ex$Esig2) / bm_se(fit$sigma2_samples))
    expect_true(all(abs(z) < 4.5), info = paste("m =", m, paste(round(z, 2), collapse = " ")))
  }
})

test_that("fixed-size mode with the likelihood off: tree sizes ~ pi_X, mu ~ N(0, sigma_mu^2 / m)", {
  skip_on_cran()
  X <- matrix(rep((1:8) / 9, each = 2), 16, 1)
  cfg <- ref_make_cfg(X = X, ncut = 100, nmin = 3, seed = 1)
  et <- enum_trees(cfg)
  K <- vapply(et$trees, ref_nleaves, numeric(1)); pK <- tapply(exp(et$lpR - log(et$Z)), pmin(K, 4), sum)
  smu2 <- 1.7; m <- 4L
  prm <- SizeBART:::ts_params(6L, 1.5, 2.5, 0.95, 2, smu2, 3, 0.4, sigma2.init = 1,
                            control = SizeBART_control(lik.off = TRUE, ensemble = "fixed", M.fixed = m))
  set.seed(1)
  res <- SizeBART:::.ts_run(cfg$data, prm, numeric(16), 1000L, 20000L, 5L, FALSE, FALSE, FALSE, FALSE)
  expect_true(all(res$M == m))
  lh <- res$leaf_hist[2:5]; lh[4] <- sum(res$leaf_hist[5:64]); lh <- lh / sum(lh)
  expect_equal(as.numeric(lh), as.numeric(pK), tolerance = 0.02)
  u <- res$Smu * m / (smu2 * res$Nleaf)
  expect_lt(abs(mean(u) - 1) / bm_se(u), 4.5)
})

test_that("nested sampler configurations of the stability study each target the exact posterior", {
  skip_on_cran()
  # C1 birth-death only; C2 + in-scan stump moves; C3 + plain partner steps (the full default sampler
  # is covered in test-sampler.R)
  ecfg <- enum_cfg(n = 8)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  ex <- enum_posterior(ecfg, y - mean(y), mean(y))
  cfgs <- list(C1 = SizeBART_control(H.S = 0L, H.p = 0L), C2 = SizeBART_control(H.p = 0L), C3 = SizeBART_control(omega.g = 0))
  for (nm in names(cfgs)) {
    fit <- SizeBART(ecfg$X, y, M.max = ecfg$Mmax, a.theta = ecfg$a, b.theta = ecfg$b, sigma_mu2 = ecfg$sigma_mu2,
                  nu = ecfg$nu, lambda = ecfg$lambda, n.iter = 100000L, n.burn = 1000L, n.min = ecfg$nmin,
                  verbose = FALSE, seed = 3, store.w = FALSE, control = cfgs[[nm]])
    z <- c(vapply(0:ecfg$Mmax, function(m) { x <- as.numeric(fit$M_eff_samples == m); (mean(x) - ex$pM[m + 1]) / bm_se(x) }, numeric(1)),
           vapply(c(1, 4, 8), function(i) { x <- fit$f_train_samples[, i]; (mean(x) - ex$Ef[i]) / bm_se(x) }, numeric(1)),
           (mean(fit$sigma2_samples) - ex$Esig2) / bm_se(fit$sigma2_samples))
    expect_true(all(abs(z) < 4.5), info = paste(nm, paste(round(z, 2), collapse = " ")))
  }
})
