# Deterministic numerical checks of the optional kernels (not described in the paper), against the independent
# references of helper-reference.R / helper-optional.R.
#   A4  exact auxiliary refresh: law of G = H1 + H2 - 1 vs g Z^2 (1 - Z)^{g-1}; Z = 1 gives G = 1
#   A5  replica swap: log-likelihood with its normalising term; full-state flux at three exponents
#   A6  optional kernels off: identical chains

loglik_call <- function(cfg, trees, Yc, s2, params = cfg$params, data = cfg$data)
  SizeBART:::.ts_test_loglik(data, params, list(Yc = Yc, trees = trees, sigma2 = s2, G = NULL))

test_that("A4: exact auxiliary refresh draws G from g Z^2 (1 - Z)^(g-1); Z = 1 gives G = 1", {
  cfg <- optional_cfg(n = 8, nmin = 3, Mmax = 3)
  Z <- enum_trees(cfg)$Z
  expect_lt(Z, 0.95)
  cfg$data <- SizeBART:::ts_prepare_data(cfg$X, NULL, SizeBART:::ts_cutpoints(cfg$X, "data", C = 100), cfg$nmin, 0.95, 2, compress = FALSE)
  cfg$data$Yc <- NULL; cfg$data$labels <- NULL; cfg$data$first <- NULL
  pr <- SizeBART:::ts_params(3L, cfg$a, cfg$b, 0.95, 2, cfg$sigma_mu2, 3, 0.5, control = SizeBART_control(g.refresh = 1L))
  st <- list(Yc = rnorm(8), trees = list(ref_stump(0.1), ref_stump(-0.2)), sigma2 = 1, G = c(7L, 1L))
  set.seed(5); G <- SizeBART:::.ts_test_aux(cfg$data, pr, st, 40000L)
  expect_equal(dim(G), c(40000L, 2L))
  # predeclared bins 1, 2, 3, 4, >= 5 (the last includes the geometric tail exactly)
  pg <- function(g) g * Z^2 * (1 - Z)^(g - 1)
  pb <- c(pg(1:4), 1 - sum(pg(1:4)))
  for (m in 1:2) {
    ob <- tabulate(pmin(G[, m], 5L), 5L)
    chi <- sum((ob - 40000 * pb)^2 / (40000 * pb))
    expect_lt(chi, qchisq(0.999, 4))
    expect_lt(abs(mean(G[, m]) - (2 - Z) / Z) / (sd(G[, m]) / 200), 4.5)
  }
  # Z = 1 certified (fixed grid, every cell occupied): G is identically one
  cg <- optional_cfg(n = 8, nmin = 2, Mmax = 3, grid = TRUE)
  dg <- SizeBART:::ts_prepare_data(cg$X, NULL, SizeBART:::ts_cutpoints(cg$X, "grid", C = 3), 2, 0.95, 2, compress = FALSE, grid = TRUE)
  expect_true(dg$Z1); dg$Yc <- NULL; dg$labels <- NULL; dg$first <- NULL
  G1 <- SizeBART:::.ts_test_aux(dg, pr, list(Yc = rnorm(8), trees = list(ref_stump(0)), sigma2 = 1, G = 1L), 500L)
  expect_true(all(G1 == 1L))
})

test_that("A5: swap uses the full log-likelihood; complete-state flux holds at beta = 1, 0.4 and 0", {
  cfg <- ref_make_cfg(seed = 41, Mmax = 6)
  st1 <- make_state(cfg, 2); st2 <- make_state(cfg, 4); st2$Yc <- st1$Yc
  s1 <- 0.3; s2 <- 2.2                                                  # different variances: the normalising term matters
  L1 <- loglik_call(cfg, st1$trees, st1$Yc, s1); L2 <- loglik_call(cfg, st2$trees, st2$Yc, s2)
  expect_equal(L1, sum(dnorm(ref_resid(st1$trees, st1$Yc, cfg$Xb), 0, sqrt(s1), log = TRUE)), tolerance = 1e-10)
  # prior (BB, trees, leaves, sigma^2 and G factors) of each complete state: any values, they cancel
  lprior <- c(-3.1, -7.4)
  for (bp in list(c(1, 0.4), c(0.4, 0), c(1, 0))) {
    la <- (bp[1] - bp[2]) * (L2 - L1)                                    # log swap ratio of the implementation
    fwd <- lprior[1] + bp[1] * L1 + lprior[2] + bp[2] * L2 + min(0, la)
    rev <- lprior[2] + bp[1] * L2 + lprior[1] + bp[2] * L1 + min(0, -la)
    expect_equal(fwd, rev, tolerance = 1e-10)
  }
  # without the -n/2 log(2 pi s) term the flux would fail here
  rss <- function(st, s) -2 * s * (loglik_call(cfg, st$trees, st$Yc, s) + length(st$Yc) / 2 * log(2 * pi * s))
  bad1 <- -rss(st1, s1) / (2 * s1); bad2 <- -rss(st2, s2) / (2 * s2)
  la_bad <- (1 - 0.4) * (bad2 - bad1)
  expect_gt(abs((lprior[1] + L1 + lprior[2] + 0.4 * L2 + min(0, la_bad)) - (lprior[2] + L2 + lprior[1] + 0.4 * L1 + min(0, -la_bad))), 1e-3)
})

test_that("A6: with the new flags off the chain is unchanged, and the flags are inert in the fixed-size mode", {
  d <- optional_small(150, seed = 4)
  a <- SizeBART(d$X, d$y, M.max = 40L, n.iter = 60L, n.burn = 30L, verbose = FALSE, seed = 8)
  b <- SizeBART(d$X, d$y, M.max = 40L, n.iter = 60L, n.burn = 30L, verbose = FALSE, seed = 8,
              control = SizeBART_control(g.refresh = 0L, temper = NULL))
  expect_identical(a$M_trace, b$M_trace); expect_identical(a$f_train_samples, b$f_train_samples)
  expect_identical(a$ids$kernel_id, b$ids$kernel_id); expect_identical(a$ids$target_id, b$ids$target_id)
  c <- SizeBART(d$X, d$y, M.max = 40L, n.iter = 60L, n.burn = 30L, verbose = FALSE, seed = 8,
              control = SizeBART_control(g.refresh = 1L))
  expect_identical(a$ids$target_id, c$ids$target_id); expect_false(identical(a$ids$kernel_id, c$ids$kernel_id))
  fx <- SizeBART_control(ensemble = "fixed", M.fixed = 20L, g.refresh = 1L)
  expect_equal(fx$g.refresh, 0L)
  expect_error(SizeBART_control(H.gc = 1L), "unused argument")       # the removed kernel is not available
  expect_error(SizeBART_control(temper = list(betas = c(0.9, 0.5))), "starting at 1")
})

test_that("new kernels keep every running quantity exact after every attempt (debug.check)", {
  d <- optional_small(150, seed = 6)
  for (ctl in list(SizeBART_control(debug.check = TRUE, g.refresh = 1L),
                   SizeBART_control(debug.check = TRUE, g.refresh = 1L, compress = TRUE),
                   SizeBART_control(debug.check = TRUE, temper = list(betas = c(1, 0.6, 0.2, 0))))) {
    f <- SizeBART(d$X, d$y, matrix(runif(50), 10, 5), M.max = 40L, n.iter = 40L, n.burn = 20L, verbose = FALSE, seed = 2, control = ctl)
    check_debug_optional(f)
  }
  dr <- optional_small(200, round = TRUE)
  f <- SizeBART(dr$X, dr$y, M.max = 40L, n.iter = 40L, n.burn = 20L, verbose = FALSE, seed = 2,
              control = SizeBART_control(debug.check = TRUE, compress = TRUE, g.refresh = 1L))
  expect_true(f$compressed); check_debug_optional(f)
})
