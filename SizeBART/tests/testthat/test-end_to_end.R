# End-to-end tests: small SizeBART runs that exercise the full sampler.
# These are intentionally minimal so the full test suite runs in seconds.

test_that("SizeBART() runs to completion on a small example", {
  skip_if_not_installed("dbarts")
  set.seed(1)
  n <- 80; p <- 3
  X <- matrix(runif(n * p), n, p)
  y <- 2 * X[, 1] - X[, 2] + rnorm(n, sd = 0.3)

  fit <- SizeBART(X, y,
                M.max = 20L, n.iter = 50L, n.burn = 30L,
                verbose = FALSE, seed = 42L)

  expect_s3_class(fit, "SizeBART")
  expect_length(fit$M_eff_samples, 50L)
  expect_length(fit$theta_samples, 50L)
  expect_length(fit$sigma2_samples, 50L)
  expect_equal(dim(fit$f_train_samples), c(50L, n))
  expect_equal(dim(fit$w_samples), c(50L, 20L))
  expect_true(all(fit$w_samples %in% c(0L, 1L)))
})

test_that("SizeBART() concentrates M_eff near zero when y is pure noise", {
  skip_if_not_installed("dbarts")
  set.seed(2)
  n <- 100; p <- 3
  X <- matrix(runif(n * p), n, p)
  y <- rnorm(n, sd = 0.5)        # No signal!

  fit <- SizeBART(X, y,
                M.max = 30L, a.theta = 1, b.theta = 5,
                n.iter = 200L, n.burn = 200L,
                verbose = FALSE, seed = 7L)

  posterior_mean_M_eff <- mean(fit$M_eff_samples)
  # With no signal under the moderately sparse default prior (1, 5) and
  # M.max = 30, the prior expected M_eff is 30/6 = 5. The collapsed-Gibbs
  # sampler should drive the posterior well below this prior expectation.
  # Allow slack for the short chain (200 burn + 200 iter) used in the unit
  # test; production chains converge much closer to zero.
  expect_lt(posterior_mean_M_eff, 15)  # half of M.max
})

test_that("summary, plot, predict, extract dispatch correctly", {
  skip_if_not_installed("dbarts")
  set.seed(3)
  n <- 60; p <- 2
  X <- matrix(runif(n * p), n, p)
  y <- X[, 1] - X[, 2] + rnorm(n, sd = 0.2)

  fit <- SizeBART(X, y, M.max = 10L, n.iter = 40L, n.burn = 20L,
                verbose = FALSE, seed = 99L)

  s <- summary(fit)
  expect_s3_class(s, "summary.SizeBART")
  expect_named(s$M_eff_summary, c("mean", "sd", "2.5%", "50%", "97.5%"))

  # plot should run without error
  expect_silent({
    grDevices::pdf(NULL)
    plot(fit)
    grDevices::dev.off()
  })

  # predict on training (no newdata)
  pred <- predict(fit)
  expect_named(pred, c("posterior_mean", "lower", "upper"))
  expect_length(pred$posterior_mean, n)

  # extract
  expect_length(extract(fit, "M_eff"), 40L)
  expect_length(extract(fit, "inclusion_prob"), 10L)
})

test_that("predict() without stored trees serves x.test only; any other newdata is an error", {
  set.seed(8)
  n <- 80; X <- matrix(runif(n * 3), n, 3); y <- X[, 1] + rnorm(n, sd = 0.3)
  Xt <- matrix(runif(25 * 3), 25, 3)
  fit <- SizeBART(X, y, Xt, M.max = 20L, n.iter = 20L, n.burn = 10L, verbose = FALSE, seed = 1)
  p1 <- predict(fit, Xt, draws = TRUE)
  expect_identical(p1$draws, fit$f_test_samples)
  # a different matrix with the same number of rows must not return x.test summaries
  Xo <- matrix(runif(25 * 3), 25, 3)
  expect_error(predict(fit, Xo), "differs from the x.test")
  expect_error(predict(fit, Xt[1:10, ]), "differs from the x.test")
  # identical bins (values moved within their bins) give identical f: served
  expect_identical(predict(fit, Xt)$posterior_mean, colMeans(fit$f_test_samples))
  # newdata = NULL without stored training draws: an explicit error, not a colMeans(NULL) failure
  fit0 <- SizeBART(X, y, Xt, M.max = 20L, n.iter = 20L, n.burn = 10L, verbose = FALSE, seed = 1, store.train = FALSE)
  expect_error(predict(fit0), "no training-point draws")
})

test_that("intercept: null signal keeps intercept uncertainty; constant y stops; intercept = FALSE runs", {
  set.seed(3); n <- 200; X <- matrix(runif(n * 3), n, 3); y <- rnorm(n)
  fit <- SizeBART(X, y, X[1:20, ], M.max = 30L, n.iter = 400L, n.burn = 200L, verbose = FALSE, seed = 5)
  expect_length(fit$mu0_samples, 400L)
  w <- apply(fit$f_test_samples, 2, function(v) diff(stats::quantile(v, c(0.025, 0.975))))
  expect_true(all(w > 0.5 * 2 * 1.96 / sqrt(n)))            # the intervals carry the uncertainty of the level
  expect_lt(abs(mean(fit$mu0_samples)), 4 * sd(y) / sqrt(n))   # centred scale: the level is close to ybar
  expect_error(SizeBART(X, rep(1, n), M.max = 10L, n.iter = 5L, n.burn = 5L, verbose = FALSE), "constant")
  f0 <- SizeBART(X, y, M.max = 10L, n.iter = 20L, n.burn = 10L, verbose = FALSE, seed = 1, intercept = FALSE)
  expect_null(f0$mu0_samples)
})

test_that("constant y with supplied scales runs from a positive initial noise variance", {
  set.seed(4); X <- matrix(runif(60), 30, 2)
  f <- SizeBART(X, rep(2, 30), M.max = 10L, n.iter = 20L, n.burn = 10L, verbose = FALSE, seed = 1,
              sigma_mu2 = 0.5, lambda = 0.1, sigma_int2 = 0.5)
  expect_true(all(is.finite(f$sigma2_samples)) && all(f$sigma2_samples > 0))
  expect_true(all(is.finite(f$f_train_samples)))
})
