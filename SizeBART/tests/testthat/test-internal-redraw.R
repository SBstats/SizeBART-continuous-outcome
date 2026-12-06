# Internal cut-point redraw (control H.I) and count warm-up (control warm.frac).  Redraw weights against the
# brute-force conditional pi(T^(l') | rest) (ref_logcond) at every internal node, and the exact posterior of a small
# problem under the default sampler and variants.

# helpers copied from test-redraw.R and test-sampler.R (test files do not share definitions)
clustered_cfg <- function(seed, nmin = 3, n = 48) {
  set.seed(seed)
  cl <- c(0.05, 0.1, 0.45, 0.5, 0.9)
  X <- cbind(sample(cl, n, TRUE) + runif(n, 0, 0.01), if (seed %% 2) runif(n) else sample(cl, n, TRUE) + runif(n, 0, 0.01))
  ref_make_cfg(X = X, ncut = 9, nmin = nmin, seed = seed)
}
cmp_w <- function(got, ref) {
  expect_identical(is.finite(got), is.finite(ref))
  f <- is.finite(ref)
  if (sum(f) >= 1) expect_equal(got[f] - max(got[f]), ref[f] - max(ref[f]), tolerance = 1e-8)
}
run_enum <- function(ecfg, y, ctl, iter, seed, Ms = 0:ecfg$Mmax) {
  ex <- enum_posterior(ecfg, y - mean(y), mean(y), Ms = Ms)
  fit <- SizeBART(ecfg$X, y, M.max = ecfg$Mmax, a.theta = ecfg$a, b.theta = ecfg$b, sigma_mu2 = ecfg$sigma_mu2,
                nu = ecfg$nu, lambda = ecfg$lambda, n.iter = iter, n.burn = 1000L, n.min = ecfg$nmin,
                verbose = FALSE, seed = seed, store.w = FALSE, control = ctl)
  c(vapply(Ms, function(m) { x <- as.numeric(fit$M_eff_samples == m); (mean(x) - ex$pM[m + 1]) / bm_se(x) }, numeric(1)),
    vapply(c(1, 4, 8), function(i) { x <- fit$f_train_samples[, i]; (mean(x) - ex$Ef[i]) / bm_se(x) }, numeric(1)),
    (mean(fit$sigma2_samples) - ex$Esig2) / bm_se(fit$sigma2_samples))
}

ir_weights_full <- function(cfg, trees, Yc, m, k) {     # C++ log weights on C_j(eta) (NEG_INF outside the support)
  h <- SizeBART:::.ts_test_ir_weights(cfg$data, cfg$params, list(Yc = Yc, trees = trees, sigma2 = cfg$s2, G = NULL),
                                   m - 1L, k - 1L)
  T0 <- trees[[m]]; r <- ref_range(T0, k, T0$var[k], cfg$C); cand <- (r[1] + 1L):(r[2] - 1L)
  out <- rep(-Inf, length(cand)); if (length(h$lw)) out[h$lmin + seq_along(h$lw) - 1L - cand[1] + 1L] <- h$lw
  out
}

test_that("internal redraw weights equal brute-force pi(T^(l') | rest) at every internal node", {
  nchk <- 0L; ndeep <- 0L
  for (rep in 1:30) {
    cfg <- if (rep %% 3 == 0) clustered_cfg(500 + rep) else
      ref_make_cfg(seed = 500 + rep, p = if (rep %% 3 == 1) 1 else 2, ncut = if (rep %% 2) 6 else 9, nmin = 2 + rep %% 3)
    st <- make_state(cfg, M = 1 + rep %% 3, minleaf = 2)
    for (m in seq_along(st$trees)) {
      T0 <- st$trees[[m]]
      for (k in which(T0$left >= 0)) {
        got <- ir_weights_full(cfg, st$trees, st$Yc, m, k)
        r <- ref_range(T0, k, T0$var[k], cfg$C)
        Rm <- ref_resid(st$trees[-m], st$Yc, cfg$Xb); tau2 <- cfg$sigma_mu2 / length(st$trees)
        ref <- vapply((r[1] + 1L):(r[2] - 1L), function(l) { T1 <- T0; T1$cut[k] <- l; ref_logcond(T1, Rm, tau2, cfg) }, 0)
        expect_equal(length(got), length(ref)); cmp_w(got, ref)
        nchk <- nchk + 1L; ndeep <- ndeep + !(k %in% ref_Nset(T0))
      }
    }
  }
  expect_gt(nchk, 60L); expect_gt(ndeep, 10L)
})

test_that("exact posterior with the internal redraw (all kernels; and with grow/prune as the only other structure moves)", {
  skip_on_cran()
  ecfg <- enum_cfg(n = 8)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  # default sampler (H.I = 3, warm.frac = 0.5); several redraws per visit; grow/prune as the only other structure
  # moves; a long warm-up from a non-default initial count
  for (ctl in list(SizeBART_control(), SizeBART_control(H.I = 8, warm.frac = 0), SizeBART_control(rho = c(0.5, 0.5, 0, 0), H.I = 8),
                   SizeBART_control(H.I = 1.5, warm.frac = 0.9, M.init = 3L))) {
    z <- run_enum(ecfg, y, ctl, 150000L, 7)
    expect_true(all(abs(z) < 4.5), info = paste(round(z, 2), collapse = " "))
  }
})

test_that("control checks, kernel identifiers and the warm-up schedule", {
  expect_error(SizeBART_control(H.I = -1), "H.I")
  expect_error(SizeBART_control(warm.frac = 1), "warm.frac")
  ker <- function(ctl) { set.seed(1); X <- matrix(runif(60), 30); y <- X[, 1] + rnorm(30, sd = 0.1)
    SizeBART(X, y, n.burn = 20L, n.iter = 10L, verbose = FALSE, seed = 1, control = ctl)$ids$kernel }
  k0 <- ker(SizeBART_control(H.I = 0, warm.frac = 0)); k1 <- ker(SizeBART_control())
  expect_null(k0$H.I); expect_null(k0$warm.frac)          # off: the identifier has no redraw or warm-up fields
  expect_equal(k1$H.I, 3); expect_equal(k1$warm.frac, 0.5)
})
