# Tests of the redraw moves:
# the cut-point redraw (Eq. CutGibbs), the fused leaf-sum and structure pass,
# the bound-first death record of App. C, and the
# truncated Rao--Blackwellised estimate with batch-jackknife errors (App. C).

cpp_redraw <- function(cfg, trees, Yc, tree, node, ndraw = 0L, fused = FALSE, params = cfg$params) {
  SizeBART:::.ts_test_redraw(cfg$data, params, list(Yc = Yc, trees = trees, sigma2 = cfg$s2, G = NULL),
                           tree, node, as.integer(ndraw), fused)
}
# brute force: log pi(T^(l') | rest) of Eq. TreeCond at every l' in C_j(eta)
ref_redraw_logw <- function(trees, m, k, Yc, cfg) {
  T0 <- trees[[m]]; j <- T0$var[k]
  r <- ref_range(T0, k, j, cfg$C)
  Rm <- ref_resid(trees[-m], Yc, cfg$Xb); tau2 <- cfg$sigma_mu2 / length(trees)
  vapply((r[1] + 1L):(r[2] - 1L), function(l) { T1 <- T0; T1$cut[k] <- l; ref_logcond(T1, Rm, tau2, cfg) }, numeric(1))
}
# design with empty bins: clustered covariates on a data grid uniform on the range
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

test_that("redraw weights (Eq. CutGibbs) equal brute-force pi(T^(l') | rest) at every l'", {
  nchk <- 0L; ngrowloss <- 0L; nempty <- 0L
  for (rep in 1:24) {
    cfg <- if (rep %% 3 == 0) clustered_cfg(300 + rep) else
      ref_make_cfg(seed = 300 + rep, p = if (rep %% 3 == 1) 1 else 2, ncut = if (rep %% 2) 6 else 9, nmin = 2 + rep %% 3)
    st <- make_state(cfg, M = 1 + rep %% 3, minleaf = 2)
    for (m in seq_along(st$trees)) for (k in ref_Nset(st$trees[[m]])) {
      got <- cpp_redraw(cfg, st$trees, st$Yc, m - 1L, k - 1L, fused = rep %% 2 == 0)
      ref <- ref_redraw_logw(st$trees, m, k, st$Yc, cfg)
      expect_equal(length(got$logw), length(ref))
      cmp_w(got$logw, ref)
      nchk <- nchk + 1L
      # a child loses its growability at an end of the range (p = 1: |V(eta)| = 1)
      if (length(ref) >= 2 && length(cfg$C) == 1) ngrowloss <- ngrowloss + 1L
      cnt <- tabulate(cfg$Xb[, st$trees[[m]]$var[k] + 1L] + 1L, cfg$C[st$trees[[m]]$var[k] + 1L] + 1L)
      if (any(cnt[(got$lo + 1):got$hi] == 0)) nempty <- nempty + 1L
    }
  }
  expect_gt(nchk, 40); expect_gt(ngrowloss, 5); expect_gt(nempty, 3)
})

test_that("redraw draws follow w / W; the re-partitioned segments equal fresh routing", {
  for (rep in 1:4) {
    cfg <- if (rep %% 2) clustered_cfg(400 + rep) else ref_make_cfg(seed = 400 + rep, ncut = 9, nmin = 2)
    st <- make_state(cfg, M = 2, minleaf = 3)
    k <- ref_Nset(st$trees[[1]])[1]
    ref <- ref_redraw_logw(st$trees, 1, k, st$Yc, cfg)
    p <- exp(ref - max(ref[is.finite(ref)])); p[!is.finite(ref)] <- 0; p <- p / sum(p)
    set.seed(rep)
    got <- cpp_redraw(cfg, st$trees, st$Yc, 0L, k - 1L, ndraw = 4000L, fused = rep > 2)
    expect_equal(got$seg_errs, 0L); expect_lt(got$sum_err, 1e-9)
    lvl <- (got$lo + 1L):(got$hi - 1L)
    obs <- tabulate(match(got$draws, lvl), length(lvl))
    expect_true(all(obs[p == 0] == 0))
    keep <- p > 0
    if (sum(keep) > 1) {
      e <- 4000 * p[keep]
      stat <- sum((obs[keep] - e)^2 / e)
      expect_lt(pchisq(stat, sum(keep) - 1, lower.tail = FALSE), 1 - 1e-4) # sanity: not degenerate
      expect_gt(pchisq(stat, sum(keep) - 1, lower.tail = FALSE), 1e-4)
    }
  }
})

test_that("fused pass at a stump, a single-split tree and a deeper tree: same decisions and sums as unfused", {
  for (rep in 1:30) {
    cfg <- ref_make_cfg(seed = 500 + rep, ncut = 8, nmin = 2)
    st <- make_state(cfg, M = 3, minleaf = 1)
    st$trees[[1]] <- ref_stump(0.3)
    st$trees[[2]] <- ref_single(0L, 4L, c(-0.2, 0.4))
    f0 <- numeric(nrow(cfg$Xb)); for (tr in st$trees) f0 <- f0 + ref_fit(tr, cfg$Xb)
    for (m in 0:2) {
      set.seed(rep * 10 + m); a <- SizeBART:::.ts_test_visit(cfg$data, cfg$params, list(Yc = st$Yc, trees = st$trees, sigma2 = cfg$s2, G = NULL), m, TRUE)
      set.seed(rep * 10 + m); b <- SizeBART:::.ts_test_visit(cfg$data, cfg$params, list(Yc = st$Yc, trees = st$trees, sigma2 = cfg$s2, G = NULL), m, FALSE)
      dec <- !grepl("^rows_", names(a$counts))       # decision counters; rows_* count data traffic
      expect_identical(a$var, b$var); expect_identical(a$cut, b$cut); expect_identical(a$counts[dec], b$counts[dec])
      expect_lte(a$counts[["rows_leaf_sums"]] + a$counts[["rows_split_stats"]] + a$counts[["rows_root_stats"]] + a$counts[["rows_redraw"]],
                 b$counts[["rows_leaf_sums"]] + b$counts[["rows_split_stats"]] + b$counts[["rows_root_stats"]] + b$counts[["rows_redraw"]])
      expect_equal(a$s, b$s, tolerance = 1e-10); expect_equal(a$mu, b$mu, tolerance = 1e-10)
      expect_equal(a$SigmaR, b$SigmaR, tolerance = 1e-10)
    }
  }
})

test_that("bound-first single-split deaths: same decision as direct, record = min{1,1/r}/(min{1,1/r^-} G) on pass", {
  prm_l <- prm_d <- NULL
  nrej <- 0L; npass <- 0L
  for (rep in 1:12) {
    cfg <- ref_make_cfg(seed = 600 + rep, ncut = 8, nmin = 2, Mmax = 6)
    st <- make_state(cfg, M = 3, minleaf = 1)
    st$trees[[2]] <- ref_single(rep %% 2, 2L + rep %% 5, c(rnorm(1, 0, 0.5), rnorm(1, 0, 0.5)))
    stt <- list(Yc = st$Yc, trees = st$trees, sigma2 = cfg$s2, G = c(1L, 1L + rep %% 3, 1L))
    pl <- cfg$params; pl$lazy_death <- TRUE
    pd <- cfg$params; pd$lazy_death <- FALSE
    for (U in c(1e-6, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.999)) {
      a <- SizeBART:::.ts_test_death_record(cfg$data, pl, stt, 1L, U)
      b <- SizeBART:::.ts_test_death_record(cfg$data, pd, stt, 1L, U)
      expect_equal(a$kind, 1L)
      expect_gte(a$log_r + 1e-10, a$log_r_lower)                    # r >= r^-
      expect_identical(a$decision == 1L, b$decision == 1L)           # same decision for the same U
      G <- a$G
      expect_equal(b$rec, min(1, exp(-b$log_r)) / G, tolerance = 1e-12)
      if (a$decision == 2L) { nrej <- nrej + 1L; expect_equal(a$rec, 0) } else {
        npass <- npass + 1L
        expect_equal(a$rec, min(1, exp(-a$log_r)) / (min(1, exp(-a$log_r_lower)) * G), tolerance = 1e-12)
        # not a_d when the bound's pass probability is below one
        if (exp(-a$log_r_lower) < 1) expect_gt(a$rec, min(1, exp(-a$log_r)) / G)
      }
      # unbiasedness given (x, u): E rec = P(pass) * rec_pass = a_d
      q <- min(1, exp(-a$log_r_lower))
      expect_equal(q * min(1, exp(-a$log_r)) / (q * G), b$rec, tolerance = 1e-12)
    }
  }
  expect_gt(nrej, 0); expect_gt(npass, 0)
})

test_that("truncated RB estimate and batch-jackknife errors on the enumeration design", {
  skip_on_cran()
  ecfg <- enum_cfg(n = 8)
  set.seed(5); y <- 1.5 * (ecfg$X[, 1] > 0.5) + rnorm(8, sd = 0.5)
  ex <- enum_posterior(ecfg, y - mean(y), mean(y))
  fit <- SizeBART(ecfg$X, y, M.max = ecfg$Mmax, a.theta = ecfg$a, b.theta = ecfg$b, sigma_mu2 = ecfg$sigma_mu2,
                nu = ecfg$nu, lambda = ecfg$lambda, n.iter = 100000L, n.burn = 1000L, n.min = ecfg$nmin,
                verbose = FALSE, seed = 21, store.w = FALSE, store.train = FALSE,
                control = SizeBART_control(rb.b = 5000L))
  rb <- fit$rb
  expect_equal(rb$N_RB, 20L); expect_equal(rb$K_RB, c(0L, 3L)); expect_equal(rb$q_out, 0)
  z <- (rb$pmf - ex$pM) / rb$pmf_se
  expect_true(all(abs(z) < 4.5), info = paste(round(z, 2), collapse = " "))
  s <- SizeBART_meff(fit, c = 1)
  Em <- sum((0:3) * ex$pM)
  expect_lt(abs(s$rb[1] - Em) / s$rb_se[1], 4.5); expect_lt(abs(s$visit[1] - Em) / s$visit_se[1], 4.5)
  # visit batch-jackknife SE of the mean = batch-means SE (equal batches)
  bmeans <- colMeans(matrix(fit$M_trace[-(1:1000)], 5000))
  expect_equal(s$visit_se[1], sd(bmeans) / sqrt(20), tolerance = 1e-8)
})

test_that("ts_params: a hand-built control without rb.groups follows the H.A rule of SizeBART_control()", {
  p0 <- SizeBART:::ts_params(20L, 1, 5, .95, 2, 1, 3, 1, control = list(rb = TRUE, H.A = 0L))
  p1 <- SizeBART:::ts_params(20L, 1, 5, .95, 2, 1, 3, 1, control = list(rb = TRUE, H.A = 25L))
  expect_identical(p0$rb_mask, SizeBART:::ts_rb_mask(c("scan", "bd", "partner")))
  expect_identical(p1$rb_mask, SizeBART:::ts_rb_mask(c("scan", "bd", "partner", "ae")))
  expect_identical(p1$rb_mask, SizeBART:::ts_params(20L, 1, 5, .95, 2, 1, 3, 1, control = SizeBART_control(H.A = 25L))$rb_mask)
})

test_that("RB truncation: a level with fewer than c_RB sweeps is outside K_RB", {
  d <- list(X = matrix(runif(200 * 3), 200, 3)); set.seed(2); y <- 3 * d$X[, 1] + rnorm(200)
  fit <- SizeBART(d$X, y, M.max = 40L, n.iter = 600L, n.burn = 100L, verbose = FALSE, seed = 3,
                control = SizeBART_control(rb.b = 100L, rb.c = 25L))
  rb <- fit$rb
  acc <- rb$accumulators
  vb <- apply(acc$v_b, c(1, 2), sum); vd <- apply(acc$v_d, c(1, 2), sum)
  k <- rb$K_RB
  inG <- 1:3
  # every ratio inside K_RB has an admissible group; the one just outside has none (or a zero sum)
  for (kk in seq(k[1], k[2] - 1L)) expect_true(any(vb[inG, kk + 1] >= 25 & vd[inG, kk + 2] >= 25))
  expect_equal(sum(rb$pmf), 1, tolerance = 1e-12)
  expect_true(all(rb$pmf[-((k[1]:k[2]) + 1)] == 0))
  expect_equal(rb$q_out, mean(!(fit$M_trace[-(1:100)] %in% k[1]:k[2])), tolerance = 1e-12)
})
