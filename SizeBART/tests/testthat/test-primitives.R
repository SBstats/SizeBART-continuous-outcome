# Primitives: rule draws, tree prior and GeomCount (App. C).

test_that("Psi (Eq. Psi) equals the leaf-integrated likelihood ratio (numerical integration)", {
  set.seed(1)
  for (r in 1:5) {
    v <- rnorm(7, 0.5); t2 <- runif(1, 0.1, 2); s2 <- runif(1, 0.3, 2)
    num <- integrate(function(mu) sapply(mu, function(m)
      dnorm(m, 0, sqrt(t2)) * exp(sum(dnorm(v - m, 0, sqrt(s2), log = TRUE) - dnorm(v, 0, sqrt(s2), log = TRUE)))),
      -Inf, Inf, rel.tol = 1e-10)$value
    nn <- length(v); s <- sum(v)
    closed <- -0.5 * log1p(nn * t2 / s2) + t2 * s^2 / (2 * s2 * (s2 + nn * t2))
    expect_equal(log(num), closed, tolerance = 1e-7)
    expect_equal(ref_logPsi(v, matrix(1, nn, 1), t2, s2), closed, tolerance = 1e-10)
  }
})

test_that("root rules: v_jl, n^L_jl, pi^R(T_(j,l)) and the bivariate table match enumeration", {
  for (seed in 1:4) {
    cfg <- ref_make_cfg(n = 45, p = 3, ncut = 7, nmin = 3 + seed %% 2, seed = seed)
    rt <- SizeBART:::.ts_test_root(cfg$data)
    expect_false(rt$wide)
    for (r in seq_along(rt$j)) {
      idx <- which(cfg$Xb[, rt$j[r] + 1] < rt$l[r])
      expect_equal(rt$nL[r], length(idx))
      expect_equal(rt$valid[r], as.integer(length(idx) >= cfg$nmin && length(idx) <= 45 - cfg$nmin))
      s1 <- ref_single(rt$j[r], rt$l[r])
      expect_equal(rt$logPiSingle[r], ref_logpiR(s1, cfg$C, 0.95, 2), tolerance = 1e-12)
      off <- c(0, cumsum(cfg$C + 1))
      row <- unlist(lapply(seq_len(ncol(cfg$Xb)), function(jj) tabulate(cfg$Xb[idx, jj] + 1, cfg$C[jj] + 1)))
      expect_equal(rt$table[r, ], row)
    }
  }
})

test_that("q_S weights and Z_S from the per-bin cache equal dense computation over R_0", {
  cfg <- ref_make_cfg(n = 40, p = 2, ncut = 6, nmin = 4, seed = 9)
  set.seed(2); Rv <- rnorm(40, sd = 1.5); M <- 3
  qs <- SizeBART:::.ts_test_qs(cfg$data, cfg$params, Rv, cfg$s2, M)
  rt <- SizeBART:::.ts_test_root(cfg$data)
  av <- ref_root_rules(cfg)
  tau2 <- cfg$sigma_mu2 / (M + 1)
  lp <- apply(av, 1, function(r) ref_logPsi(Rv, ref_Z(ref_single(r[1], r[2]), cfg$Xb), tau2, cfg$s2))
  w <- which(rt$valid == 1)
  expect_equal(cbind(rt$j[w], rt$l[w]), unname(av))
  expect_equal(qs$logPsi[w], unname(lp), tolerance = 1e-10)
  lxi <- lp - log(sum(cfg$C >= 1)) - log(cfg$C[av[, 1] + 1])
  expect_equal(qs$logZ, log(sum(exp(lxi))), tolerance = 1e-10)
  expect_true(all(qs$logXi[-w] == -Inf))
})

test_that("DrawRule reproduces 1/(|V||C_j|) (range-based) at nodes of random trees", {
  cfg <- ref_make_cfg(n = 60, p = 3, ncut = 5, nmin = 3, seed = 5)
  set.seed(7)
  for (rep in 1:4) {
    tr <- ref_rand_tree(cfg, minleaf = 3)
    for (k in ref_growable_leaves(tr, cfg)[1:min(2, length(ref_growable_leaves(tr, cfg)))]) {
      av <- ref_avail_node(tr, k, cfg$C)
      pr <- 1 / (length(unique(av[, 1])) * sapply(av[, 1], function(j) sum(av[, 1] == j)))
      d <- SizeBART:::.ts_test_drawrule(cfg$data, cfg$params, tr, k - 1L, 40000L)
      key <- paste(d[, 1], d[, 2]); ref_key <- paste(av[, 1], av[, 2])
      expect_true(all(key %in% ref_key))
      obs <- table(factor(key, levels = ref_key))
      expect_gt(suppressWarnings(chisq.test(obs, p = pr)$p.value), 1e-4)
    }
  }
})

test_that("LazyPriorTree reproduces pi^R (leaf counts, stump and single-split frequencies)", {
  cfg <- ref_make_cfg(n = 50, p = 2, ncut = 8, nmin = 3, seed = 3)
  set.seed(4)
  Kref <- vapply(1:6000, function(i) ref_nleaves(ref_draw_tree(cfg)), numeric(1))
  lz <- SizeBART:::.ts_test_lazy_prior(cfg$data, cfg$params, 40000L)
  lev <- 1:5
  a <- table(factor(pmin(Kref, 5), levels = lev)); b <- table(factor(pmin(lz$K, 5), levels = lev))
  expect_gt(suppressWarnings(chisq.test(rbind(a, b))$p.value), 1e-4)
  expect_equal(mean(lz$K == 1), 0.05, tolerance = 0.1)     # stump w.p. 1 - alpha
  # single-split frequency alpha E{(1 - P_L)(1 - P_R)} over the uniform root rule
  P1 <- 0.95 / 4; nV0 <- 2
  ps <- mean(unlist(lapply(0:1, function(j) sapply(seq_len(cfg$C[j + 1]), function(l)
    (1 - P1 * ((l >= 2) || nV0 >= 2)) * (1 - P1 * ((l <= cfg$C[j + 1] - 1) || nV0 >= 2))))))
  expect_lt(abs(mean(lz$kind == 1) - 0.95 * ps) / sqrt(0.25 / 40000), 4.5)
})

test_that("GeomCount has law p_Z = Geometric(Z_X), Z_X by exact enumeration", {
  # 16 observations on 8 distinct values, n_min = 3: a leaf of one bin holds 2
  # observations, so Z_X < 1
  X <- matrix(rep((1:8) / 9, each = 2), 16, 1)
  cfg <- ref_make_cfg(X = X, ncut = 100, nmin = 3, seed = 1)
  et <- enum_trees(cfg)
  expect_equal(et$total, 1, tolerance = 1e-12)              # pi^R is a probability distribution
  Z <- et$Z
  expect_lt(Z, 0.99)
  set.seed(3)
  g <- SizeBART:::.ts_test_geomcount(cfg$data, cfg$params, 60000L)
  expect_lt(abs(mean(g) - 1 / Z) / (sqrt((1 - Z) / Z^2) / sqrt(length(g))), 4.5)
  lev <- 1:4
  pg <- c(Z * (1 - Z)^(0:2), (1 - Z)^3)
  obs <- table(factor(pmin(g, 4), levels = lev))
  expect_gt(suppressWarnings(chisq.test(obs, p = pg)$p.value), 1e-4)
  # validity of LazyPriorTree draws has probability Z_X
  lz <- SizeBART:::.ts_test_lazy_prior(cfg$data, cfg$params, 60000L)
  expect_lt(abs(mean(lz$valid) - Z) / sqrt(Z * (1 - Z) / 60000), 4.5)
})

test_that("Z1 certification: fixed grid with every cell >= n_min gives Z_X = 1 and G = 1", {
  x <- rep(((1:4) - 0.5) / 4, each = 5)                  # grid C = 3 on [0,1]: 4 cells, 5 points each
  X <- matrix(x, 20, 1)
  cuts <- SizeBART:::ts_cutpoints(X, "grid", C = 3L)
  dat <- SizeBART:::ts_prepare_data(X, NULL, cuts, 5L, 0.95, 2, grid = TRUE)
  expect_true(dat$Z1)
  expect_equal(nrow(dat$Xb), 4L)                         # compressed to the 4 cells
  datu <- SizeBART:::ts_prepare_data(X, NULL, cuts, 5L, 0.95, 2, grid = TRUE, compress = FALSE)
  cfg <- list(X = X, Xb = datu$Xb, C = datu$C, nmin = 5L, alpha = 0.95, beta = 2)
  expect_equal(enum_trees(cfg)$Z, 1, tolerance = 1e-12)
  dat2 <- SizeBART:::ts_prepare_data(X, NULL, cuts, 6L, 0.95, 2, grid = TRUE)
  expect_false(dat2$Z1)
  prm <- SizeBART:::ts_params(5, 1, 1, 0.95, 2, 1, 3, 0.5, control = SizeBART_control())
  expect_true(all(SizeBART:::.ts_test_geomcount(dat, prm, 200L) == 1))
})
