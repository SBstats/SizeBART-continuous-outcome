# G1: every acceptance ratio of the compiled sampler against the independent
# brute-force reference of helper-reference.R (App. C).

test_that("grow / prune / change ratios match the brute-force reference", {
  for (rep in 1:10) {
    cfg <- ref_make_cfg(seed = 100 + rep, nmin = if (rep %% 2) 3 else 4)
    st <- make_state(cfg, M = 1 + rep %% 3, minleaf = 3)
    m <- 1; T0 <- st$trees[[m]]
    for (k in ref_growable_leaves(T0, cfg)) {
      av <- ref_avail_node(T0, k, cfg$C); r <- av[sample.int(nrow(av), 1), ]
      ref <- ref_grow(st$trees, m, k, r[1], r[2], st$Yc, cfg)
      got <- cpp_ratio(cfg, st$trees, st$Yc, list(type = "grow", tree = 0L, node = k - 1L, var = r[1], cut = r[2]))
      if (is.finite(ref)) expect_equal(got, ref, tolerance = 1e-8) else expect_equal(got, -Inf)   # T' not in A_X
    }
    for (k in ref_Nset(T0)) {
      expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "prune", tree = 0L, node = k - 1L)),
                   ref_prune(st$trees, m, k, st$Yc, cfg), tolerance = 1e-8)
      av <- ref_avail_node(T0, k, cfg$C); r <- av[sample.int(nrow(av), 1), ]
      if (r[1] == T0$var[k] && r[2] == T0$cut[k]) next
      ref <- ref_change(st$trees, m, k, r[1], r[2], st$Yc, cfg)
      got <- cpp_ratio(cfg, st$trees, st$Yc, list(type = "change", tree = 0L, node = k - 1L, var = r[1], cut = r[2]))
      if (is.finite(ref)) expect_equal(got, ref, tolerance = 1e-8) else expect_equal(got, -Inf)
    }
  }
})

test_that("birth and death ratios (stump, single-split, deep; M = 0..Mmax) match the reference", {
  for (rep in 1:6) {
    cfg <- ref_make_cfg(seed = 200 + rep, Mmax = 4)
    for (M in 0:3) {
      st <- make_state(cfg, M)
      av <- ref_root_rules(cfg); r <- av[sample.int(nrow(av), 1), ]
      for (Ts in list(ref_stump(), ref_single(r[1], r[2]), ref_rand_tree(cfg, minleaf = 3))) {
        ref <- ref_birth(st$trees, Ts, st$Yc, cfg)
        expect_equal(ref_birth(st$trees, Ts, st$Yc, cfg), ref, tolerance = 1e-8)     # free of mu*
        expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "birth", Tstar = Ts)), ref, tolerance = 1e-8)
      }
    }
    for (Mp in 1:4) {
      st <- make_state(cfg, Mp); st$trees[[1]] <- ref_stump(rnorm(1))
      if (Mp >= 2) { av <- ref_root_rules(cfg); r <- av[sample.int(nrow(av), 1), ]; st$trees[[2]] <- ref_single(r[1], r[2], rnorm(2)) }
      for (u in seq_len(Mp)) {
        red <- ref_del_u(st$trees, u)
        ref <- -ref_birth(red, st$trees[[u]], st$Yc, cfg, mustar = st$trees[[u]]$mu[st$trees[[u]]$left < 0])
        expect_equal(-cpp_ratio(cfg, st$trees, st$Yc, list(type = "death", u = u - 1L)), ref, tolerance = 1e-8)
      }
    }
  }
})

test_that("plain partner birth / death ratios match the reference", {
  for (rep in 1:5) {
    cfg <- ref_make_cfg(seed = 300 + rep, Mmax = 5)
    for (M in 1:3) {
      st <- make_state(cfg, M)
      for (Ts in list(ref_stump(), ref_rand_tree(cfg, minleaf = 2), ref_rand_tree(cfg, minleaf = 3))) {
        m <- sample.int(M, 1)
        ref <- ref_pbirth(st$trees, m, Ts, st$Yc, cfg)
        expect_equal(ref_pbirth(st$trees, m, Ts, st$Yc, cfg), ref, tolerance = 1e-8)
        expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "pbirth", m = m - 1L, Tstar = Ts)), ref, tolerance = 1e-8)
      }
    }
    for (Mp in 2:4) {
      st <- make_state(cfg, Mp); st$trees[[Mp]] <- ref_stump(rnorm(1))
      for (u in seq_len(Mp)) for (m in seq_len(Mp - 1))
        expect_equal(-cpp_ratio(cfg, st$trees, st$Yc, list(type = "pdeath", u = u - 1L, m = m - 1L)),
                     ref_pdeath(st$trees, u, m, st$Yc, cfg), tolerance = 1e-8)
    }
  }
})

test_that("fixed-variance variant: Lambda = 1 in birth ratios", {
  cfg <- ref_make_cfg(seed = 401, Mmax = 5)
  st <- make_state(cfg, 2)
  cfgF <- cfg; cfgF$params$fixed_tau <- TRUE
  g1 <- cpp_ratio(cfg, st$trees, st$Yc, list(type = "birth", Tstar = ref_stump()))
  tau2 <- cfg$params$tau2_fixed
  R <- ref_resid(st$trees, st$Yc, cfg$Xb)
  lbb <- ref_logBB(3, 5, cfg$a, cfg$b) - ref_logBB(2, 5, cfg$a, cfg$b)
  ref <- lbb + ref_logPsi(R, matrix(1, nrow(cfg$Xb), 1), tau2, cfg$s2) - log(cfg$omega)
  g2 <- cpp_ratio(cfgF, st$trees, st$Yc, list(type = "birth", Tstar = ref_stump()))
  expect_equal(g2, ref, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(g1, g2)))
})

# repeated rule rho = (0, 3) in both branches of a root split on covariate 1
rep_tree <- function() list(var = c(1L, 0L, -1L, -1L, 0L, -1L, -1L), cut = c(3L, 3L, -1L, -1L, 3L, -1L, -1L),
  left = c(1L, 2L, -1L, -1L, 5L, -1L, -1L), right = c(4L, 3L, -1L, -1L, 6L, -1L, -1L), mu = rnorm(7))
# the counterexample after the definition of F(T): root on x2; its left child has
# rule rho with a further split below; its right child has rule rho and leaf children
cex_tree <- function() list(var = c(1L, 0L, 1L, -1L, -1L, -1L, 0L, -1L, -1L), cut = c(3L, 3L, 1L, -1L, -1L, -1L, 3L, -1L, -1L),
  left = c(1L, 2L, 3L, -1L, -1L, -1L, 7L, -1L, -1L), right = c(6L, 5L, 4L, -1L, -1L, -1L, 8L, -1L, -1L), mu = rnorm(9))

test_that("F(T): the formal definition, including the counterexample tree", {
  cfg <- ref_make_cfg(n = 80, seed = 1, nmin = 2)
  tr <- cex_tree()
  expect_true(ref_valid(tr, cfg$Xb, cfg$nmin))
  F <- ref_F(tr, cfg$C)
  expect_true(any(F[, 1] == 0 & F[, 2] == 3))                      # rho is in F although it also labels node 2
  expect_equal(length(ref_Srho(tr, 0L, 3L)), 1L)                    # S_rho = the right child only
  st <- list(trees = list(tr), Yc = rnorm(80))
  expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "F", m = 0L)), nrow(F))
  expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "ungraft", m = 0L, var = 0L, cut = 3L)),
               ref_ungraft(st$trees, 1, 0L, 3L, st$Yc, cfg), tolerance = 1e-8)
  tr2 <- rep_tree(); F2 <- ref_F(tr2, cfg$C)
  expect_true(any(F2[, 1] == 0 & F2[, 2] == 3)); expect_equal(length(ref_Srho(tr2, 0L, 3L)), 2L)
})

test_that("graft--ungraft ratios (Eq. GURatio) match the reference; graft deaths reverse ungrafts", {
  nchk <- c(u = 0, g = 0)
  for (rep in 1:8) {
    cfg <- ref_make_cfg(n = 60, seed = 500 + rep, nmin = 2 + rep %% 2, Mmax = 5)
    for (M in 1:3) {
      st <- make_state(cfg, M, minleaf = 2)
      if (rep %% 3 == 0 && ref_valid(rep_tree(), cfg$Xb, cfg$nmin)) st$trees[[1]] <- rep_tree()
      if (rep %% 3 == 1 && ref_valid(cex_tree(), cfg$Xb, cfg$nmin)) st$trees[[1]] <- cex_tree()
      for (m in seq_len(M)) {
        F <- ref_F(st$trees[[m]], cfg$C)
        expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "F", m = m - 1L)), if (is.null(F)) 0 else nrow(F))
        if (!is.null(F)) for (q in seq_len(nrow(F))) {
          ref <- ref_ungraft(st$trees, m, F[q, 1], F[q, 2], st$Yc, cfg)
          expect_equal(ref_ungraft(st$trees, m, F[q, 1], F[q, 2], st$Yc, cfg), ref, tolerance = 1e-8)  # leaf-free
          expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "ungraft", m = m - 1L, var = F[q, 1], cut = F[q, 2])),
                       ref, tolerance = 1e-8)
          nchk["u"] <- nchk["u"] + 1
        }
      }
    }
    for (Mp in 2:4) {
      st <- make_state(cfg, Mp, minleaf = 2); rr <- ref_root_rules(cfg)
      for (s in 2:Mp) if (runif(1) < 0.7) { r <- rr[sample.int(nrow(rr), 1), ]; st$trees[[s]] <- ref_single(r[1], r[2], rnorm(2)) }
      for (u in seq_len(Mp)) for (m in seq_len(Mp - 1)) {
        ref <- ref_graftdeath(st$trees, u, m, st$Yc, cfg)
        got <- cpp_ratio(cfg, st$trees, st$Yc, list(type = "graft", u = u - 1L, m = m - 1L))
        expect_equal(is.na(got), is.na(ref))
        if (!is.na(ref)) {
          expect_equal(got, ref, tolerance = 1e-8); nchk["g"] <- nchk["g"] + 1
          # (W1)-(W2) passed: rho lies in F(graft_rho(T^-)) (Lemma Graft (b))
          Tu <- st$trees[[u]]; Tm <- ref_del_u(st$trees, u)[[m]]
          Fg <- ref_F(ref_graft(Tm, Tu$var[1], Tu$cut[1], cfg$C), cfg$C)
          expect_true(any(Fg[, 1] == Tu$var[1] & Fg[, 2] == Tu$cut[1]))
        }
      }
    }
  }
  expect_gt(nchk[["u"]], 20); expect_gt(nchk[["g"]], 20)
})

test_that("absorb--extract ratios (Eq. AERatio) match the reference and are free of v", {
  nchk <- c(e = 0, a = 0)
  for (rep in 1:8) {
    cfg <- ref_make_cfg(n = 60, seed = 700 + rep, nmin = 2 + rep %% 2, Mmax = 5)
    for (M in 1:3) {
      st <- make_state(cfg, M, minleaf = 2)
      if (rep %% 2 == 0 && ref_valid(rep_tree(), cfg$Xb, cfg$nmin)) st$trees[[1]] <- rep_tree()
      for (m in seq_len(M)) {
        Ns <- ref_Nsep(st$trees[[m]], cfg$C)
        expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "Nsep", m = m - 1L)), length(Ns))
        for (eta in Ns) {
          ref <- ref_extract(st$trees, m, eta, st$Yc, cfg)
          expect_equal(ref_extract(st$trees, m, eta, st$Yc, cfg), ref, tolerance = 1e-8)
          expect_equal(cpp_ratio(cfg, st$trees, st$Yc, list(type = "extract", m = m - 1L, node = eta - 1L)), ref, tolerance = 1e-8)
          nchk["e"] <- nchk["e"] + 1
        }
      }
    }
    for (Mp in 2:4) {
      st <- make_state(cfg, Mp, minleaf = 2); rr <- ref_root_rules(cfg)
      for (s in 2:Mp) if (runif(1) < 0.7) { r <- rr[sample.int(nrow(rr), 1), ]; st$trees[[s]] <- ref_single(r[1], r[2], rnorm(2)) }
      for (u in seq_len(Mp)) for (m in seq_len(Mp - 1)) {
        ref <- ref_absorb(st$trees, u, m, st$Yc, cfg)
        got <- cpp_ratio(cfg, st$trees, st$Yc, list(type = "absorb", u = u - 1L, m = m - 1L))
        expect_equal(is.na(got), is.na(ref))
        if (!is.na(ref)) { expect_equal(got, ref, tolerance = 1e-8); nchk["a"] <- nchk["a"] + 1 }
      }
    }
  }
  expect_gt(nchk[["e"]], 20); expect_gt(nchk[["a"]], 20)
})

test_that("Lemma AE(c): Phi is a unit-Jacobian bijection that preserves f", {
  cfg <- ref_make_cfg(n = 60, seed = 3, nmin = 2)
  set.seed(9)
  for (rep in 1:10) {
    tr <- ref_rand_tree(cfg, minleaf = 3)
    for (eta in ref_Nsep(tr, cfg$C)) {
      v <- rnorm(1); ph <- ref_Phi(tr, eta, v, cfg$C)
      expect_equal(ref_fit(ph$Tminus, cfg$Xb) + ref_fit(ph$Trho, cfg$Xb), ref_fit(tr, cfg$Xb), tolerance = 1e-12)
      # Jacobian of (mu_leaves, v) -> (nu, a) by finite differences
      lv <- which(tr$left < 0); K <- length(lv)
      fmap <- function(z) { t2 <- tr; t2$mu[lv] <- z[1:K]; p2 <- ref_Phi(t2, eta, z[K + 1], cfg$C)
        c(p2$Tminus$mu[p2$Tminus$left < 0], p2$Trho$mu[p2$Trho$left < 0]) }
      z0 <- c(tr$mu[lv], v); J <- sapply(seq_len(K + 1), function(i) { e <- numeric(K + 1); e[i] <- 1e-6; (fmap(z0 + e) - fmap(z0)) / 1e-6 })
      expect_equal(abs(det(J)), 1, tolerance = 1e-6)
    }
  }
})
