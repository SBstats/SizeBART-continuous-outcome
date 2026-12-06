# Exact posterior of the collapsed SizeBART target on a tiny problem, by full
# enumeration of all tree structures under the range-based prior pi^R
# (Eq. TreePriorR), truncation to A_X (Eq. TreePrior, with the normalising
# constant Z_X computed exactly), and all multisets of M <= Mmax trees, with
# sigma^2 integrated on a grid (or fixed).  Independent of the package's C++
# code (uses helper-reference.R only).

# every tree with pi^R > 0 (range-based availability; data-free)
enum_trees_all <- function(C) {
  rec <- function(lo, hi) {
    out <- list(list(var = -1L, cut = -1L, left = -1L, right = -1L))
    for (j in which(hi - lo - 1 >= 1)) for (l in (lo[j] + 1):(hi[j] - 1)) {
      hL <- hi; hL[j] <- l; lR <- lo; lR[j] <- l
      Ls <- rec(lo, hL); Rs <- rec(lR, hi)
      for (L in Ls) for (R in Rs) {
        nL <- length(L$var)
        shiftL <- function(v) ifelse(v >= 0, v + 1L, v)
        shiftR <- function(v) ifelse(v >= 0, v + 1L + nL, v)
        out[[length(out) + 1]] <- list(var = c(j - 1L, L$var, R$var), cut = c(l, L$cut, R$cut),
                                       left = c(1L, shiftL(L$left), shiftR(R$left)),
                                       right = c(1L + nL, shiftL(L$right), shiftR(R$right)))
      }
    }
    out
  }
  lapply(rec(rep(0L, length(C)), C + 1L), function(t) { t$mu <- rep(0, length(t$var)); t })
}
# valid trees, log pi^R, and Z_X = pi^R(A_X)
enum_trees <- function(cfg) {
  all <- enum_trees_all(cfg$C)
  lpR <- vapply(all, ref_logpiR, numeric(1), C = cfg$C, alpha = cfg$alpha, beta = cfg$beta)
  ok <- vapply(all, ref_valid, logical(1), Xb = cfg$Xb, nmin = cfg$nmin)
  list(trees = all[ok], lpR = lpR[ok], Z = sum(exp(lpR[ok])), total = sum(exp(lpR)), all = all, lpR_all = lpR, ok = ok)
}

# returns list(pM, Ef, Esig2, Z) for the collapsed target; Ms restricts M
# sigma_int2: prior variance of the intercept mu_0 (SizeBART >= 0.0.0 default: the range rule on y); NULL = no intercept
# (the model of SizeBART(intercept = FALSE)).  With the intercept, Yc ~ N(0, s2 I + tau2 Z Z' + sigma_int2 1 1').
enum_posterior <- function(cfg, Yc, ybar, tau_fixed = NULL, sigma2_fixed = NULL, Ms = 0:cfg$Mmax,
                           grid = exp(seq(log(0.005), log(30), length.out = 1500)), lik = TRUE,
                           sigma_int2 = (diff(range(Yc)) / 4)^2) {
  et <- enum_trees(cfg)
  trees <- et$trees
  lpi <- et$lpR - log(et$Z)                                       # log pi_X
  Zs <- lapply(trees, ref_Z, Xb = cfg$Xb)
  n <- length(Yc); nT <- length(trees)
  s2 <- if (is.null(sigma2_fixed)) grid else sigma2_fixed
  lprior_s2 <- if (is.null(sigma2_fixed))
    dgamma(1 / s2, cfg$nu / 2, cfg$nu * cfg$lambda / 2, log = TRUE) - 2 * log(s2) + log(s2) else 0  # d log s2 measure
  acc_w <- numeric(cfg$Mmax + 1); acc_f <- numeric(n); acc_s <- 0
  entries <- list()
  for (M in Ms) {
    combs <- if (M == 0) matrix(integer(0), 1, 0) else {
      g <- as.matrix(expand.grid(rep(list(seq_len(nT)), M)))
      g[apply(g, 1, function(r) all(diff(r) >= 0)), , drop = FALSE]
    }
    tau2 <- if (!is.null(tau_fixed)) tau_fixed else cfg$sigma_mu2 / max(M, 1)
    lbb <- ref_logBB(M, cfg$Mmax, cfg$a, cfg$b)
    for (r in seq_len(nrow(combs))) {
      ids <- combs[r, ]
      mult <- if (M == 0) 0 else lfactorial(M) - sum(lfactorial(table(ids)))   # ordered tuples
      if (!lik || (M == 0 && is.null(sigma_int2))) { lam <- rep(0, n); U <- diag(n) } else {
        Kf <- if (M == 0) matrix(0, n, n) else { Z <- do.call(cbind, Zs[ids]); tau2 * (Z %*% t(Z)) }   # prior cov of f
        if (!is.null(sigma_int2)) Kf <- Kf + sigma_int2                                                 # + mu_0
        e <- eigen(Kf, symmetric = TRUE); lam <- pmax(e$values, 0) / tau2; U <- e$vectors              # D = s2 + tau2 lam
      }
      uy <- drop(crossprod(U, Yc))
      D <- outer(s2, tau2 * lam, "+")
      ll <- if (lik) -0.5 * rowSums(log(2 * pi * D)) - 0.5 * drop((1 / D) %*% uy^2) else rep(0, length(s2))
      lw <- lbb + sum(lpi[ids]) + mult + ll + lprior_s2
      entries[[length(entries) + 1]] <- list(M = M, lw = lw, U = U, uy = uy, lam = lam, tau2 = tau2)
    }
  }
  mx <- max(vapply(entries, function(e) max(e$lw), numeric(1)))
  tot <- 0
  for (e in entries) {
    w <- exp(e$lw - mx); tot <- tot + sum(w)
    acc_w[e$M + 1] <- acc_w[e$M + 1] + sum(w)
    acc_s <- acc_s + sum(w * s2)
    if ((e$M > 0 || !is.null(sigma_int2)) && lik) {
      shr <- (e$tau2 * e$lam) / t(outer(s2, e$tau2 * e$lam, "+"))
      acc_f <- acc_f + drop(e$U %*% (drop(shr %*% w) * e$uy))
    }
  }
  list(pM = acc_w / tot, Ef = acc_f / tot + ybar, Esig2 = acc_s / tot, ntrees = nT, Z = et$Z)
}

enum_cfg <- function(n = 8, nmin = 2, Mmax = 3, a = 1.5, b = 2, sigma_mu2 = 2, nu = 3, lambda = 0.3) {
  x <- (seq_len(n)) / (n + 1)
  X <- matrix(x, n, 1)
  cuts <- SizeBART:::ts_cutpoints(X, "data", C = 100)
  Xb <- SizeBART:::ts_bin(X, cuts)
  list(X = X, Xb = Xb, C = vapply(cuts, length, integer(1)), nmin = nmin, alpha = 0.95, beta = 2,
       Mmax = Mmax, a = a, b = b, sigma_mu2 = sigma_mu2, nu = nu, lambda = lambda)
}
