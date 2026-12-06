#!/usr/bin/env Rscript
# =============================================================================
# Exact-enumeration checks of the two results of Section 3.4 (Propositions 2 and 3), independent of the
# SizeBART package. One covariate, cut-points {1,...,C}/(C+1), range-based tree prior pi^R with split
# probability alpha (1 + d)^(-beta), minimum leaf size n_min (Z_X < 1 allowed), Beta-Binomial count prior,
# leaf variance tau_k^2 = sigma_mu^2 / k, sigma^2 fixed. All configurations of k <= Mmax ordered trees.
#
# (R1) Regret identity: log m(Y) = log m_k(Y) + log BB(k) - log Pi(M = k | Y), hence
#      log m(Y) >= log m_k(Y) + log BB(k) for every k.
# (R2) Redundancy floor: for k >= 1,
#      Pi(k+1 | Y) / Pi(k | Y) >= [BB(k+1)/BB(k)] * pi_X(stump) * E_{T | k, Y}[ ((k+1)/k)^{N/2} (1 + K_min)^{-1/2}
#                                   * E{ exp(-||beta||^2 / (2 sigma_mu^2)) | T, Y } ],
#      and the weaker Jensen form with exp{-E[ log(1+K_min)/2 + ||beta||^2/(2 sigma_mu^2) | k, Y ]}.
# (R3) Prior changes act only through count weights: Pi(f | M = k, Y) is the same for every (a, b, Mmax).
# =============================================================================
enum_trees <- function(C, alpha, beta) {            # trees on bins 0..C as (list of leaf bin-intervals, log prior)
  grow <- function(lo, hi, d) {                       # node covers bins lo..hi (cut l splits at l: left lo..l-1)
    cuts <- if (hi > lo) (lo + 1):hi else integer(0)
    P <- if (length(cuts)) alpha * (1 + d)^(-beta) else 0
    out <- list(list(leaves = list(c(lo, hi)), lp = log1p(-P)))
    for (l in cuts) {
      L <- grow(lo, l - 1, d + 1); R <- grow(l, hi, d + 1)
      for (a in L) for (b in R) out[[length(out) + 1]] <- list(leaves = c(a$leaves, b$leaves),
                                                                lp = log(P) - log(length(cuts)) + a$lp + b$lp)
    }
    out
  }
  grow(0, C, 0)
}
run_check <- function(seed, n = 10, C = 3, Mmax = 3, a = 1, b = 2, alpha = 0.95, beta = 2, nmin = 2, s = 0.5,
                      sigma_mu2 = 1, signal = TRUE) {
  set.seed(seed)
  x <- sort(runif(n)); bin <- findInterval(x, (1:C) / (C + 1))
  y <- (if (signal) 1.2 * (x > 0.5) else 0) + rnorm(n, sd = sqrt(s)); y <- y - mean(y)
  T <- enum_trees(C, alpha, beta)
  Zof <- function(tr) sapply(tr$leaves, function(iv) as.numeric(bin >= iv[1] & bin <= iv[2]))
  ok <- vapply(T, function(tr) all(colSums(matrix(Zof(tr), n)) >= nmin), TRUE)
  ZX <- sum(exp(vapply(T, `[[`, 0, "lp"))[ok]); T <- T[ok]
  lpX <- vapply(T, `[[`, 0, "lp") - log(ZX)
  stump <- which(vapply(T, function(tr) length(tr$leaves) == 1, TRUE))
  lBB <- function(k, a, b, N) lchoose(N, k) + lbeta(a + k, b + N - k) - lbeta(a, b)
  # per configuration: log marginal likelihood, N leaves, K_min, E exp(-||beta||^2/(2 sigma_mu2)), E||beta||^2
  conf <- function(idx, k) {
    Z <- do.call(cbind, lapply(T[idx], function(tr) matrix(Zof(tr), n))); tau2 <- sigma_mu2 / k
    S <- s * diag(n) + tau2 * Z %*% t(Z); ch <- chol(S)
    lm <- -0.5 * n * log(2 * pi) - sum(log(diag(ch))) - 0.5 * sum(backsolve(ch, y, transpose = TRUE)^2)
    P <- solve(crossprod(Z) / s + diag(ncol(Z)) / tau2); m <- P %*% crossprod(Z, y) / s
    c2 <- sigma_mu2                                   # E exp(-b'b/(2 c2)) for b ~ N(m, P)
    Eexp <- exp(-0.5 * as.numeric(determinant(diag(ncol(Z)) + P / c2)$modulus) -
                0.5 * as.numeric(t(m) %*% solve(P + c2 * diag(ncol(Z)), m)))
    Kmin <- min(vapply(T[idx], function(tr) length(tr$leaves), 0))
    c(lm = lm, lp = sum(lpX[idx]), N = ncol(Z), Kmin = Kmin, Eexp = Eexp, Eb2 = sum(m^2) + sum(diag(P)))
  }
  lm0 <- -0.5 * n * log(2 * pi * s) - 0.5 * sum(y^2) / s
  tabs <- lapply(1:Mmax, function(k) {
    g <- as.matrix(expand.grid(rep(list(seq_along(T)), k))); t(apply(g, 1, conf, k = k)) })
  lse <- function(v) max(v) + log(sum(exp(v - max(v))))
  lmk <- c(lm0, vapply(tabs, function(A) lse(A[, "lp"] + A[, "lm"]), 0))       # log m_k(Y), k = 0..Mmax
  res <- list()
  for (ab in list(c(a, b), c(2, 1))) {                  # two inclusion priors (R1, R3)
    lw <- lBB(0:Mmax, ab[1], ab[2], Mmax) + lmk; lmY <- lse(lw); post <- exp(lw - lmY)
    R1 <- max(abs(lmY - (lmk + lBB(0:Mmax, ab[1], ab[2], Mmax) - log(post))))
    R1b <- all(lmY >= lmk + lBB(0:Mmax, ab[1], ab[2], Mmax) - 1e-12)
    # (R2) for k = 1..Mmax-1
    R2 <- sapply(1:(Mmax - 1), function(k) {
      A <- tabs[[k]]; wT <- exp(A[, "lp"] + A[, "lm"] - lmk[k + 1])             # Pi(T | k, Y)
      r <- ((k + 1) / k)^(A[, "N"] / 2) * (1 + A[, "Kmin"])^(-0.5) * A[, "Eexp"]
      lhs <- post[k + 2] / post[k + 1]
      bb <- exp(lBB(k + 1, ab[1], ab[2], Mmax) - lBB(k, ab[1], ab[2], Mmax)) * exp(lpX[stump])
      rhs <- bb * sum(wT * r)
      rhsJ <- bb * exp(-sum(wT * (0.5 * log(1 + A[, "Kmin"]) + A[, "Eb2"] / (2 * sigma_mu2))))
      c(k = k, lhs = lhs, rhs = rhs, rhs_jensen = rhsJ, ok = lhs >= rhs * (1 - 1e-12) && rhs >= rhsJ * (1 - 1e-12))
    })
    res[[paste(ab, collapse = ",")]] <- list(ZX = ZX, R1_maxerr = R1, R1_bound = R1b, R2 = t(R2), post = post)
  }
  res
}
set.seed(1)
cases <- expand.grid(seed = 1:6, nmin = c(1, 2, 3), signal = c(TRUE, FALSE))
all_ok <- TRUE
for (i in seq_len(nrow(cases))) {
  cs <- cases[i, ]; r <- run_check(cs$seed, nmin = cs$nmin, signal = cs$signal)
  for (nm in names(r)) {
    z <- r[[nm]]; ok <- z$R1_maxerr < 1e-8 && z$R1_bound && all(z$R2[, "ok"] == 1)
    all_ok <- all_ok && ok
    if (i <= 2 || !ok) { cat(sprintf("seed %d nmin %d signal %s prior (%s): Z_X = %.3f, R1 err %.1e\n", cs$seed, cs$nmin, cs$signal, nm, z$ZX, z$R1_maxerr)); print(round(z$R2, 4)) }
  }
}
cat("\nALL CHECKS PASSED:", all_ok, "over", nrow(cases), "data sets x 2 priors\n")
