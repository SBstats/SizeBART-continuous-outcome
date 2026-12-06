# Independent pure-R reference implementation of the SizeBART target and of
# every proposal density, by brute force:
#   * range-based availability (Eq. TreePriorR): the rules available at a node
#     are those strictly inside the cut-point range left by its ancestors;
#   * truncation to A_X (Eq. TreePrior): every leaf holds >= n_min observations;
#   * the unnormalised prior pi^R(T) 1{T in A_X} is used throughout, so that the
#     reference log ratios are exactly the r's of App C (the factor 1/Z_X is
#     handled by the auxiliary counts G and never enters an r);
#   * leaf-integrated likelihoods by dense multivariate-normal densities,
#     conjugate leaf laws by dense linear algebra.
# Nothing here calls the package's C++ code.
#
# Tree spec (shared with the C++ test hooks): list(var, cut, left, right, mu),
# node 1 (R index) is the root; var is 0-based; left/right are 0-based child
# indices (-1 for a leaf); mu is used at leaves only.

ref_parent <- function(spec) {
  pa <- rep(0L, length(spec$var))
  for (k in seq_along(spec$var)) if (spec$left[k] >= 0) { pa[spec$left[k] + 1L] <- k; pa[spec$right[k] + 1L] <- k }
  pa
}
# cut-point index range (lo, hi) of covariate j (0-based) at node k (R index)
ref_range <- function(spec, k, j, C, pa = ref_parent(spec)) {
  lo <- 0L; hi <- C[j + 1L] + 1L
  a <- k
  while (pa[a] > 0) {
    p <- pa[a]
    if (spec$var[p] == j) {
      if (spec$left[p] + 1L == a) hi <- min(hi, spec$cut[p]) else lo <- max(lo, spec$cut[p])
    }
    a <- p
  }
  c(lo, hi)
}
# available rules (j, l) at node k: lo < l < hi, by enumeration
ref_avail_node <- function(spec, k, C, pa = ref_parent(spec)) {
  out <- NULL
  for (j in seq_along(C) - 1L) {
    if (C[j + 1L] == 0) next
    r <- ref_range(spec, k, j, C, pa)
    for (l in seq_len(C[j + 1L])) if (r[1] < l && l < r[2]) out <- rbind(out, c(j, l))
  }
  out
}
ref_divides <- function(spec, k, j, l, C, pa = ref_parent(spec)) {
  r <- ref_range(spec, k, j, C, pa); r[1] < l && l < r[2]
}
ref_side <- function(spec, k, j, l, C, pa = ref_parent(spec)) {   # 0 = left, 1 = right
  r <- ref_range(spec, k, j, C, pa); if (r[2] <= l) 0L else 1L
}

# observation sets and depths of all nodes
ref_nodes <- function(spec, Xb) {
  K <- length(spec$var)
  sets <- vector("list", K); depth <- integer(K)
  sets[[1]] <- seq_len(nrow(Xb)); depth[1] <- 0L
  stack <- 1L
  while (length(stack)) {
    k <- stack[1]; stack <- stack[-1]
    if (spec$left[k] >= 0) {
      a <- spec$left[k] + 1L; b <- spec$right[k] + 1L
      go <- Xb[sets[[k]], spec$var[k] + 1L] < spec$cut[k]
      sets[[a]] <- sets[[k]][go]; sets[[b]] <- sets[[k]][!go]
      depth[a] <- depth[b] <- depth[k] + 1L
      stack <- c(stack, a, b)
    }
  }
  list(sets = sets, depth = depth, leaf = which(spec$left < 0))
}
ref_depths <- function(spec) {
  d <- integer(length(spec$var)); stack <- 1L
  while (length(stack)) { k <- stack[1]; stack <- stack[-1]
    if (spec$left[k] >= 0) { for (c in c(spec$left[k], spec$right[k]) + 1L) { d[c] <- d[k] + 1L; stack <- c(stack, c) } } }
  d
}

# log pi^R(T) of Eq. TreePriorR (data-free)
ref_logpiR <- function(spec, C, alpha, beta) {
  pa <- ref_parent(spec); dep <- ref_depths(spec)
  lp <- 0
  for (k in seq_along(spec$var)) {
    av <- ref_avail_node(spec, k, C, pa)
    Pk <- if (!is.null(av)) alpha * (1 + dep[k])^(-beta) else 0
    if (spec$left[k] >= 0) {
      if (is.null(av) || !any(av[, 1] == spec$var[k] & av[, 2] == spec$cut[k])) return(-Inf)
      nV <- length(unique(av[, 1])); nC <- sum(av[, 1] == spec$var[k])
      lp <- lp + log(Pk) - log(nV) - log(nC)
    } else lp <- lp + log1p(-Pk)
  }
  lp
}
ref_valid <- function(spec, Xb, nmin) {
  nd <- ref_nodes(spec, Xb)
  all(vapply(nd$leaf, function(k) length(nd$sets[[k]]) >= nmin, logical(1)))
}
# log of pi^R(T) 1{T in A_X}  (the tree factor of every r in App C)
ref_logpiX <- function(spec, Xb, C, nmin, alpha, beta) {
  if (!ref_valid(spec, Xb, nmin)) return(-Inf)
  ref_logpiR(spec, C, alpha, beta)
}

ref_Z <- function(spec, Xb) {
  nd <- ref_nodes(spec, Xb)
  Z <- matrix(0, nrow(Xb), length(nd$leaf))
  for (t in seq_along(nd$leaf)) Z[nd$sets[[nd$leaf[t]]], t] <- 1
  Z
}
ref_fit <- function(spec, Xb) drop(ref_Z(spec, Xb) %*% spec$mu[spec$left < 0])

ref_ldmvn <- function(v, Sig) {
  L <- chol(Sig)
  z <- backsolve(L, v, transpose = TRUE)
  -0.5 * length(v) * log(2 * pi) - sum(log(diag(L))) - 0.5 * sum(z^2)
}
ref_logml <- function(v, Z, tau2, s2) ref_ldmvn(v, s2 * diag(length(v)) + tau2 * Z %*% t(Z))
ref_logPsi <- function(v, Z, tau2, s2) ref_logml(v, Z, tau2, s2) - sum(dnorm(v, 0, sqrt(s2), log = TRUE))
ref_lq_leaf <- function(beta, v, Z, tau2, s2) {
  A <- crossprod(Z) / s2 + diag(ncol(Z)) / tau2
  V <- solve(A); m <- V %*% crossprod(Z, v) / s2
  ref_ldmvn(beta - drop(m), V)
}

ref_logBB <- function(M, Mmax, a, b) lchoose(Mmax, M) + lbeta(a + M, b + Mmax - M) - lbeta(a, b)

# log of Eq. (CollapsedTarget) with pi_X replaced by pi^R 1{A_X} (up to the
# sigma^2 prior, which no move changes)
ref_logtarget <- function(trees, Yc, s2, cfg, tau_fixed = NULL) {
  M <- length(trees)
  tau2 <- if (is.null(tau_fixed)) cfg$sigma_mu2 / max(M, 1) else tau_fixed
  f <- numeric(length(Yc)); lp <- ref_logBB(M, cfg$Mmax, cfg$a, cfg$b)
  for (tr in trees) {
    lp <- lp + ref_logpiX(tr, cfg$Xb, cfg$C, cfg$nmin, cfg$alpha, cfg$beta) +
      sum(dnorm(tr$mu[tr$left < 0], 0, sqrt(tau2), log = TRUE))
    f <- f + ref_fit(tr, cfg$Xb)
  }
  lp + sum(dnorm(Yc - f, 0, sqrt(s2), log = TRUE))
}
ref_logtarget_tau <- function(trees, Yc, s2, cfg, tau2) ref_logtarget(trees, Yc, s2, cfg, tau_fixed = tau2)

ref_resid <- function(trees, Yc, Xb) {
  f <- numeric(length(Yc)); for (tr in trees) f <- f + ref_fit(tr, Xb); Yc - f
}
ref_growable_leaves <- function(spec, cfg) {
  pa <- ref_parent(spec)
  lv <- which(spec$left < 0)
  lv[vapply(lv, function(k) !is.null(ref_avail_node(spec, k, cfg$C, pa)), logical(1))]
}
ref_Nset <- function(spec) {
  int <- which(spec$left >= 0)
  int[spec$left[spec$left[int] + 1L] < 0 & spec$left[spec$right[int] + 1L] < 0]
}
ref_is_stump <- function(spec) spec$left[1] < 0
ref_is_single <- function(spec) !ref_is_stump(spec) && all(spec$left[c(spec$left[1], spec$right[1]) + 1L] < 0)
ref_stump <- function(mu = 0) list(var = -1L, cut = -1L, left = -1L, right = -1L, mu = mu)
ref_single <- function(j, l, mu = c(0, 0)) list(var = c(j, -1L, -1L), cut = c(l, -1L, -1L), left = c(1L, -1L, -1L),
                                             right = c(2L, -1L, -1L), mu = c(0, mu))

ref_grow_spec <- function(spec, k, j0, l, mu = c(0, 0)) {
  K <- length(spec$var)
  spec$var[k] <- j0; spec$cut[k] <- l; spec$left[k] <- K; spec$right[k] <- K + 1L
  spec$var <- c(spec$var, -1L, -1L); spec$cut <- c(spec$cut, -1L, -1L)
  spec$left <- c(spec$left, -1L, -1L); spec$right <- c(spec$right, -1L, -1L)
  spec$mu <- c(spec$mu, mu)
  spec
}
# prune the nodes in S (R indices, each with two leaf children); returns the
# re-indexed spec and the old -> new index map (0 for removed nodes)
ref_prune_set <- function(spec, S) {
  kids <- unlist(lapply(S, function(k) c(spec$left[k], spec$right[k]) + 1L))
  for (k in S) { spec$left[k] <- -1L; spec$right[k] <- -1L; spec$var[k] <- -1L; spec$cut[k] <- -1L }
  keep <- setdiff(seq_along(spec$var), kids)
  newid <- rep(-1L, length(spec$var)); newid[keep] <- seq_along(keep) - 1L
  out <- lapply(spec, function(v) v[keep])
  remap <- function(v) { w <- v; w[v >= 0] <- newid[v[v >= 0] + 1L]; w }
  out$left <- remap(out$left); out$right <- remap(out$right)
  list(spec = out, map = newid + 1L)
}
ref_prune_spec <- function(spec, k) ref_prune_set(spec, k)$spec

ref_rho <- function(spec, cfg) if (ref_is_stump(spec)) c(1, 0, 0, 0) else cfg$rho
ref_logcond <- function(spec, Rm, tau2, cfg) {
  ref_logpiX(spec, cfg$Xb, cfg$C, cfg$nmin, cfg$alpha, cfg$beta) + ref_logml(Rm, ref_Z(spec, cfg$Xb), tau2, cfg$s2)
}
ref_rule_prob <- function(spec, k, j0, l, cfg) {  # 1/(|V||C_j|) at node k
  av <- ref_avail_node(spec, k, cfg$C)
  if (is.null(av) || !any(av[, 1] == j0 & av[, 2] == l)) return(0)
  1 / (length(unique(av[, 1])) * sum(av[, 1] == j0))
}
ref_grow <- function(trees, m, k, j0, l, Yc, cfg) {
  M <- length(trees); tau2 <- cfg$sigma_mu2 / M
  Rm <- ref_resid(trees[-m], Yc, cfg$Xb)
  T0 <- trees[[m]]; T1 <- ref_grow_spec(T0, k, j0, l)
  qf <- ref_rho(T0, cfg)[1] / length(ref_growable_leaves(T0, cfg)) * ref_rule_prob(T0, k, j0, l, cfg)
  qr <- ref_rho(T1, cfg)[2] / length(ref_Nset(T1))
  ref_logcond(T1, Rm, tau2, cfg) - ref_logcond(T0, Rm, tau2, cfg) + log(qr) - log(qf)
}
ref_prune <- function(trees, m, k, Yc, cfg) {
  M <- length(trees); tau2 <- cfg$sigma_mu2 / M
  Rm <- ref_resid(trees[-m], Yc, cfg$Xb)
  T0 <- trees[[m]]; pr <- ref_prune_set(T0, k); T1 <- pr$spec
  j0 <- T0$var[k]; l <- T0$cut[k]
  qf <- ref_rho(T0, cfg)[2] / length(ref_Nset(T0))
  qr <- ref_rho(T1, cfg)[1] / length(ref_growable_leaves(T1, cfg)) * ref_rule_prob(T1, pr$map[k], j0, l, cfg)
  ref_logcond(T1, Rm, tau2, cfg) - ref_logcond(T0, Rm, tau2, cfg) + log(qr) - log(qf)
}
ref_change <- function(trees, m, k, j0, l, Yc, cfg) {
  M <- length(trees); tau2 <- cfg$sigma_mu2 / M
  Rm <- ref_resid(trees[-m], Yc, cfg$Xb)
  T0 <- trees[[m]]; T1 <- T0; T1$var[k] <- j0; T1$cut[k] <- l
  qf <- ref_rho(T0, cfg)[3] / length(ref_Nset(T0)) * ref_rule_prob(T0, k, j0, l, cfg)
  qr <- ref_rho(T1, cfg)[3] / length(ref_Nset(T1)) * ref_rule_prob(T1, k, T0$var[k], T0$cut[k], cfg)
  ref_logcond(T1, Rm, tau2, cfg) - ref_logcond(T0, Rm, tau2, cfg) + log(qr) - log(qf)
}

# root rules R_0 (valid single-split trees), |V0|, |C_{j,0}| = C_j
ref_root_rules <- function(cfg) {
  out <- NULL
  for (j in seq_along(cfg$C) - 1L) for (l in seq_len(cfg$C[j + 1L])) {
    nl <- sum(cfg$Xb[, j + 1L] < l)
    if (nl >= cfg$nmin && nl <= nrow(cfg$Xb) - cfg$nmin) out <- rbind(out, c(j, l))
  }
  out
}
# q_T(T | R) of Eq. BirthProposal (prior component pi^R, informed q_S on R_0)
ref_qT <- function(spec, R, tau2, cfg) {
  piR <- exp(ref_logpiR(spec, cfg$C, cfg$alpha, cfg$beta))
  av <- ref_root_rules(cfg)
  if (is.null(av)) return(piR)
  nV0 <- sum(cfg$C >= 1)
  lxi <- apply(av, 1, function(r) ref_logPsi(R, ref_Z(ref_single(r[1], r[2]), cfg$Xb), tau2, cfg$s2) -
                 log(nV0) - log(cfg$C[r[1] + 1L]))
  qS <- 0
  if (ref_is_single(spec)) {
    w <- which(av[, 1] == spec$var[1] & av[, 2] == spec$cut[1])
    if (length(w)) qS <- exp(lxi[w] - max(lxi)) / sum(exp(lxi - max(lxi)))
  }
  cfg$omega * piR + (1 - cfg$omega) * qS
}
ref_rhob <- function(M, Mmax) if (M == 0) 1 else if (M >= Mmax) 0 else 0.5
ref_birth <- function(trees, Tstar, Yc, cfg, mustar = NULL) {
  M <- length(trees); tau2n <- cfg$sigma_mu2 / (M + 1)
  R <- ref_resid(trees, Yc, cfg$Xb)
  Zs <- ref_Z(Tstar, cfg$Xb)
  if (is.null(mustar)) mustar <- rnorm(ncol(Zs))
  Tstar$mu[Tstar$left < 0] <- mustar
  lt1 <- ref_logtarget(c(trees, list(Tstar)), Yc, cfg$s2, cfg)
  lt0 <- ref_logtarget(trees, Yc, cfg$s2, cfg)
  lt1 - lt0 + log(1 - ref_rhob(M + 1, cfg$Mmax)) - log(ref_rhob(M, cfg$Mmax)) -
    log(ref_qT(Tstar, R, tau2n, cfg)) - ref_lq_leaf(mustar, R, Zs, tau2n, cfg$s2)
}

ref_qp <- function(spec, cfg) cfg$omega_p * ref_is_stump(spec) + (1 - cfg$omega_p) * exp(ref_logpiR(spec, cfg$C, cfg$alpha, cfg$beta))
ref_pbirth <- function(trees, m, Tstar, Yc, cfg) {
  M <- length(trees); tau2n <- cfg$sigma_mu2 / (M + 1); tau2 <- cfg$sigma_mu2 / M
  Rm <- ref_resid(trees[-m], Yc, cfg$Xb)
  Zm <- ref_Z(trees[[m]], cfg$Xb); Zs <- ref_Z(Tstar, cfg$Xb)
  bet <- rnorm(ncol(Zm) + ncol(Zs))
  Tm1 <- trees[[m]]; Tm1$mu[Tm1$left < 0] <- bet[seq_len(ncol(Zm))]
  Ts1 <- Tstar; Ts1$mu[Ts1$left < 0] <- bet[-seq_len(ncol(Zm))]
  new <- trees; new[[m]] <- Tm1; new <- c(new, list(Ts1))
  lt1 <- ref_logtarget(new, Yc, cfg$s2, cfg); lt0 <- ref_logtarget(trees, Yc, cfg$s2, cfg)
  lq_rev <- ref_lq_leaf(trees[[m]]$mu[trees[[m]]$left < 0], Rm, Zm, tau2, cfg$s2)
  lq_fwd <- log(ref_qp(Tstar, cfg)) + ref_lq_leaf(bet, Rm, cbind(Zm, Zs), tau2n, cfg$s2)
  lt1 - lt0 + lq_rev - lq_fwd
}
ref_del_u <- function(trees, u) {
  Mp <- length(trees)
  if (u < Mp) trees[[u]] <- trees[[Mp]]
  trees[-Mp]
}
ref_pdeath <- function(trees, u, m, Yc, cfg) {
  Tu <- trees[[u]]
  xt <- ref_del_u(trees, u)
  xt[[m]]$mu[xt[[m]]$left < 0] <- rnorm(sum(xt[[m]]$left < 0))
  M <- length(xt); tau2n <- cfg$sigma_mu2 / (M + 1); tau2 <- cfg$sigma_mu2 / M
  Rm <- ref_resid(xt[-m], Yc, cfg$Xb)
  pm <- if (m == u) length(trees) else m
  Zm <- ref_Z(xt[[m]], cfg$Xb); Zs <- ref_Z(Tu, cfg$Xb)
  bet <- c(trees[[pm]]$mu[trees[[pm]]$left < 0], Tu$mu[Tu$left < 0])
  lt1 <- ref_logtarget(trees, Yc, cfg$s2, cfg); lt0 <- ref_logtarget(xt, Yc, cfg$s2, cfg)
  lq_rev <- ref_lq_leaf(xt[[m]]$mu[xt[[m]]$left < 0], Rm, Zm, tau2, cfg$s2)
  lq_fwd <- log(ref_qp(Tu, cfg)) + ref_lq_leaf(bet, Rm, cbind(Zm, Zs), tau2n, cfg$s2)
  -(lt1 - lt0 + lq_rev - lq_fwd)
}

# ---- graft--ungraft (App. C), literal definitions -----------------------------
# rules of the N(T) nodes
ref_Nrules <- function(spec) { N <- ref_Nset(spec); unique(cbind(spec$var[N], spec$cut[N])) }
# L_rho(T): leaves divided by rho
ref_Lrho <- function(spec, j, l, C) { pa <- ref_parent(spec); lv <- which(spec$left < 0)
  lv[vapply(lv, function(k) ref_divides(spec, k, j, l, C, pa), logical(1))] }
ref_Srho <- function(spec, j, l) { N <- ref_Nset(spec); N[spec$var[N] == j & spec$cut[N] == l] }
# F(T) = {rho : S_rho != {} and L_rho(prune_{S_rho}(T)) = S_rho}
ref_F <- function(spec, C) {
  rr <- ref_Nrules(spec); out <- NULL
  if (is.null(rr) || nrow(rr) == 0) return(out)
  for (q in seq_len(nrow(rr))) {
    S <- ref_Srho(spec, rr[q, 1], rr[q, 2])
    pr <- ref_prune_set(spec, S)
    L <- ref_Lrho(pr$spec, rr[q, 1], rr[q, 2], C)
    if (setequal(L, pr$map[S])) out <- rbind(out, rr[q, ])
  }
  out
}
ref_graft <- function(spec, j, l, C) {         # split every leaf divided by rho
  for (k in ref_Lrho(spec, j, l, C)) spec <- ref_grow_spec(spec, k, j, l)
  spec
}
# log r^G_M(x, m, rho) for the ungraft of tree m (1-based) by rho
ref_ungraft <- function(trees, m, j, l, Yc, cfg) {
  M <- length(trees); tau2n <- cfg$sigma_mu2 / (M + 1); tau2 <- cfg$sigma_mu2 / M
  Tm <- trees[[m]]
  F <- ref_F(Tm, cfg$C)
  stopifnot(any(F[, 1] == j & F[, 2] == l))
  pr <- ref_prune_set(Tm, ref_Srho(Tm, j, l)); Tminus <- pr$spec
  Trho <- ref_single(j, l)
  Rm <- ref_resid(trees[-m], Yc, cfg$Xb)
  Zm <- ref_Z(Tm, cfg$Xb); Za <- ref_Z(Tminus, cfg$Xb); Zb <- ref_Z(Trho, cfg$Xb)
  bet <- rnorm(ncol(Za) + ncol(Zb))
  Tminus$mu[Tminus$left < 0] <- bet[seq_len(ncol(Za))]; Trho$mu[Trho$left < 0] <- bet[-seq_len(ncol(Za))]
  new <- trees; new[[m]] <- Tminus; new <- c(new, list(Trho))
  ref_logtarget(new, Yc, cfg$s2, cfg) - ref_logtarget(trees, Yc, cfg$s2, cfg) + log(nrow(F)) +
    ref_lq_leaf(Tm$mu[Tm$left < 0], Rm, Zm, tau2, cfg$s2) - ref_lq_leaf(bet, Rm, cbind(Za, Zb), tau2n, cfg$s2)
}
# graft death from x' = trees: slot u (single-split), partner m (1-based, in
# del_u(x')); returns log r^G_M(x, m, rho) (the death uses its negative), or NA
# if (W1)-(W2) reject at once
ref_graftdeath <- function(trees, u, m, Yc, cfg) {
  Tu <- trees[[u]]; if (!ref_is_single(Tu)) return(NA)
  j <- Tu$var[1]; l <- Tu$cut[1]
  xt <- ref_del_u(trees, u); Tminus <- xt[[m]]
  if (length(ref_Lrho(Tminus, j, l, cfg$C)) == 0 || length(ref_Srho(Tminus, j, l)) > 0) return(NA)
  Tg <- ref_graft(Tminus, j, l, cfg$C)
  if (!ref_valid(Tg, cfg$Xb, cfg$nmin)) return(NA)
  Tg$mu[Tg$left < 0] <- rnorm(sum(Tg$left < 0))
  x <- xt; x[[m]] <- Tg
  ref_ungraft(x, m, j, l, Yc, cfg)
}

# ---- absorb--extract (App. C) --------------------------------------------------
# separable nodes: eta in N(T) whose rule divides no leaf other than its children
ref_Nsep <- function(spec, C) {
  pa <- ref_parent(spec); lv <- which(spec$left < 0)
  N <- ref_Nset(spec)
  N[vapply(N, function(e) {
    kids <- c(spec$left[e], spec$right[e]) + 1L
    !any(vapply(setdiff(lv, kids), function(k) ref_divides(spec, k, spec$var[e], spec$cut[e], C, pa), logical(1)))
  }, logical(1))]
}
# Phi of Lemma AE(c): returns partner T^{-eta} (with nu) and T_rho (with a)
ref_Phi <- function(spec, eta, v, C) {
  j <- spec$var[eta]; l <- spec$cut[eta]; pa <- ref_parent(spec)
  kL <- spec$left[eta] + 1L; kR <- spec$right[eta] + 1L
  Dl <- spec$mu[kR] - spec$mu[kL]
  a <- c(v, v + Dl)
  out <- spec
  for (k in which(spec$left < 0)) if (!(k %in% c(kL, kR))) out$mu[k] <- spec$mu[k] - a[ref_side(spec, k, j, l, C, pa) + 1L]
  out$mu[eta] <- spec$mu[kL] - v
  pr <- ref_prune_set(out, eta)
  list(Tminus = pr$spec, Trho = ref_single(j, l, a), map = pr$map)
}
ref_cvec <- function(spec, eta, C) {
  j <- spec$var[eta]; l <- spec$cut[eta]; pa <- ref_parent(spec)
  kL <- spec$left[eta] + 1L; kR <- spec$right[eta] + 1L; Dl <- spec$mu[kR] - spec$mu[kL]
  cc <- c(0, -Dl, spec$mu[kL])
  for (k in which(spec$left < 0)) if (!(k %in% c(kL, kR)))
    cc <- c(cc, spec$mu[k] - Dl * (ref_side(spec, k, j, l, C, pa) == 1L))
  cc
}
# log r^A_M(x, m, eta) for an extract of node eta (R index) of tree m, with the
# free constant v (the ratio must not depend on it)
ref_extract <- function(trees, m, eta, Yc, cfg, v = rnorm(1)) {
  M <- length(trees); tau2n <- cfg$sigma_mu2 / (M + 1)
  Tm <- trees[[m]]; K <- sum(Tm$left < 0)
  ns <- length(ref_Nsep(Tm, cfg$C)); stopifnot(eta %in% ref_Nsep(Tm, cfg$C))
  ph <- ref_Phi(Tm, eta, v, cfg$C)
  new <- trees; new[[m]] <- ph$Tminus; new <- c(new, list(ph$Trho))
  cc <- ref_cvec(Tm, eta, cfg$C)
  ref_logtarget(new, Yc, cfg$s2, cfg) - ref_logtarget(trees, Yc, cfg$s2, cfg) + log(ns) -
    dnorm(v, mean(cc), sqrt(tau2n / (K + 1)), log = TRUE)
}
# absorb from x' = trees: slot u (single-split), partner m (1-based in del_u);
# returns log r^A_M(x, m, eta), or NA if (A1)-(A2) reject at once
ref_absorb <- function(trees, u, m, Yc, cfg) {
  Tu <- trees[[u]]; if (!ref_is_single(Tu)) return(NA)
  j <- Tu$var[1]; l <- Tu$cut[1]; a <- Tu$mu[Tu$left < 0]
  xt <- ref_del_u(trees, u); Tm <- xt[[m]]
  L <- ref_Lrho(Tm, j, l, cfg$C); if (length(L) != 1) return(NA)
  Tg <- ref_graft(Tm, j, l, cfg$C)
  if (!ref_valid(Tg, cfg$Xb, cfg$nmin)) return(NA)
  pa <- ref_parent(Tm)
  for (k in which(Tm$left < 0)) if (k != L) Tg$mu[k] <- Tm$mu[k] + a[ref_side(Tm, k, j, l, cfg$C, pa) + 1L]
  kids <- c(Tg$left[L], Tg$right[L]) + 1L
  Tg$mu[kids] <- Tm$mu[L] + a
  x <- xt; x[[m]] <- Tg
  ref_extract(x, m, L, Yc, cfg, v = a[1])
}

# pure-R draw from pi^R (range-based branching process)
ref_draw_tree <- function(cfg) {
  e <- new.env()
  e$var <- integer(0); e$cut <- integer(0); e$left <- integer(0); e$right <- integer(0)
  rec <- function(lo, hi, d) {          # lo, hi: per-covariate range vectors
    k <- length(e$var) + 1L
    e$var[k] <- -1L; e$cut[k] <- -1L; e$left[k] <- -1L; e$right[k] <- -1L
    Vs <- which(hi - lo - 1 >= 1)
    if (length(Vs) && runif(1) < cfg$alpha * (1 + d)^(-cfg$beta)) {
      j <- Vs[sample.int(length(Vs), 1)]
      ls <- (lo[j] + 1):(hi[j] - 1); l <- ls[sample.int(length(ls), 1)]
      e$var[k] <- j - 1L; e$cut[k] <- l
      hL <- hi; hL[j] <- l; lR <- lo; lR[j] <- l
      e$left[k] <- length(e$var); rec(lo, hL, d + 1)
      e$right[k] <- length(e$var); rec(lR, hi, d + 1)
    }
    invisible(NULL)
  }
  rec(rep(0L, length(cfg$C)), cfg$C + 1L, 0)
  list(var = e$var, cut = e$cut, left = e$left, right = e$right, mu = rnorm(length(e$var)))
}
ref_nleaves <- function(spec) sum(spec$left < 0)

# ---- shared test configuration -------------------------------------------------
ref_make_cfg <- function(n = 40, p = 2, ncut = 6, nmin = 3, seed = 1, Mmax = 6,
                         a = 1, b = 2, sigma_mu2 = 1.3, s2 = 0.7, X = NULL) {
  set.seed(seed)
  if (is.null(X)) X <- matrix(runif(n * p), n, p)
  n <- nrow(X); p <- ncol(X)
  cuts <- SizeBART:::ts_cutpoints(X, "data", C = ncut)
  C <- vapply(cuts, length, integer(1))
  dat <- SizeBART:::ts_prepare_data(X, NULL, cuts, nmin, 0.95, 2, compress = FALSE)
  cfg <- list(X = X, Xb = dat$Xb, C = C, nmin = nmin, alpha = 0.95, beta = 2, Mmax = Mmax,
              a = a, b = b, sigma_mu2 = sigma_mu2, s2 = s2, rho = c(0.25, 0.25, 0.1, 0.4),
              omega = 0.5, omega_p = 0.5, cuts = cuts)
  dat$Yc <- NULL; dat$labels <- NULL; dat$first <- NULL
  cfg$data <- dat
  cfg$params <- SizeBART:::ts_params(Mmax, a, b, 0.95, 2, sigma_mu2, 3, 0.5,
                                   control = SizeBART::SizeBART_control())
  cfg
}
cpp_ratio <- function(cfg, trees, Yc, move, params = cfg$params, G = NULL) {
  SizeBART:::.ts_test_ratio(cfg$data, params, list(Yc = Yc, trees = trees, sigma2 = cfg$s2, G = G), move)
}
cpp_scan <- function(cfg, trees, Yc, move, params = cfg$params) {
  SizeBART:::.ts_test_scan(cfg$data, params, list(Yc = Yc, trees = trees, sigma2 = cfg$s2, G = NULL), move)
}
# random valid tree from pi^R with at least `minleaf` leaves
ref_rand_tree <- function(cfg, minleaf = 1, maxtry = 5000) {
  for (t in seq_len(maxtry)) {
    tr <- ref_draw_tree(cfg)
    if (ref_nleaves(tr) >= minleaf && ref_valid(tr, cfg$Xb, cfg$nmin)) return(tr)
  }
  stop("could not draw tree")
}

# ---- in-scan partner-stump moves (App. C), by brute force --------------------
ref_sbirth <- function(trees, m, Yc, cfg, tau_fixed = NULL) {
  M <- length(trees)
  tau2n <- if (is.null(tau_fixed)) cfg$sigma_mu2 / (M + 1) else tau_fixed
  tau2 <- if (is.null(tau_fixed)) cfg$sigma_mu2 / M else tau_fixed
  Rm <- ref_resid(trees[-m], Yc, cfg$Xb)
  Zm <- ref_Z(trees[[m]], cfg$Xb); Z1 <- matrix(1, nrow(cfg$Xb), 1)
  bet <- rnorm(ncol(Zm) + 1)
  Tm1 <- trees[[m]]; Tm1$mu[Tm1$left < 0] <- bet[seq_len(ncol(Zm))]
  new <- trees; new[[m]] <- Tm1; new <- c(new, list(ref_stump(bet[ncol(Zm) + 1])))
  lt <- function(tr) ref_logtarget(tr, Yc, cfg$s2, cfg, tau_fixed = tau_fixed)
  lt(new) - lt(trees) +
    ref_lq_leaf(trees[[m]]$mu[trees[[m]]$left < 0], Rm, Zm, tau2, cfg$s2) -
    ref_lq_leaf(bet, Rm, cbind(Zm, Z1), tau2n, cfg$s2)
}
ref_sdeath <- function(trees, u, m, Yc, cfg) {
  stopifnot(ref_is_stump(trees[[u]]))
  Mp <- length(trees); xt <- ref_del_u(trees, u)
  xt[[m]]$mu[xt[[m]]$left < 0] <- rnorm(sum(xt[[m]]$left < 0))
  M <- length(xt); tau2n <- cfg$sigma_mu2 / (M + 1); tau2 <- cfg$sigma_mu2 / M
  pm <- if (m == u) Mp else m
  Rm <- ref_resid(xt[-m], Yc, cfg$Xb)
  Zm <- ref_Z(xt[[m]], cfg$Xb); Z1 <- matrix(1, nrow(cfg$Xb), 1)
  bet <- c(trees[[pm]]$mu[trees[[pm]]$left < 0], trees[[u]]$mu)
  ref_logtarget(trees, Yc, cfg$s2, cfg) - ref_logtarget(xt, Yc, cfg$s2, cfg) +
    ref_lq_leaf(xt[[m]]$mu[xt[[m]]$left < 0], Rm, Zm, tau2, cfg$s2) -
    ref_lq_leaf(bet, Rm, cbind(Zm, Z1), tau2n, cfg$s2)
}

# ---- shared test helpers ------------------------------------------------------
make_state <- function(cfg, M, minleaf = 1) {
  trees <- lapply(seq_len(M), function(m) ref_rand_tree(cfg, minleaf = if (m == 1) minleaf else 1))
  f <- numeric(nrow(cfg$Xb)); for (tr in trees) f <- f + ref_fit(tr, cfg$Xb)
  Yc <- f + sin(4 * cfg$X[, 1]) + rnorm(nrow(cfg$Xb), sd = sqrt(cfg$s2))
  list(trees = trees, Yc = Yc)
}
bm_se <- function(x, nb = 50) {            # batch-means standard error
  m <- floor(length(x) / nb); x <- x[seq_len(m * nb)]
  sd(colMeans(matrix(x, m))) / sqrt(nb)
}
