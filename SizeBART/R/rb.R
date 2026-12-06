# Rao--Blackwellised probability function of M_eff (App. C of the paper):
# truncation to K_RB by the minimum count c_RB, and batch-jackknife standard
# errors.  Pure post-processing of the per-batch accumulators returned by the
# compiled sampler; it does not affect the chain.

# groups of App. C, in the order of the C++ enum (RB_SCAN, RB_BD, RB_PART, RB_AE)
.ts_rb_groups <- c("scan", "bd", "partner", "ae")

#' @keywords internal
#' @noRd
ts_rb_mask <- function(groups) {
  g <- match(groups, .ts_rb_groups)
  if (anyNA(g)) stop("unknown RB group: ", paste(groups[is.na(g)], collapse = ", "), call. = FALSE)
  as.integer(sum(2^(unique(g) - 1)))
}

# ratio estimates rho-hat(k) = P(k+1)/P(k), k = 0..Mmax-1, from accumulators
# summed over a set of batches.  Sk: logical matrix (groups x levels 0..Mmax-1)
# of admissible groups (held at the full-run values in the jackknife).
ts_rb_ratios <- function(Sb, nb, Sd, nd, Sk, w, rhob, rhod) {
  K <- ncol(Sk)                           # levels 0..K-1 (K = Mmax); column k <-> level k - 1
  b <- seq_len(K); d <- b + 1L
  use <- Sk & nb[, b, drop = FALSE] > 0 & nd[, d, drop = FALSE] > 0
  B <- ifelse(use, w[, b, drop = FALSE] * rhob[, b, drop = FALSE] * Sb[, b, drop = FALSE] / pmax(nb[, b, drop = FALSE], 1), 0)
  D <- ifelse(use, w[, b, drop = FALSE] * rhod[, d, drop = FALSE] * Sd[, d, drop = FALSE] / pmax(nd[, d, drop = FALSE], 1), 0)
  num <- colSums(B); den <- colSums(D)
  ifelse(colSums(use) > 0 & num > 0 & den > 0, num / den, NA_real_)
}

# probability function on levels 0..Mmax from ratios, supported on the
# consecutive levels klo..khi containing khat (0-based levels)
ts_rb_pmf <- function(ratio, khat, klo, khi, Mmax) {
  lp <- rep(-Inf, Mmax + 1); lp[khat + 1] <- 0
  if (khi > khat) for (k in khat:(khi - 1)) lp[k + 2] <- lp[k + 1] + log(ratio[k + 1])
  if (klo < khat) for (k in (khat - 1):klo) lp[k + 1] <- lp[k + 2] - log(ratio[k + 1])
  p <- exp(lp - max(lp)); p / sum(p)
}

# maximal run of defined ratios around khat: returns c(klo, khi)
ts_rb_run <- function(ratio, khat, Mmax, allowed = rep(TRUE, Mmax)) {
  ok <- !is.na(ratio) & allowed
  khi <- khat; while (khi < Mmax && ok[khi + 1]) khi <- khi + 1
  klo <- khat; while (klo > 0 && ok[klo]) klo <- klo - 1
  c(klo, khi)
}

#' @keywords internal
#' @noRd
ts_rb_estimate <- function(acc, M_post, params, c.RB = 25L) {
  Mmax <- params$Mmax; L <- Mmax + 2L; NB <- acc$N_RB; bRB <- acc$b_RB
  G <- length(.ts_rb_groups)
  inG <- bitwAnd(acc$mask, 2L^(seq_len(G) - 1L)) > 0
  eps <- params$eps_p
  lev <- 0:(Mmax + 1)
  # weights w_g(k) and birth / death probabilities rho^b_g(k), rho^d_g(k)
  w <- rbind(scan = (1 - eps) * params$H_S * lev, bd = rep(params$H, L),
             partner = rep((1 - eps) * params$H_p, L), ae = rep((1 - eps) * params$H_A, L))
  rbBD <- ifelse(lev == 0, 1, ifelse(lev >= Mmax, 0, 0.5))
  rhob <- rbind(0.5 + 0 * lev, rbBD, 0.5 + 0 * lev, 0.5 + 0 * lev)
  rhod <- 1 - rhob
  sumb <- function(a, drop = NULL) {
    keep <- setdiff(seq_len(NB), drop)
    matrix(rowSums(a[, , keep, drop = FALSE], dims = 2), G, L)
  }
  Sb <- sumb(acc$S_b); nb <- sumb(acc$n_b); vb <- sumb(acc$v_b)
  Sd <- sumb(acc$S_d); nd <- sumb(acc$n_d); vd <- sumb(acc$v_d)
  # admissible groups S_k (levels 0..Mmax-1): v^b_g(k) >= c_RB and v^d_g(k+1) >= c_RB
  Sk <- inG & (vb[, 1:Mmax, drop = FALSE] >= c.RB) & (vd[, 2:(Mmax + 1), drop = FALSE] >= c.RB)
  Sk <- matrix(Sk, G, Mmax)
  vis <- colSums(vb[inG, 1:(Mmax + 1), drop = FALSE] + vd[inG, 1:(Mmax + 1), drop = FALSE])
  # visit frequencies over all post-burn-in sweeps, in the same batches
  vf <- tabulate(M_post + 1L, Mmax + 1L) / max(1, length(M_post))
  batch <- if (length(M_post)) ((seq_along(M_post) - 1L) %/% bRB) + 1L else integer(0)
  cb <- matrix(0, NB, Mmax + 1L)             # visit counts per batch
  if (length(M_post)) { tb <- table(factor(batch, seq_len(NB)), factor(M_post, 0:Mmax)); cb[] <- tb }
  tot <- colSums(cb)
  vfb <- t(vapply(seq_len(NB), function(b) { x <- tot - cb[b, ]; x / max(1, sum(x)) }, numeric(Mmax + 1)))
  if (NB == 1) vfb <- matrix(vfb, 1)
  empty <- list(pmf = NULL, pmf_jack = NULL, K_RB = c(NA, NA), k_hat = NA, q_out = NA,
                visits = vf, visits_jack = vfb, N_RB = NB, b_RB = bRB, c_RB = c.RB,
                groups = .ts_rb_groups[inG], jack_truncated = NA, accumulators = acc)
  if (all(vis == 0)) return(empty)
  khat <- which.max(vis) - 1L
  ratio <- ts_rb_ratios(Sb, nb, Sd, nd, Sk, w, rhob, rhod)
  K <- ts_rb_run(ratio, khat, Mmax)
  pmf <- ts_rb_pmf(ratio, khat, K[1], K[2], Mmax)
  # batch jackknife: khat, K_RB and S_k held at their full-run values; a group
  # whose count becomes zero is dropped in that delete-one estimate only.  If a
  # delete-one ratio inside K_RB is undefined (every admissible group lost its
  # count at that level), the delete-one support stops there (the rule that
  # sets p-hat = 0 outside K_RB); such replicates are counted in jack_truncated.
  ntr <- 0L
  pj <- t(vapply(seq_len(NB), function(b) {
    r <- ts_rb_ratios(sumb(acc$S_b, b), sumb(acc$n_b, b), sumb(acc$S_d, b), sumb(acc$n_d, b), Sk, w, rhob, rhod)
    allowed <- seq_len(Mmax) - 1L >= K[1] & seq_len(Mmax) - 1L < K[2]
    Kb <- ts_rb_run(r, khat, Mmax, allowed)
    if (!identical(Kb, K)) ntr <<- ntr + 1L
    ts_rb_pmf(r, khat, Kb[1], Kb[2], Mmax)
  }, numeric(Mmax + 1)))
  if (NB == 1) pj <- matrix(pj, 1)
  inK <- (0:Mmax) >= K[1] & (0:Mmax) <= K[2]
  empty$pmf <- pmf; empty$pmf_jack <- pj; empty$K_RB <- K; empty$k_hat <- khat
  empty$q_out <- sum(vf[!inK]); empty$ratio <- ratio; empty$jack_truncated <- ntr
  empty$pmf_se <- ts_jack_se(pj)
  empty
}

ts_jack_se <- function(th) {        # th: N_RB x d matrix of delete-one values
  th <- as.matrix(th); N <- nrow(th)
  if (N < 2) return(rep(NA_real_, ncol(th)))
  sqrt((N - 1) / N * colSums(sweep(th, 2, colMeans(th))^2))
}

#' Posterior summaries of M_eff with Monte Carlo standard errors
#'
#' Summaries of the posterior of \eqn{M_{\mathrm{eff}}} from the truncated
#' Rao--Blackwellised probability function (App. C) and from the visit
#' frequencies of the post-burn-in sweeps, each with its batch-jackknife
#' standard error over the same \eqn{N_{\mathrm{RB}}} batches of
#' \eqn{b_{\mathrm{RB}}} sweeps (for a mean of the visits this is the
#' batch-means standard error). The Rao--Blackwellised values estimate
#' \eqn{\Pr(M = k \mid Y, M \in \mathcal{K}_{\mathrm{RB}})}; a tail
#' probability with \eqn{c \ge k_+} is reported from the visits only. Both
#' standard errors are optimistic when the autocorrelation time of \eqn{M} is
#' not small compared with \eqn{b_{\mathrm{RB}}} (App. C), so they are lower
#' bounds for a single fit.
#' @param fit A \code{SizeBART} fit with \code{control$rb = TRUE} (the default).
#' @param c Thresholds for the tail probabilities \eqn{\Pr(M_{\mathrm{eff}} > c \mid Y)}.
#' @param window Optional \code{c(from, to)}: post-burn-in sweeps \code{from + 1}
#'   to \code{to}, both multiples of \code{rb.b}; the summaries then use only the
#'   accumulator batches and visits of that window (for late-window stability checks).
#' @return A data frame with one row per summary: estimate and MCSE from the
#'   Rao--Blackwellised function (\code{rb}, \code{rb_se}) and from the visits
#'   (\code{visit}, \code{visit_se}); attributes \code{K_RB}, \code{q_out}.
#' @export
SizeBART_meff <- function(fit, c = NULL, window = NULL) {
  rb <- fit$rb
  if (is.null(rb)) stop("the fit has no Rao--Blackwell accumulators (control$rb = FALSE)", call. = FALSE)
  if (!is.null(window)) rb <- ts_rb_window(fit, window)
  k <- seq_along(rb$visits) - 1L
  fns <- list(mean = function(p) sum(k * p), sd = function(p) sqrt(max(0, sum(k^2 * p) - sum(k * p)^2)))
  for (cc in c) fns[[sprintf("P(M>%g)", cc)]] <- local({ c0 <- cc; function(p) sum(p[k > c0]) })
  est <- function(p, pj, f) { if (is.null(p)) return(c(NA, NA)); c(f(p), ts_jack_se(matrix(apply(pj, 1, f), ncol = 1))) }
  rows <- lapply(names(fns), function(nm) {
    r <- est(rb$pmf, rb$pmf_jack, fns[[nm]]); v <- est(rb$visits, rb$visits_jack, fns[[nm]])
    if (grepl("^P\\(M>", nm) && !is.null(rb$pmf)) {
      c0 <- as.numeric(sub("^P\\(M>(.*)\\)$", "\\1", nm))
      if (c0 >= rb$K_RB[2]) r <- c(NA, NA)      # beyond k_+: visits only
    }
    data.frame(summary = nm, rb = r[1], rb_se = r[2], visit = v[1], visit_se = v[2])
  })
  out <- do.call(rbind, rows)
  attr(out, "K_RB") <- rb$K_RB; attr(out, "q_out") <- rb$q_out; attr(out, "N_RB") <- rb$N_RB
  out
}

# Rao--Blackwell estimate restricted to the batches of post-burn-in sweeps (from, to]
ts_rb_window <- function(fit, window) {
  acc <- fit$rb$accumulators; bRB <- acc$b_RB
  if (is.null(fit$rb_params)) stop("refit with this version of SizeBART (rb_params missing)", call. = FALSE)
  if (length(window) != 2L || any(window %% bRB != 0) || window[1] >= window[2] || window[2] > bRB * acc$N_RB)
    stop("window must be c(from, to), multiples of rb.b = ", bRB, " within the post-burn-in sweeps", call. = FALSE)
  keep <- (window[1] / bRB + 1):(window[2] / bRB)
  sub <- acc
  for (nm in c("S_b", "n_b", "v_b", "S_d", "n_d", "v_d")) sub[[nm]] <- acc[[nm]][, , keep, drop = FALSE]
  sub$N_RB <- length(keep)
  M_post <- fit$M_trace[fit$n.burn + (window[1] + 1):window[2]]
  ts_rb_estimate(sub, M_post = M_post, params = fit$rb_params, c.RB = if (is.null(fit$control$rb.c)) 25L else fit$control$rb.c)
}
