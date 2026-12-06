# =============================================================================
# Metrics of the count-mixing study. Every function returns aggregates plus a few point-level vectors (1000 test
# points), never the draws.
#   diag_mat(x)                          rank-normalized split-Rhat, bulk and tail ESS of an iterations x chains matrix
#   summarise_length(ch, d, ref)         purposes (1) and (2a, 2b, 2d) for the four chains of one length
#   summarise_fixed(fits, ref, f0)       purpose (2c): size effect of E[f | M = k, Y] net of Monte Carlo error
#   summarise_bart(fits, ref, f0)        purpose (2e): Monte Carlo spread of f under BART-200
# ref = reference posterior from the pooled 20x chains: list(mean, sd, M_mean, M_sd, M_q05, M_q50, M_q95, pmf).
# =============================================================================
diag_mat <- function(x) {
  if (length(unique(as.vector(x))) < 2) return(c(rhat = NA_real_, ess_bulk = NA_real_, ess_tail = NA_real_))
  c(rhat = posterior::rhat(x), ess_bulk = posterior::ess_bulk(x), ess_tail = posterior::ess_tail(x))
}
pmf_of <- function(M, len) tabulate(M + 1L, nbins = len) / length(M)
tv <- function(p, q) { L <- max(length(p), length(q)); p <- c(p, rep(0, L - length(p))); q <- c(q, rep(0, L - length(q))); 0.5 * sum(abs(p - q)) }
q1 <- function(x, p) stats::quantile(x, p, type = 1, names = FALSE)

count_var_share <- function(pooled, M, pm, psd, bins) {
  br <- unique(q1(M, seq(0, 1, length.out = bins + 1L)))
  bin <- if (length(br) > 2) findInterval(M, br[-c(1, length(br))], left.open = TRUE) else rep(0L, length(M))
  if (length(unique(bin)) < 2) return(c(n_bins = 1, median = 0, q90 = 0, max = 0))
  w <- tabulate(bin + 1L); w <- w[w > 0] / length(bin)
  bm <- rowsum(pooled, bin) / as.vector(table(bin))
  share <- colSums(w * sweep(bm, 2, pm)^2) / psd^2
  c(n_bins = length(unique(bin)), median = stats::median(share), q90 = q1(share, 0.9), max = max(share))
}

summarise_length <- function(ch, d, ref = NULL, starts = PROTOCOL$chains, running_at = PROTOCOL$running_at, bins = PROTOCOL$count_bins) {
  K <- length(ch); S <- nrow(ch[[1]]$f); f0 <- d$f0t
  pooled <- do.call(rbind, lapply(ch, `[[`, "f")); pm <- colMeans(pooled); psd <- pmax(apply(pooled, 2, stats::sd), 1e-12)
  M <- unlist(lapply(ch, `[[`, "M")); sig <- unlist(lapply(ch, `[[`, "sigma"))
  rmse <- function(m) sqrt(mean((m - f0)^2))
  rs <- if (is.null(ref)) psd else pmax(ref$sd, 1e-12)
  f_err <- function(m) if (is.null(ref)) NA_real_ else stats::median(abs(m - ref$mean) / rs)
  f_err90 <- function(m) if (is.null(ref)) NA_real_ else q1(abs(m - ref$mean) / rs, 0.9)
  M_err <- function(v) if (is.null(ref)) NA_real_ else abs(v - ref$M_mean) / max(ref$M_sd, 1e-12)
  pmf <- pmf_of(M, max(M) + 1L)
  # ---- (1) mixing: stored draws (4 chains x 1000) and unthinned post-burn-in count traces ----
  mat <- function(v) vapply(ch, function(z) as.numeric(v(z)), numeric(S))
  rh_f <- vapply(seq_along(pm), function(j) diag_mat(vapply(ch, function(z) z$f[, j], numeric(S))), numeric(3))
  mix <- rbind(M = diag_mat(mat(function(z) z$M)), logM1 = diag_mat(mat(function(z) log1p(z$M))),
               leaves = diag_mat(mat(function(z) z$Nleaf)), leaves_per_tree = diag_mat(mat(function(z) z$Nleaf / pmax(z$M, 1))),
               sigma = diag_mat(mat(function(z) z$sigma)), loglik = diag_mat(mat(function(z) z$loglik)),
               f_median = apply(rh_f, 1, stats::median, na.rm = TRUE), f_q90 = apply(rh_f, 1, q1, 0.9))
  mix["f_q90", "ess_bulk"] <- q1(rh_f["ess_bulk", ], 0.1); mix["f_q90", "ess_tail"] <- q1(rh_f["ess_tail", ], 0.1)  # f_q90 row: 90% Rhat, 10% ESS
  Ma <- vapply(ch, function(z) as.numeric(z$M_all), numeric(length(ch[[1]]$M_all)))
  du <- diag_mat(Ma)
  count_unthinned <- c(du, sweeps_per_chain = nrow(Ma), sweeps_per_ess = K * nrow(Ma) / du[["ess_bulk"]])
  count <- c(mean = mean(M), sd = stats::sd(M), q05 = q1(M, 0.05), q50 = q1(M, 0.5), q95 = q1(M, 0.95), P_empty = mean(M == 0),
             M_err_ref = M_err(mean(M)),
             q95_err_ref = if (is.null(ref)) NA_real_ else abs(q1(M, 0.95) - ref$M_q95) / max(ref$M_sd, 1e-12),
             TV_ref = if (is.null(ref)) NA_real_ else tv(pmf, ref$pmf))
  # ---- per chain: count, accuracy, error against the reference ----
  chains <- do.call(rbind, lapply(seq_len(K), function(k) { z <- ch[[k]]; m <- colMeans(z$f)
    data.frame(chain = k, start = paste(starts[[k]]$init, starts[[k]]$M.init), M_mean = mean(z$M), M_sd = stats::sd(z$M),
               M_q05 = q1(z$M, 0.05), M_q95 = q1(z$M, 0.95), P_empty = mean(z$M == 0),
               TV_pooled = tv(pmf_of(z$M, length(pmf)), pmf), TV_ref = if (is.null(ref)) NA_real_ else tv(pmf_of(z$M, length(ref$pmf)), ref$pmf),
               M_err_ref = M_err(mean(z$M)),
               q95_err_ref = if (is.null(ref)) NA_real_ else abs(q1(z$M, 0.95) - ref$M_q95) / max(ref$M_sd, 1e-12),
               rmse = rmse(m), lpd = lpd_score(z$f, z$sigma, d$y_test), f_err_ref_median = f_err(m), f_err_ref_q90 = f_err90(m),
               sigma_mean = mean(z$sigma), wall = z$wall) }))
  cm <- vapply(ch, function(z) colMeans(z$f), numeric(length(pm)))
  chain_spread <- c(f_chain_sd_over_refsd = stats::median(apply(cm, 1, stats::sd) / rs),
                    f_chain_sd_over_ownsd = stats::median(apply(cm, 1, stats::sd) / psd),
                    M_chain_range = diff(range(chains$M_mean)), rmse_chain_range = diff(range(chains$rmse)),
                    lpd_chain_range = diff(range(chains$lpd)))
  pooled_out <- c(rmse = rmse(pm), lpd = lpd_score(pooled, sig, d$y_test), f_err_ref_median = f_err(pm), f_err_ref_q90 = f_err90(pm))
  var_share <- count_var_share(pooled, M, pm, psd, bins)
  # ---- running estimates per chain (after s stored draws) ----
  running <- do.call(rbind, lapply(seq_len(K), function(k) { z <- ch[[k]]; cs <- apply(z$f, 2, cumsum)
    do.call(rbind, lapply(running_at[running_at <= S], function(s) { m <- cs[s, ] / s
      data.frame(chain = k, s = s, M_mean = mean(z$M[seq_len(s)]), rmse = rmse(m), f_err_ref_median = f_err(m),
                 M_err_ref = M_err(mean(z$M[seq_len(s)]))) })) }))
  list(mix = mix, count_unthinned = count_unthinned, count = count, pmf = pmf, chains = chains, chain_spread = chain_spread,
       pooled = pooled_out, var_share = var_share, running = running,
       point = list(mean = pm, sd = psd),
       draws_M = lapply(ch, function(z) as.integer(z$M)))
}

reference_of <- function(s) list(mean = s$point$mean, sd = s$point$sd, M_mean = s$count[["mean"]], M_sd = s$count[["sd"]],
                                 M_q05 = s$count[["q05"]], M_q50 = s$count[["q50"]], M_q95 = s$count[["q95"]], pmf = s$pmf)

# fits: list of list(k, seed, mean, rmse, lpd, wall)
summarise_fixed <- function(fits, ref, f0, k_grid = PROTOCOL$k_grid) {
  tab <- do.call(rbind, lapply(fits, function(z) data.frame(k = z$k, seed = z$seed, rmse = z$rmse, lpd = z$lpd, wall = z$wall)))
  ks <- sort(unique(tab$k)); S <- max(tab$seed)
  means <- lapply(ks, function(k) sapply(Filter(function(z) z$k == k, fits), `[[`, "mean"))          # P x S per k
  avg <- vapply(means, rowMeans, numeric(length(f0))); colnames(avg) <- ks                               # P x |k|
  W <- vapply(means, function(A) apply(A, 1, stats::var), numeric(length(f0)))                           # within-size variance
  rs <- pmax(ref$sd, 1e-12)
  rmse_avg <- data.frame(k = ks, rmse_avg = apply(avg, 2, function(m) sqrt(mean((m - f0)^2))),
                         rmse_seed_mean = tapply(tab$rmse, tab$k, mean)[as.character(ks)],
                         rmse_seed_sd = tapply(tab$rmse, tab$k, stats::sd)[as.character(ks)])
  lo <- max(c(min(ks), ks[ks <= max(ref$M_q05, 1)])); hi <- min(c(max(ks), ks[ks >= max(ref$M_q95, 1)]))
  kin <- ks[ks >= lo & ks <= hi]; ix <- match(kin, ks)
  if (length(kin) >= 2) {
    B <- apply(avg[, ix, drop = FALSE], 1, stats::var); Wb <- rowMeans(W[, ix, drop = FALSE])
    net <- pmax(B - Wb / S, 0)
    size <- c(n_sizes = length(kin), size_sd_net_median = stats::median(sqrt(net) / rs), size_sd_net_q90 = q1(sqrt(net) / rs, 0.9),
              size_sd_raw_median = stats::median(sqrt(B) / rs), mc_sd_single_fit_median = stats::median(sqrt(Wb) / rs),
              osc_avg_median = stats::median(apply(avg[, ix, drop = FALSE], 1, function(v) diff(range(v))) / rs),
              rmse_range_in = diff(range(rmse_avg$rmse_avg[ix])), rmse_min_in = min(rmse_avg$rmse_avg[ix]), rmse_max_in = max(rmse_avg$rmse_avg[ix]))
  } else size <- c(n_sizes = length(kin), size_sd_net_median = 0, size_sd_net_q90 = 0, size_sd_raw_median = 0,
                   mc_sd_single_fit_median = stats::median(sqrt(W[, ix]) / rs), osc_avg_median = 0,
                   rmse_range_in = 0, rmse_min_in = rmse_avg$rmse_avg[ix], rmse_max_in = rmse_avg$rmse_avg[ix])
  # E[f | Y] rebuilt from the fixed-size fits with the reference count weights (interpolated onto the grid by
  # assigning each count to the nearest grid size on the log scale); compared with the reference pooled mean
  kk <- seq_along(ref$pmf) - 1L; kk1 <- pmax(kk, 1L)
  near <- vapply(kk1, function(v) which.min(abs(log(ks) - log(v))), 1L)
  wk <- tapply(ref$pmf, factor(near, levels = seq_along(ks)), sum); wk[is.na(wk)] <- 0
  mix_mean <- as.vector(avg %*% wk)
  size <- c(size, k_lo = lo, k_hi = hi, mixture_rmse = sqrt(mean((mix_mean - f0)^2)),
            mixture_err_ref_median = stats::median(abs(mix_mean - ref$mean) / rs))
  list(table = tab, rmse_avg = rmse_avg, size = size, k_in = kin, avg_means = avg, W = W)
}

# fits: list of list(seed, f (draws x points), sigma, wall)
summarise_bart <- function(fits, ref, f0, y_test) {
  S <- nrow(fits[[1]]$f); P <- ncol(fits[[1]]$f); rs <- pmax(ref$sd, 1e-12)
  cm <- vapply(fits, function(z) colMeans(z$f), numeric(P))
  pooled <- do.call(rbind, lapply(fits, `[[`, "f")); psd <- pmax(apply(pooled, 2, stats::sd), 1e-12)
  rh <- vapply(seq_len(P), function(j) posterior::rhat(vapply(fits, function(z) z$f[, j], numeric(S))), 0)
  list(seeds = data.frame(seed = seq_along(fits), rmse = apply(cm, 2, function(m) sqrt(mean((m - f0)^2))),
                          lpd = vapply(fits, function(z) lpd_score(z$f, z$sigma, y_test), 0), wall = vapply(fits, `[[`, 0, "wall")),
       spread = c(f_chain_sd_over_refsd = stats::median(apply(cm, 1, stats::sd) / rs),
                  f_chain_sd_over_ownsd = stats::median(apply(cm, 1, stats::sd) / psd),
                  rhat_f_median = stats::median(rh), rhat_f_q90 = q1(rh, 0.9),
                  rmse_pooled = sqrt(mean((rowMeans(cm) - f0)^2))))
}
