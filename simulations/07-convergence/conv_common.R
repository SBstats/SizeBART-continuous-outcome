# =============================================================================
# Study 07 (convergence check): data, chains and diagnostics of one (cell, replication).
#   conv_data(cell, r, stream)            data set of a cell (Friedman via study_data; null: f = 0)
#   conv_run(cell, r, stream, cores = 1)  4 dispersed chains x 3 lengths; returns the summaries (no draws)
# Needs load_common() (R/common.R, R/dgp.R, R/methods.R) and protocol_07.R.
# =============================================================================
conv_cell_name <- function(cc) sprintf("%s_n%d_s%g", cc$signal, cc$n, cc$sigma)

conv_data <- function(cc, r, stream) {
  if (cc$signal == "null") {
    key <- c("null", cc$n, paste0("s", cc$sigma), r); ds <- hash_seed("v5", stream, "data", key)
    set.seed(ds); X <- matrix(stats::runif(cc$n * 10), cc$n, 10); y <- stats::rnorm(cc$n, sd = cc$sigma)
    set.seed(hash_seed("v5", stream, "test", key)); nt <- PROTOCOL_07$n_test_friedman
    Xt <- matrix(stats::runif(nt * 10), nt, 10)
    list(X = X, y = y, Xt = Xt, f0t = rep(0, nt), y_test = stats::rnorm(nt, sd = cc$sigma), sigma = cc$sigma, seed = ds, var_f0 = 0)
  } else study_data(stream, cc$signal, cc$n, r, sigma = cc$sigma, snr = cc$snr, n_test = PROTOCOL_07$n_test_friedman)
}

# one chain: f draws on the test points, M_eff, sigma, time
conv_chain <- function(d, seed, sched, start) {
  ctl <- SizeBART::SizeBART_control(init = start$init, M.init = start$M.init)
  t0 <- proc.time()[["elapsed"]]
  f <- SizeBART::SizeBART(d$X, d$y, d$Xt, M.max = PROTOCOL_07$M.max, n.burn = sched$n.burn, n.iter = sched$n.iter,
                      thin = sched$thin, verbose = FALSE, seed = seed, store.train = FALSE, store.w = FALSE, control = ctl)
  tot <- sched$n.burn + sched$n.iter * sched$thin
  list(f = f$f_test_samples, M = as.integer(f$M_eff_samples), sigma = sqrt(f$sigma2_samples),
       M_all = as.integer(f$M_trace[(sched$n.burn + 1L):tot]),            # unthinned post-burn-in count trace
       wall = proc.time()[["elapsed"]] - t0)
}

# diagnostics of an iterations x chains matrix (NA when the draws are constant)
conv_diag1 <- function(x) {
  if (length(unique(as.vector(x))) < 2) return(c(rhat = NA_real_, ess_bulk = NA_real_, ess_tail = NA_real_, mcse_mean = 0))
  c(rhat = posterior::rhat(x), ess_bulk = posterior::ess_bulk(x), ess_tail = posterior::ess_tail(x),
    mcse_mean = posterior::mcse_mean(x))
}

conv_summarise <- function(ch, d) {
  K <- length(ch); S <- nrow(ch[[1]]$f); P <- ncol(ch[[1]]$f)
  arr <- function(j) vapply(ch, function(z) z$f[, j], numeric(S))          # S x K for test point j
  pooled <- do.call(rbind, lapply(ch, `[[`, "f"))
  pm <- colMeans(pooled); psd <- apply(pooled, 2, stats::sd)
  pt <- t(vapply(seq_len(P), function(j) conv_diag1(arr(j)), numeric(4)))
  cm <- vapply(ch, function(z) colMeans(z$f), numeric(P))                   # P x K chain means
  disc <- apply(abs(cm - pm), 1, max) / pmax(psd, 1e-12)                      # largest chain deviation / pooled sd
  rh <- pt[, "rhat"]                                                          # f(x) diagnostics over all test points
  f_diag <- data.frame(points = P, rmse_pooled = sqrt(mean((pm - d$f0t)^2)),
               rhat_median = stats::median(rh, na.rm = TRUE), rhat_q90 = stats::quantile(rh, 0.9, na.rm = TRUE, names = FALSE),
               rhat_max = max(rh, na.rm = TRUE), frac_rhat_gt_1.01 = mean(rh > 1.01, na.rm = TRUE), frac_rhat_gt_1.05 = mean(rh > 1.05, na.rm = TRUE),
               ess_bulk_median = stats::median(pt[, "ess_bulk"], na.rm = TRUE), ess_bulk_min = min(pt[, "ess_bulk"], na.rm = TRUE),
               ess_tail_median = stats::median(pt[, "ess_tail"], na.rm = TRUE), ess_tail_min = min(pt[, "ess_tail"], na.rm = TRUE),
               mcse_over_sd_median = stats::median(pt[, "mcse_mean"] / pmax(psd, 1e-12)),
               chain_dev_over_sd_median = stats::median(disc), chain_dev_over_sd_q90 = stats::quantile(disc, 0.9, names = FALSE))
  Mm <- vapply(ch, `[[`, integer(S), "M"); Zm <- (Mm == 0L) * 1; Sm <- vapply(ch, `[[`, numeric(S), "sigma")
  q95 <- function(x) stats::quantile(x, 0.95, type = 1, names = FALSE)
  count <- c(conv_diag1(Mm), mean = mean(Mm), q05 = stats::quantile(Mm, 0.05, type = 1, names = FALSE), median = stats::median(Mm), q95 = q95(Mm),
             mcse_q95 = tryCatch(unname(posterior::mcse_quantile(Mm, 0.95))[1], error = function(e) NA_real_),
             P_empty = mean(Zm), mcse_P_empty = conv_diag1(Zm)[["mcse_mean"]], rhat_P_empty = conv_diag1(Zm)[["rhat"]])
  chains <- data.frame(chain = seq_len(K), init = vapply(PROTOCOL_07$chains, `[[`, "", "init"),
                       M_init = vapply(PROTOCOL_07$chains, `[[`, 0L, "M.init"), wall = vapply(ch, `[[`, 0, "wall"),
                       M_mean = colMeans(Mm), M_q05 = apply(Mm, 2, stats::quantile, 0.05, type = 1, names = FALSE),
                       M_q95 = apply(Mm, 2, q95), P_empty = colMeans(Zm), sigma_mean = colMeans(Sm))
  # unthinned count traces (every post-burn-in sweep): diagnostics, empty <-> nonempty transitions, upper-tail visits
  Ma <- vapply(ch, `[[`, integer(length(ch[[1]]$M_all)), "M_all"); Za <- (Ma == 0L) * 1
  lev <- stats::quantile(Ma, 0.9, type = 1, names = FALSE)                   # pooled 90% quantile of the count
  sw <- function(z) sum(z[-1] != z[-length(z)])
  ups <- function(m) sum(m[-1] > lev & m[-length(m)] <= lev)
  count_unthinned <- c(setNames(conv_diag1(Ma)[1:3], c("rhat", "ess_bulk", "ess_tail")),
                       sweeps_per_chain = nrow(Ma), P_empty = mean(Za),
                       rhat_P_empty = conv_diag1(Za)[["rhat"]], empty_constant = as.numeric(length(unique(as.vector(Za))) < 2),
                       q90 = lev, P_above_q90 = mean(Ma > lev))
  chains$empty_switches <- apply(Za, 2, sw); chains$P_empty_unthinned <- colMeans(Za)
  chains$upcrossings_q90 <- apply(Ma, 2, ups); chains$P_above_q90 <- colMeans(Ma > lev)
  list(f_diag = f_diag, count = count, count_unthinned = count_unthinned, sigma = conv_diag1(Sm), chains = chains,
       point = list(mean = pm, sd = psd))
}

conv_run <- function(cc, r, stream, cores = 1L) {
  d <- conv_data(cc, r, stream); cell <- conv_cell_name(cc)
  out <- list()
  for (L in names(PROTOCOL_07$lengths)) {
    sched <- PROTOCOL_07$lengths[[L]]
    run1 <- function(k) conv_chain(d, hash_seed("v5", stream, "fit", cell, r, L, k), sched, PROTOCOL_07$chains[[k]])
    ch <- if (cores > 1L) parallel::mclapply(seq_along(PROTOCOL_07$chains), run1, mc.cores = cores) else lapply(seq_along(PROTOCOL_07$chains), run1)
    out[[L]] <- conv_summarise(ch, d)
  }
  # do the pooled estimates of the shorter lengths agree with those of the longest? (|difference| / longest-run sd)
  Ls <- names(PROTOCOL_07$lengths); ref <- out[[Ls[length(Ls)]]]$point
  out$vs_longest <- do.call(rbind, lapply(Ls[-length(Ls)], function(L) {
    dd <- abs(out[[L]]$point$mean - ref$mean) / pmax(ref$sd, 1e-12); sr <- out[[L]]$point$sd / pmax(ref$sd, 1e-12)
    data.frame(length = L, mean_diff_over_sd_median = stats::median(dd),
               mean_diff_over_sd_q90 = stats::quantile(dd, 0.9, names = FALSE), sd_ratio_median = stats::median(sr)) }))
  for (L in names(PROTOCOL_07$lengths)) out[[L]]$point <- NULL
  c(out, list(cell = cell, signal = cc$signal, n = cc$n, sigma = d$sigma, replication = r, data_seed = d$seed,
              var_f0 = if (!is.null(d$var_f0)) d$var_f0 else stats::var(d$f0t)))
}
