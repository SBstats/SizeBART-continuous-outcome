#!/usr/bin/env Rscript
# =============================================================================
# Count-mixing study: one (cell, data set) per task, single core (design in protocol.R).
#   Rscript run_task.R <task>        task in 1..60 = (cell, data set); run from the meff-study/ folder
# Order within a task: 4 dispersed chains at 20x (reference), 5x and 1x; fixed-size SizeBART at 14 sizes x 3 seeds;
# BART-200 x 4 seeds. Only summaries are saved (no f draws): output/<cell>/r<rr>.rds
#   MEFF_QUICK=1   short schedules and a reduced grid, output in tmp/quick_output/ (smoke test only)
# =============================================================================
here <- (function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]; dirname(normalizePath(sub("^--file=", "", f))) })()
setwd(here)
sys.source("R/helpers.R", envir = globalenv()); load_study()
P <- PROTOCOL
task <- as.integer(commandArgs(TRUE)[1])
if (is.na(task) || task < 1L || task > P$n_tasks) stop("task must be in 1..", P$n_tasks, call. = FALSE)
if (is_quick()) {
  P$lengths <- list(x20 = list(n.burn = 200L, n.iter = 100L, thin = 4L), x5 = list(n.burn = 100L, n.iter = 100L, thin = 2L),
                    x1 = list(n.burn = 40L, n.iter = 100L, thin = 1L))
  P$k_grid <- c(1L, 5L, 50L, 200L); P$k_seeds <- 2L; P$bart_seeds <- 2L
  P$bart <- list(ntree = 200L, nskip = 40L, ndpost = 100L, keepevery = 1L); P$running_at <- c(50L, 100L)
}
tc <- task_cell(task); cc <- tc$cell; r <- tc$r; cell <- cell_name(cc)
f_out <- file.path(out_root(), cell, sprintf("r%02d.rds", r))
tag <- list(study = "meff", protocol = P$version, quick = is_quick())
if (done_file(f_out, tag)) { cat("already done:", f_out, "\n"); quit(save = "no") }
cat(sprintf("=== meff | task %d | %s | data set %d | %s ===\n", task, cell, r, format(Sys.time())))
code_md5 <- tools::md5sum(c("protocol.R", "run_task.R", sort(list.files("R", full.names = TRUE))))

d <- study_data(P$stream, cc$signal, cc$n, r, sigma = cc$sigma, snr = cc$snr, n_test = P$n_test)
seed_of <- function(...) hash_seed("v5", P$stream, "fit", cell, r, ...)
fit_ts <- function(sched, seed, ctl) {
  t0 <- proc.time()[["elapsed"]]
  f <- SizeBART::SizeBART(d$X, d$y, d$Xt, M.max = P$M.max, a.theta = P$a.theta, b.theta = P$b.theta,
                      n.burn = sched$n.burn, n.iter = sched$n.iter, thin = sched$thin, verbose = FALSE, seed = seed,
                      store.train = FALSE, store.w = FALSE, control = do.call(SizeBART::SizeBART_control, ctl))
  f$wall <- proc.time()[["elapsed"]] - t0; f
}

# ---- (1) + (2a, b, d): dispersed chains at each length; the 20x length first, as the reference ----
lengths_out <- list(); traces <- list(); ref <- NULL
for (L in names(P$lengths)) {
  sched <- P$lengths[[L]]; tot <- sched$n.burn + sched$n.iter * sched$thin
  ch <- lapply(seq_along(P$chains), function(k) {
    st <- P$chains[[k]]; t1 <- Sys.time()
    f <- fit_ts(sched, seed_of("chain", L, k), list(init = st$init, M.init = st$M.init))
    cat(sprintf("  %s chain %d (%s %d): mean M %.1f, %.0f s\n", L, k, st$init, st$M.init, mean(f$M_eff_samples), f$wall))
    list(f = f$f_test_samples, M = as.integer(f$M_eff_samples), sigma = sqrt(f$sigma2_samples), Nleaf = f$Nleaf_samples,
         loglik = f$loglik_samples, M_all = as.integer(f$M_trace[(sched$n.burn + 1L):tot]),
         M_trace = as.integer(f$M_trace), wall = f$wall)
  })
  s <- summarise_length(ch, d, ref = if (L == P$reference) NULL else ref, starts = P$chains, running_at = P$running_at)
  if (L == P$reference) ref <- reference_of(s) else s$point <- NULL       # keep point vectors of the reference only
  lengths_out[[L]] <- s
  # count traces for figures: full (burn-in included) at 1x and 5x, every 10th sweep at 20x
  traces[[L]] <- lapply(ch, function(z) if (L == P$reference) z$M_trace[seq(1L, length(z$M_trace), by = 10L)] else z$M_trace)
  rm(ch); invisible(gc())
}
# reference-based errors at the reference length itself are zero by construction; drop them
lengths_out[[P$reference]]$chains[, c("TV_ref", "M_err_ref", "q95_err_ref", "f_err_ref_median", "f_err_ref_q90")] <- NA

# ---- (2c): fixed-size SizeBART, 14 sizes x 3 seeds, standard schedule ----
fixed <- list()
for (k in P$k_grid) for (s in seq_len(P$k_seeds)) {
  f <- fit_ts(P$lengths$x1, seed_of("fixed", k, s), list(ensemble = "fixed", M.fixed = k))
  m <- colMeans(f$f_test_samples)
  fixed[[length(fixed) + 1L]] <- list(k = k, seed = s, mean = m, rmse = sqrt(mean((m - d$f0t)^2)),
                                      lpd = lpd_score(f$f_test_samples, sqrt(f$sigma2_samples), d$y_test), wall = f$wall)
}
cat(sprintf("  fixed sizes done (%d fits, %.0f s)\n", length(fixed), sum(vapply(fixed, `[[`, 0, "wall"))))
fixed_out <- summarise_fixed(fixed, ref, d$f0t, P$k_grid); rm(fixed)

# ---- (2e): BART-200, 4 seeds, standard schedule ----
bart <- lapply(seq_len(P$bart_seeds), function(s) {
  set.seed(seed_of("bart200", s)); t0 <- proc.time()[["elapsed"]]
  b <- dbarts::bart(d$X, d$y, d$Xt, ntree = P$bart$ntree, nskip = P$bart$nskip, ndpost = P$bart$ndpost, keepevery = P$bart$keepevery,
                    verbose = FALSE, nthread = 1L, keeptrainfits = FALSE)
  list(f = b$yhat.test, sigma = b$sigma, wall = proc.time()[["elapsed"]] - t0)
})
bart_out <- summarise_bart(bart, ref, d$f0t, d$y_test); rm(bart)
cat(sprintf("  BART-200 done (%.0f s)\n", sum(bart_out$seeds$wall)))

res <- list(tag = tag, task = task, cell = cell, signal = cc$signal, n = cc$n, sigma = d$sigma, snr = cc$snr, replication = r,
            data_seed = d$seed, var_f0 = stats::var(d$f0t), lengths = lengths_out, traces = traces, fixed = fixed_out, bart = bart_out,
            code_md5 = code_md5, meta = run_meta())
save_result_atomic(res, f_out)
cat(sprintf("=== task %d complete | %s ===\n", task, format(Sys.time())))
