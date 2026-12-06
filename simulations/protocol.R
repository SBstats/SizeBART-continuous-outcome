# =============================================================================
# PROTOCOL of the simulation studies of the paper (SizeBART 0.0.0: model with intercept, default sampler), fixed
# before any of the runs. Every runner reads it. The version tag and the seed family "v5" identify the runs.
#   - One SizeBART model and sampler throughout: SizeBART(intercept = TRUE) and SizeBART_control() defaults of 0.0.0
#     (intercept mu_0 ~ N(0, range-rule scale) with a Gibbs step after sigma^2; backfitting with grow / prune / change /
#     cut-point redraw, internal cut-point redraws H.I = 3 per sweep, birth-death, partner and in-scan stump moves,
#     count held at M.init for the first half of the burn-in). Single chain per fit.
#   - Standard schedule 1000 burn-in + 5000 sweeps, every 5th kept (1000 draws); dbarts the same (nskip 1000,
#     ndpost 5000, keepevery 5); one core per fit; M_max = 200; Beta(1, 5) inclusion prior; leaf scale c = 1.
#   - Data seeds from the seed family "v5", distinct within and across studies (slurm/check_seeds.R).
# =============================================================================
PROTOCOL <- list(
  version = "v6-2026-10-29",
  SizeBART_min = "0.0.0",
  schedule = list(n.burn = 1000L, n.iter = 1000L, thin = 5L),
  bart = list(nskip = 1000L, ndpost = 5000L, keepevery = 5L),
  M.max = 200L,
  cv_grid = c(25L, 50L, 100L, 150L, 200L),

  # ---- 01 motivating example (Sections 1-2): data from ten generating trees (Appendix A), p = 5, sigma = 1 ----
  motivating = list(n = c(1000L, 3000L), sigma = 1, reps = 200L, bart_M = c(5L, 10L, 20L, 50L, 100L, 200L, 500L),
                    methods_ts = "TS"),        # test error on a fixed grid of 2000 points (motiv_test_grid())

  # ---- 02 prediction accuracy and cost (Section 4) ----
  prediction = list(
    friedman = expand.grid(sigma = c(0.5, 1, 2), n = c(1500L, 5000L), KEEP.OUT.ATTRS = FALSE),
    contrast = expand.grid(snr = c(2, 10), n = c(1500L, 5000L), signal = c("piecewise", "additive", "localized"),
                           KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
    n_test = c(friedman = 1000L, contrast = 2000L),
    reps = 200L, cv_reps = 50L,
    methods = c("TS", "Fix_50", "Fix_200", "BART_50", "BART_200"),
    # equal-time arm (Friedman, first 50 replications): total sweeps / iterations per method, setting and budget
    # (1/4, 1/2 and 1 x the standard BART-200 time), fixed in advance in EQUAL_TIME_SWEEPS below
    equal_time = list(reps = 50L, methods = c("TS", "Fix_200", "BART_200"), budgets = c("short", "mid", "long"))),

  # ---- 04 prior sensitivity and truncation (Friedman n = 1500, sigma = 1, paired data) ----
  sensitivity = list(n = 1500L, sigma = 1, reps = 500L,
    configs = rbind(
      data.frame(substudy = "inclusion", a = rep(c(0.5, 1, 2, 5), each = 4), b = rep(c(0.5, 1, 2, 5), 4), c = 1, M_max = 200L),
      data.frame(substudy = "leaf", a = 1, b = 5, c = c(0.25, 1, 4, 16), M_max = 200L),
      data.frame(substudy = "truncation", a = 1, b = 5, c = 1, M_max = c(50L, 100L, 200L, 500L, 1000L))),
    mmax1000_reps = 100L,                      # M_max = 1000 on the first 100 data sets only
    long = list(n.burn = 1000L, n.iter = 1000L, thin = 25L)),   # count summaries: separate 1000 + 25000 sweep chain

  # ---- 05 computing time as n grows ----
  scaling = list(n = c(1000L, 5000L, 20000L, 50000L), signals = c("friedman", "piecewise", "additive"),
                 sigma = 1, snr = 2, reps = 20L, n_test = 1000L, methods = c("TS", "BART_50", "BART_200"))
)

# Equal-time sweeps (total per fit; first sixth burn-in, thin 5). BART-200 budgets are 1500 / 3000 / 6000 iterations.
# SizeBART and Fix-200: fixed in advance from timing calibrations on the computing cluster (one core per fit), as a
# base number of sweeps per setting times a measured time ratio for the default sampler, rounded to a multiple of 6.
EQUAL_TIME_SWEEPS <- local({
  base <- data.frame(n = rep(c(1500L, 5000L), each = 3), sigma = rep(c(0.5, 1, 2), 2),
                    TS = c(18276, 22986, 30300, 20286, 28524, 39126), Fix_200 = c(12804, 12000, 11586, 18054, 17406, 16764))
  ratio <- data.frame(TS = c(0.907, 0.957, 0.866, 1.019, 0.912, 0.867), Fix_200 = c(0.884, 0.893, 0.914, 0.858, 0.889, 0.869))
  out <- list()
  for (i in seq_len(nrow(base))) for (b in c(short = 0.25, mid = 0.5, long = 1)) {
    k <- names(which(c(short = 0.25, mid = 0.5, long = 1) == b))
    out[[length(out) + 1]] <- data.frame(n = base$n[i], sigma = base$sigma[i], budget = k,
      method = c("TS", "Fix_200", "BART_200"),
      sweeps = as.integer(c(6 * round(b * base$TS[i] * ratio$TS[i] / 6), 6 * round(b * base$Fix_200[i] * ratio$Fix_200[i] / 6), 6000 * b)))
  }
  do.call(rbind, out)
})
eq_sweeps <- function(n, sigma, budget, method) {
  e <- EQUAL_TIME_SWEEPS; e$sweeps[e$n == n & e$sigma == sigma & e$budget == budget & e$method == method]
}
