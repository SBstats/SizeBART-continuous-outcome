# =============================================================================
# PROTOCOL of the count-mixing study (meff-study), fixed 2026-11-03 before any run.
#
# One study, two purposes:
#   (1) Show how well the count M_eff mixes: four chains with dispersed starts at 1x, 5x and 20x the standard
#       length, with R-hat, bulk/tail ESS, the spread of the chain means and the total-variation distance
#       between the chains' count distributions, for M_eff next to f(x), sigma and the leaves per tree.
#   (2) Show that slow count mixing does not change the predictions:
#       (a) the same single chains of standard length, compared on one standardized scale with the reference
#           posterior (pooled chains at 20x): error of the posterior mean of f(x) versus error of the posterior
#           mean / quantiles of M_eff;
#       (b) chain-level accuracy (RMSE against the true f, log predictive density of new responses) of chains
#           that disagree on the count;
#       (c) E[f | M = k, Y] from fixed-size SizeBART at 14 sizes, 3 seeds each: the size effect over the sizes the
#           count posterior supports, net of the Monte Carlo error of a single fit;
#       (d) the share of the posterior variance of f(x) explained by the count;
#       (e) BART-200 with 4 seeds, for the Monte Carlo spread of f under a fixed ensemble.
#   Mixture identity behind (2): E[f(x) | Y] = sum_k pi(k | Y) E[f(x) | M = k, Y], so count weights that are off
#   by total variation TV move E[f(x) | Y] by at most TV times the range of E[f(x) | M = k, Y] over the supported k.
#
# Model and sampler: SizeBART 0.0.0, model with intercept, default sampler (SizeBART() / SizeBART_control() defaults),
# M_max = 200, Beta(1, 5) inclusion prior, c = 1 (as in the paper). BART: dbarts default priors.
# Cells: Friedman (n 1500, sigma 1, p 10) and the piecewise and additive signals (n 1500, SNR 2, p 20);
# 1000 test points; 20 data sets per cell. Seed stream "meff_study" (distinct from every other study).
# One task = one (cell, data set); every fit runs on one core.
# =============================================================================
PROTOCOL <- list(
  version = "meff-v1-2026-11-03",
  SizeBART_min = "0.0.0", dbarts_min = "0.9.32",
  stream = "meff_study",
  M.max = 200L, a.theta = 1, b.theta = 5,
  cells = data.frame(signal = c("friedman", "piecewise", "additive"), n = 1500L,
                     sigma = c(1, NA, NA), snr = c(NA, 2, 2), stringsAsFactors = FALSE),
  reps = 20L,
  n_test = 1000L,
  # dispersed starts (as study 07): 1 and 34 stumps; 100 and 200 trees with structures and leaves drawn from the prior
  chains = list(list(init = "stumps", M.init = 1L), list(init = "stumps", M.init = 34L),
                list(init = "prior", M.init = 100L), list(init = "prior", M.init = 200L)),
  # all lengths keep 1000 draws per chain; the count warm-up is the first half of the burn-in (package default)
  lengths = list(x20 = list(n.burn = 20000L, n.iter = 1000L, thin = 100L),     # reference (run first)
                 x5  = list(n.burn = 5000L,  n.iter = 1000L, thin = 25L),
                 x1  = list(n.burn = 1000L,  n.iter = 1000L, thin = 5L)),      # standard schedule of the paper
  reference = "x20",
  # fixed-size SizeBART, standard schedule
  k_grid = c(1L, 2L, 3L, 5L, 7L, 10L, 15L, 20L, 30L, 50L, 75L, 100L, 150L, 200L),
  k_seeds = 3L,
  # BART-200, standard schedule (nskip 1000, 5000 iterations, every 5th kept)
  bart_seeds = 4L, bart = list(ntree = 200L, nskip = 1000L, ndpost = 5000L, keepevery = 5L),
  count_bins = 10L,                       # count deciles for the variance share
  running_at = c(50L, 100L, 200L, 400L, 600L, 800L, 1000L)   # stored draws at which running estimates are recorded
)
PROTOCOL$n_tasks <- nrow(PROTOCOL$cells) * PROTOCOL$reps
cell_name <- function(cc) sprintf("%s_n%d_%s", cc$signal, cc$n, if (is.na(cc$sigma)) paste0("snr", cc$snr) else paste0("s", cc$sigma))
task_cell <- function(t) { ci <- (t - 1L) %/% PROTOCOL$reps + 1L; list(cell = PROTOCOL$cells[ci, ], r = (t - 1L) %% PROTOCOL$reps + 1L) }
