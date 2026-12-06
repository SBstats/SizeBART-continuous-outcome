# =============================================================================
# PROTOCOL of the extra comparator study: infinite BART (Battiston and Luo, Statistics and Computing 2026, 36:244)
# on a subset of the Study 1 settings (02-prediction). Nothing of Study 1 is rerun.
#   - Same data sets as Study 1: study_data("prediction", ...) with the Study 1 seeds, so every infinite BART fit is
#     paired with the stored SizeBART, BART-50, BART-200 and CV-Fix fits of the same replication
#     (output/prediction/<cell>/r<rrr>_<method>.rds).
#   - Code: the authors' public R code (github.com/yumcgill/Infinite-BART), pinned to one commit, cloned by
#     setup_ibart.sh into 08-infinite-bart/ibart_src/ (the repository has no licence, so it is not copied here).
#   - Settings: two Friedman settings (many trees) and two contrasting settings (few trees), first 50 replications
#     (the replications that also have CV-Fix).
#   - Schedule: the Study 1 number of sweeps (1000 burn-in + 5000), every 10th kept (500 draws). Infinite BART stores
#     the n x K matrix W at every kept draw, so 500 draws keep the memory at n = 5000 below about 3 GB.
#   - Two configurations, both from the authors (each fitted to every data set, so neither is picked on test error):
#     IBART_paper  the configuration of their prediction experiments (Section 4): leaf variance 0.1 on the standardised
#                  response, IBP start (eta, delta, gamma) = (-100, 101, 100) and the Gamma hyperpriors of Section 4
#                  (the code defaults).
#     IBART_cal    the calibrated configuration of their Section 4.2 timing study (timing_study.R): IBP start of 40
#                  trees per observation, sharing probability 0.5, 100 trees in total (ibp_init, priors centred on these
#                  values), leaf variance from the Chipman et al. (2010) rule with k = 2 for 40 trees.
#     Both: sigma^2 prior with P(sigma < 1) = 0.9 on the standardised response (nu = 3), as in timing_study.R (the code
#     default for lambda multiplies by var(y) although the sampler works on the standardised response), sparse = FALSE
#     (the sparse split prior is not updated in this version of the code).
# =============================================================================
IBART <- list(
  version = "ibart-v1-2026-11-21",
  repo = "https://github.com/yumcgill/Infinite-BART.git",
  commit = "22ef4837d8231270e2ff8209989c2d12544f3a98",
  settings = data.frame(
    cell   = c("friedman_n1500_s1.0", "friedman_n5000_s1.0", "piecewise_n1500_snr10", "additive_n1500_snr10"),
    signal = c("friedman", "friedman", "piecewise", "additive"),
    n      = c(1500L, 5000L, 1500L, 1500L),
    sigma  = c(1, 1, NA, NA),
    snr    = c(NA, NA, 10, 10),
    n_test = c(1000L, 1000L, 2000L, 2000L), stringsAsFactors = FALSE),
  reps = 50L,
  schedule = list(nburn = 1000L, npost = 500L, nthin = 10L),
  configs = c("IBART_paper", "IBART_cal"),
  ibp_init = list(trees_per_obs = 40, rho = 0.5, total_trees = 100),      # IBART_cal only
  compare_methods = c("TS", "BART_50", "BART_200", "CV_Fix")
)
# 400 tasks: config x setting x replication (1..200 IBART_paper, 201..400 IBART_cal)
ibart_tasks <- function() {
  g <- expand.grid(r = seq_len(IBART$reps), s = seq_len(nrow(IBART$settings)), cfg = IBART$configs, stringsAsFactors = FALSE)
  g[, c("cfg", "s", "r")]
}
