# =============================================================================
# PROTOCOL of study 07 (convergence check, Appendix C): separates posterior uncertainty from MCMC error.
# Submitted with the other studies (slurm/submit_all.sh).
#   - SizeBART 0.0.0 model (with intercept) and default sampler, M_max = 200, Beta(1, 5), c = 1 (as in 01, 02, 04, 05).
#   - Per data set: 4 chains with dispersed starts (number of initial trees 1, 34, 100, 200; the last two with
#     structures and leaves drawn from the prior), each run at the standard length (1000 burn-in + 5000 sweeps,
#     every 5th kept), at 5x that length (5000 + 25000, every 25th kept) and at 20x (20000 + 100000, every 100th
#     kept). All keep 1000 draws per chain, so the diagnostics of the lengths are comparable.
#   - Cells: Friedman (n 1500, sigma 1) and a null signal (f = 0, the ten uniform covariates of the Friedman design,
#     sigma 1), which checks the empty ensemble (App. B.4).
#   - Diagnostics (package posterior): rank-normalized split-Rhat, bulk and tail ESS, Monte Carlo SE, for f(x)
#     at every test point, for the count M_eff, for 1{M_eff = 0} and for sigma.
#   - Data seeds: stream "convergence" of the seed family "v5" (distinct from every other study).
# =============================================================================
PROTOCOL_07 <- list(
  version = "v6-conv-2026-10-29",
  SizeBART_min = "0.0.0",
  M.max = 200L,
  cells = data.frame(signal = c("friedman", "null"), n = 1500L, sigma = 1, snr = NA_real_, stringsAsFactors = FALSE),
  reps = 20L,
  chains = list(list(init = "stumps", M.init = 1L), list(init = "stumps", M.init = 34L),
                list(init = "prior", M.init = 100L), list(init = "prior", M.init = 200L)),
  lengths = list(standard = list(n.burn = 1000L, n.iter = 1000L, thin = 5L),
                 long = list(n.burn = 5000L, n.iter = 1000L, thin = 25L),
                 longest = list(n.burn = 20000L, n.iter = 1000L, thin = 100L)),
  n_test_friedman = 1000L,
  default_chain = 2L                       # the chain started as in studies 01, 02, 04, 05 (34 stumps)
)
