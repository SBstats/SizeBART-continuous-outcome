# SizeBART 0.0.0

First version, accompanying the paper *SizeBART for adaptive ensemble size in Bayesian additive regression trees*.

* `SizeBART()` fits SizeBART: BART with an inclusion indicator on each of `M.max` candidate trees, a Beta-Binomial
  prior on the number of active trees, a leaf variance `sigma_mu2 / M_eff` that follows the current count, and an
  intercept `mu_0 ~ N(0, sigma_int2)` (`intercept = TRUE`, the default).
* The sampler integrates out the inactive trees and removes the normalizing constant of the restricted tree prior
  with auxiliary geometric counts. It combines grow / prune / change / cut-point-redraw backfitting, internal
  cut-point redraws (`SizeBART_control(H.I = 3)`), birth-death, partner, graft-ungraft and in-scan stump moves on the
  number of trees, and a count warm-up over the first half of the burn-in (`SizeBART_control(warm.frac = 0.5)`).
* `SizeBART_control(ensemble = "fixed", M.fixed = m)` fits the same model conditional on exactly `m` trees.
* `SizeBART_schedule()` gives the recommended run length, and `SizeBART_meff()` summarizes the posterior of the count.
* Every fit records a target identifier and a kernel identifier (`SizeBART_ids()`).
* Optional kernels that are not used in the paper (exact auxiliary refresh, replica exchange, dispersed starts) are
  off by default.
