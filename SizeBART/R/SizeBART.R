#' Bayesian Additive Regression Trees with Adaptive Ensemble Size (SizeBART)
#'
#' Fits SizeBART (Bhandari, Chiu and Ji, 2026): a sum of at most
#' \code{M.max} trees in which tree \eqn{m} carries an inclusion indicator
#' \eqn{w_m \sim \mathrm{Bernoulli}(\theta)}, \eqn{\theta \sim
#' \mathrm{Beta}(a_\theta, b_\theta)}. Posterior computation uses the compiled
#' collapsed birth--death backfitting sampler of Algorithm 1 / Appendix C of
#' the paper: the inactive trees and \eqn{\theta} are integrated out, the
#' \eqn{M = M_{\mathrm{eff}}} active trees are updated by grow/prune/change
#' backfitting, and \eqn{M} moves by reversible-jump birth--death moves
#' (with a data-informed single-split proposal) and partner-collapsed
#' birth--death moves. The leaf prior is \eqn{N(0, \sigma_\mu^2/M)} given
#' \eqn{M_{\mathrm{eff}} = M} (Eq. LeafPrior).
#'
#' @param x.train n x p numeric matrix or data frame of training covariates.
#' @param y.train Length-n numeric response.
#' @param x.test Optional test covariates (same columns).
#' @param M.max Truncation level (default 200).
#' @param a.theta,b.theta Beta hyperparameters of \eqn{\theta} (default (1, 5)).
#' @param alpha,beta CGM tree-prior parameters (default 0.95, 2).
#' @param sigma_mu2 Leaf scale \eqn{\sigma_\mu^2}. Default
#'   \eqn{\{(Y_{\max}-Y_{\min})/4\}^2} (range rule with \eqn{\kappa = 2}, \eqn{c=1}).
#' @param leaf.scale The multiplier \eqn{c} of the range-based leaf scale,
#'   \eqn{\sigma_\mu^2 = c\,\{(Y_{\max}-Y_{\min})/4\}^2} (default 1). A value other than 1
#'   changes the posterior target (it is recorded in \code{fit$ids$target_id}). Cannot be combined
#'   with an explicit \code{sigma_mu2}.
#' @param intercept Include the intercept \eqn{\mu_0} of the regression function (default \code{TRUE}):
#'   \eqn{Y_i = \bar Y + \mu_0 + f(x_i) + \varepsilon_i} with \eqn{\mu_0 \sim N(0, \sigma_{\mathrm{int}}^2)}, updated by a
#'   Gibbs step after the \eqn{\sigma^2} update. The function draws include it, so the empty ensemble carries the
#'   uncertainty of the overall level. \code{FALSE} fits the model without the intercept.
#' @param sigma_int2 Prior variance \eqn{\sigma_{\mathrm{int}}^2} of the intercept. Default
#'   \eqn{\{(Y_{\max}-Y_{\min})/4\}^2}, the range-based leaf scale \eqn{\sigma_{\mu,0}^2} (not multiplied by \code{leaf.scale}).
#' @param nu,lambda Prior \eqn{\sigma^{-2} \sim \mathrm{Gamma}(\nu/2, \nu\lambda/2)}.
#'   \code{lambda} defaults to \eqn{\hat\sigma^2 \chi^2_{\nu,0.10}/\nu}, with
#'   \eqn{\hat\sigma} the residual standard error of the least-squares fit
#'   (sd(y) when p >= n).
#' @param n.iter Number of \emph{retained} draws after burn-in; the chain runs
#'   \code{n.burn + n.iter * thin} sweeps.
#' @param n.burn Burn-in sweeps.
#' @param thin Thinning interval.
#' @param verbose Print progress every 100 sweeps.
#' @param seed Optional seed passed to \code{set.seed()}.
#' @param sigma2.fixed If a number, \eqn{\sigma^2} is held at this value and
#'   step (iii) is omitted (used in Study 4.1, Design A).
#' @param tau2.mode \code{"scaled"} (default, \eqn{\tau_M^2 = \sigma_\mu^2/M}) or
#'   \code{"fixed"} (variant: \eqn{\tau^2 = \sigma_\mu^2/\bar M^{prior}}).
#' @param cutpoints \code{"data"} (rule G2, default) or \code{"grid"} (rule G1,
#'   \eqn{c_{jl} = l/(C+1)} for covariates on [0,1]).
#' @param n.cuts \eqn{C_{\max}} for the data grid (default 100) or \eqn{C} for
#'   the fixed grid (default 99).
#' @param n.min Minimum number of training observations per child (default 5).
#' @param control List from \code{\link{SizeBART_control}}.
#' @param store.w Return a labeled inclusion matrix \code{w_samples}
#'   (a uniformly random \eqn{M}-subset of labels per draw; Prop. Collapsed).
#' @param store.train Return \code{f_train_samples}.
#' @param store.trees Store the ensemble of every retained draw (structures and
#'   leaf values; App. C). Needed by \code{predict()} at covariate
#'   values not supplied at fit time.
#'
#' @return Object of class \code{"SizeBART"} with \code{f_train_samples},
#'   \code{f_test_samples}, \code{M_eff_samples}, \code{sigma2_samples},
#'   \code{theta_samples}, \code{w_samples} (a uniformly random
#'   \eqn{M}-subset of labels per draw: by Prop. Collapsed the labels carry no
#'   information), and diagnostics (\code{accept}, \code{M_trace},
#'   \code{time}); optionally \code{trees}.
#' @export
SizeBART <- function(x.train,
                   y.train,
                   x.test = NULL,
                   M.max = 200L,
                   a.theta = 1,
                   b.theta = 5,
                   alpha = 0.95,
                   beta = 2,
                   sigma_mu2 = NULL,
                   leaf.scale = 1,
                   intercept = TRUE,
                   sigma_int2 = NULL,
                   nu = 3,
                   lambda = NULL,
                   n.iter = 2000L,
                   n.burn = 1000L,
                   thin = 1L,
                   verbose = TRUE,
                   seed = NULL,
                   sigma2.fixed = NULL,
                   tau2.mode = c("scaled", "fixed"),
                   cutpoints = c("data", "grid"),
                   n.cuts = NULL,
                   n.min = 5L,
                   control = SizeBART_control(),
                   store.w = TRUE,
                   store.train = TRUE,
                   store.trees = FALSE) {
  cl <- match.call()
  validate_inputs(x.train, y.train, M.max, a.theta, b.theta)
  tau2.mode <- match.arg(tau2.mode)
  cutpoints <- match.arg(cutpoints)
  if (is.data.frame(x.train)) x.train <- as.matrix(x.train)
  if (!is.null(x.test) && is.data.frame(x.test)) x.test <- as.matrix(x.test)
  storage.mode(x.train) <- "double"
  if (!is.null(seed)) set.seed(seed)

  n <- nrow(x.train); p <- ncol(x.train)
  # Algorithm 1 centres Y at its mean; "midrange" exists only for the fixed-K
  # prior-difference ablation against dbarts (which centres at the midrange)
  y_bar <- if (identical(control$y.center, "midrange")) mean(range(y.train)) else mean(y.train)
  yc <- y.train - y_bar
  if (!is.numeric(leaf.scale) || length(leaf.scale) != 1L || !(leaf.scale > 0)) stop("leaf.scale must be a positive number", call. = FALSE)
  sigma_mu2_user <- !is.null(sigma_mu2)
  if (sigma_mu2_user && leaf.scale != 1) stop("give either sigma_mu2 or leaf.scale, not both", call. = FALSE)
  # the default calibration needs a nonconstant response (it gives sigma_mu2 = lambda = 0 otherwise)
  if (!(diff(range(y.train)) > 0) && (is.null(sigma_mu2) || is.null(lambda) || (isTRUE(intercept) && is.null(sigma_int2))))
    stop("y.train is constant: the default calibration gives zero prior scales; supply positive sigma_mu2, lambda",
         if (isTRUE(intercept)) " and sigma_int2" else "", call. = FALSE)
  if (is.null(sigma_mu2)) sigma_mu2 <- leaf.scale * (diff(range(y.train)) / 4)^2
  if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept)) stop("intercept must be TRUE or FALSE", call. = FALSE)
  sigma_int2_user <- !is.null(sigma_int2)
  if (is.null(sigma_int2)) sigma_int2 <- (diff(range(y.train)) / 4)^2
  if (intercept && !(is.numeric(sigma_int2) && length(sigma_int2) == 1L && sigma_int2 > 0)) stop("sigma_int2 must be a positive number", call. = FALSE)
  if (!(sigma_mu2 > 0)) stop("sigma_mu2 must be positive", call. = FALSE)
  sigma_hat <- ts_sigma_hat(x.train, y.train)
  if (is.null(lambda)) lambda <- sigma_hat^2 * stats::qchisq(0.1, df = nu) / nu
  if (!(lambda > 0)) stop("lambda must be positive", call. = FALSE)

  if (is.null(n.cuts)) n.cuts <- if (cutpoints == "grid") 99L else 100L
  cuts <- ts_cutpoints(x.train, rule = cutpoints, C = n.cuts)
  data <- ts_prepare_data(x.train, x.test, cuts, n.min, alpha, beta,
                          table.max = control$table.max, yc = yc,
                          compress = control$compress, grid = identical(cutpoints, "grid"))

  fixed_mode <- identical(control$ensemble, "fixed")
  if (fixed_mode && control$M.fixed > M.max) stop("M.fixed must be <= M.max", call. = FALSE)
  M_prior <- M.max * a.theta / (a.theta + b.theta)
  params <- ts_params(M.max, a.theta, b.theta, alpha, beta, sigma_mu2, nu, lambda,
                      tau2.mode = tau2.mode, M_prior = M_prior,
                      sigma2.fixed = sigma2.fixed, sigma2.init = if (sigma_hat > 0) sigma_hat^2 else lambda,   # positive start (constant y)
                      control = control)
  params$store_trees <- isTRUE(store.trees)
  params$intercept <- isTRUE(intercept); params$sigma_int2 <- as.numeric(sigma_int2)

  # count warm-up: the first floor(warm.frac * n.burn) burn-in sweeps keep the count at its initial value
  params$warm_sweeps <- as.integer(floor(control$warm.frac * n.burn))
  res <- ts_native(".ts_run")(data, params, data$Yc, as.integer(n.burn), as.integer(n.iter),
                 as.integer(thin), isTRUE(store.train), !is.null(x.test),
                 isTRUE(store.w), isTRUE(verbose))
  if (fixed_mode && any(res$M_trace != control$M.fixed))     # the conditional target keeps M fixed
    stop("internal error: the active count changed in the fixed-size mode", call. = FALSE)
  f_train <- if (isTRUE(store.train)) {
    if (is.null(data$w)) res$f_train else res$f_train[, data$labels, drop = FALSE]
  } else NULL

  # Rao--Blackwellised probability function of M_eff, truncated, with
  # batch-jackknife standard errors (App. C); post-processing only
  rbx <- if (isTRUE(control$rb)) {
    ts_rb_estimate(res$rb, M_post = res$M_trace[seq_len(length(res$M_trace) - n.burn) + n.burn], params = params,
                   c.RB = if (is.null(control$rb.c)) 25L else control$rb.c)
  } else NULL

  out <- list(
    f_train_samples = if (isTRUE(store.train)) f_train + y_bar else NULL,
    f_test_samples  = if (!is.null(x.test)) res$f_test + y_bar else NULL,
    M_eff_samples   = res$M,
    sigma2_samples  = res$sigma2,
    mu0_samples     = if (isTRUE(intercept)) res$mu0 else NULL,       # intercept draws (centred scale; f includes them)
    intercept       = isTRUE(intercept),
    sigma_int2      = if (isTRUE(intercept)) sigma_int2 else NA_real_,
    theta_samples   = res$theta,
    w_samples       = if (isTRUE(store.w)) res$w else NULL,
    Nleaf_samples   = res$Nleaf,
    M_trace         = res$M_trace,
    accept          = res$counts,
    time            = res$seconds,
    time_trace      = res$time_trace,    # elapsed seconds after sweeps 1000, 2000, ... (burn-in included)
    loglik_samples  = res$loglik,        # log L(Y | x) of every stored draw (true variance)
    G_mean_samples  = res$G_mean, G_max_samples = res$G_max, depth_max_samples = res$depth_max,
    debug           = res$debug,
    trees           = if (isTRUE(store.trees)) res$trees else NULL,
    y_bar           = y_bar,
    profile         = res$profile,
    rb_pmf          = if (isTRUE(control$rb)) rbx$pmf else NULL,
    rb              = if (isTRUE(control$rb)) rbx else NULL,
    rb_params       = params[c("Mmax", "eps_p", "H_S", "H", "H_p", "H_A")],
    n_stumps_samples = res$n_stumps,
    n_rows          = nrow(data$Xb),
    compressed      = !is.null(data$w),
    Z1              = res$Z1,
    x.test.bins     = if (!is.null(x.test)) data$Xtb else NULL,
    n.min           = n.min,
    control         = control,
    sigma_mu2       = sigma_mu2,
    lambda          = lambda,
    nu              = nu,
    sigma_hat       = sigma_hat,
    tau2            = if (tau2.mode == "fixed") sigma_mu2 / M_prior else NA_real_,
    tau2.mode       = tau2.mode,
    cutpoints       = cuts,
    cut.rule        = cutpoints,
    call = cl, M.max = M.max, a.theta = a.theta, b.theta = b.theta,
    n.train = n, n.test = if (!is.null(x.test)) nrow(x.test) else 0L,
    n.iter = n.iter, n.burn = n.burn, thin = thin,
    pt = res$pt,
    leaf.scale      = leaf.scale,
    ids = ts_make_ids(M.max, a.theta, b.theta, alpha, beta, sigma_mu2, nu, lambda, sigma2.fixed, tau2.mode,
                      cutpoints, n.cuts, n.min, control, leaf.scale = leaf.scale,
                      sigma_mu2_user = if (sigma_mu2_user) sigma_mu2 else NULL,
                      intercept = isTRUE(intercept), sigma_int2_user = if (sigma_int2_user) sigma_int2 else NULL)
  )
  structure(out, class = "SizeBART")
}

#' Tuning constants of the SizeBART sampler
#'
#' Defaults are those of Section 3.3 ("Defaults and cost").
#' @param rho Move-type probabilities (grow, prune, change, cut-point redraw)
#'   for a non-stump tree (default (0.25, 0.25, 0.1, 0.4), Sec. 3.3). A
#'   length-3 vector means no redraw (\eqn{\rho_Q = 0}).
#' @param H.T Structure steps per visit before the leaf draw (Lemma TreeKernel;
#'   default 1).
#' @param omega Weight of the prior component in the birth proposal \eqn{q_T}.
#' @param H Birth--death proposals per sweep.
#' @param H.S In-scan partner-stump proposals after each backfitting update
#'   (App. C; default 1).
#' @param omega.p Stump weight of the partner proposal \eqn{q_p}.
#' @param H.p Partner steps per sweep (default 10, Sec. 3.3; Study 4.1 uses 25).
#' @param omega.g Probability that a partner step is a graft--ungraft step
#'   (App. C; default 1/2).
#' @param H.A Absorb--extract proposals per sweep (App. C; default 0).
#' @param H.I Internal cut-point redraws per sweep, in expectation (App. C; default 3; 0 = off). A redraw picks an
#'   internal node of the visited tree uniformly, keeps its variable and draws its cut-point from the exact
#'   conditional with the leaves integrated, re-partitioning the subtree below it. They are spread over the tree
#'   visits: each visit applies floor(r) + Bernoulli(r - floor(r)) redraws, r = H.I / M. Off during the count
#'   warm-up.
#' @param warm.frac Count warm-up (App. C; default 0.5; 0 = off): the first \code{floor(warm.frac * n.burn)}
#'   burn-in sweeps keep the number of trees at its initial value \code{M.init} (every count-changing move off).
#'   The rest of the burn-in runs the complete sampler, so the count itself is burnt in before draws are kept.
#'   Burn-in only: the target is unchanged.
#' @param eps.p Probability that the partner coin of a sweep is off, which
#'   skips the in-scan, partner and absorb--extract moves. Must be > 0 for the
#'   ergodicity argument of Prop. Sweep; 0 is accepted for verification only.
#' @param M.init Initial number of stumps (default \eqn{\lceil M_{\max} a/(a+b)\rceil}).
#' @param lik.off,geweke Test modes (likelihood switched off; successive-
#'   conditional simulation of Y). Not for data analysis.
#' @param table.max Maximum size of the bivariate bin-count table.
#' @param debug.check Recompute and verify all running quantities after every
#'   sweep (slow; for testing).
#' @param compress Bin classes of Lemma BinClass: \code{"auto"} (compress when
#'   the number of distinct bin vectors is at most n/2, App. C),
#'   \code{TRUE} or \code{FALSE}. The chain's kernel does not depend on it.
#' @param rb Accumulate the Rao--Blackwellised probability function of
#'   \eqn{M_{\mathrm{eff}}} (App. C; default \code{TRUE}; outputs
#'   \code{rb_pmf} and \code{rb}, see \code{\link{SizeBART_meff}}).
#' @param rb.groups The set \eqn{\mathcal{G}_{\mathrm{RB}}} of recorded groups,
#'   a subset of \code{c("scan", "bd", "partner", "ae")}. Default (\code{NULL}):
#'   \code{c("scan", "bd", "partner")}, plus \code{"ae"} when \code{H.A > 0}.
#' @param rb.c,rb.b Minimum count \eqn{c_{\mathrm{RB}}} (sweeps, default 25)
#'   and batch length \eqn{b_{\mathrm{RB}}} (sweeps, default 500).
#' @param fused Fused leaf-sum and structure pass (App. C; the same
#'   kernel; \code{FALSE} only for testing).
#' @param profile Per-kernel wall-clock timers (output \code{profile}).
#' @param lazy.death Decide single-split deaths in (ii) from a cheap exact
#'   lower bound on the ratio first (the same accept/reject decision for the
#'   same uniform; FALSE only for testing).
#' @param ensemble \code{"adaptive"} (default; \eqn{M_{\mathrm{eff}}} is
#'   learned) or \code{"fixed"}: the SizeBART posterior conditional on
#'   \eqn{M_{\mathrm{eff}} = } \code{M.fixed}, with the same tree, leaf
#'   (\eqn{\tau^2 = \sigma_\mu^2/M_{fixed}}) and noise priors. Every
#'   count-changing move is switched off (birth--death, in-scan stump, partner,
#'   graft--ungraft, absorb--extract); tree, leaf and
#'   \eqn{\sigma^2} updates are the same code as in the adaptive mode.
#' @param M.fixed Number of trees of the fixed-size mode (required when
#'   \code{ensemble = "fixed"}; at most \code{M.max}).
#' @param g.refresh Exact auxiliary refresh (an optional kernel,
#'   off by default and not used in the paper): every \code{g.refresh} sweeps the auxiliary counts are
#'   redrawn as \eqn{G = H_1 + H_2 - 1} from two GeomCount experiments
#'   (0 = off, default). With a certified \eqn{Z_X = 1}, \eqn{G = 1}.
#' @param g.refresh.k Number of active trees refreshed, chosen uniformly given
#'   \eqn{M} (0 = all, default).
#' @param temper Replica exchange (an optional kernel, not used in the paper): \code{NULL} (off,
#'   default) or a list with \code{betas}, a strictly decreasing ladder of
#'   likelihood exponents starting at 1 and ending at a value \eqn{\ge 0}. One
#'   chain per exponent; complete-state swaps of neighbouring temperatures after
#'   every round of sweeps (alternating even and odd pairs). Draws come from the
#'   exponent-1 chain. The reported time is the total over all replicas.
#' @param init Initial state: \code{"stumps"} (default; \code{M.init} stumps) or
#'   \code{"prior"} (\code{M.init} trees drawn from the restricted tree prior with
#'   leaves from their prior), for dispersed starts. Does not change the target.
#' @param y.center \code{"mean"} (Algorithm 1) or \code{"midrange"}; the latter
#'   is not the model of the paper and exists only for the fixed-K ablation
#'   against \code{dbarts}.
#' @export
SizeBART_control <- function(rho = c(0.25, 0.25, 0.1, 0.4), H.T = 1L, omega = 0.5, H = 10L, H.S = 1L,
                           omega.p = 0.5, H.p = 10L, omega.g = 0.5, H.A = 0L, H.I = 3, warm.frac = 0.5,
                           eps.p = 0.05, M.init = NULL,
                           lik.off = FALSE, geweke = FALSE, table.max = 2^22,
                           debug.check = FALSE,
                           compress = "auto", rb = TRUE, rb.groups = NULL, rb.c = 25L, rb.b = 500L,
                           profile = FALSE, y.center = c("mean", "midrange"), lazy.death = TRUE,
                           fused = TRUE,
                           ensemble = c("adaptive", "fixed"), M.fixed = NULL,
                           g.refresh = 0L, g.refresh.k = 0L, temper = NULL,
                           init = c("stumps", "prior")) {
  init <- match.arg(init)
  ensemble <- match.arg(ensemble)
  if (length(H.I) != 1L || !is.finite(H.I) || H.I < 0) stop("H.I must be a non-negative number", call. = FALSE)
  if (length(warm.frac) != 1L || !is.finite(warm.frac) || warm.frac < 0 || warm.frac >= 1)
    stop("warm.frac must be in [0, 1)", call. = FALSE)
  for (v in c("g.refresh", "g.refresh.k")) { x <- get(v)
    if (length(x) != 1L || !is.finite(x) || x < 0 || x != round(x)) stop(v, " must be a non-negative integer", call. = FALSE) }
  if (!is.null(temper)) {
    b <- temper$betas
    if (!is.numeric(b) || length(b) < 2L || b[1] != 1 || any(diff(b) >= 0) || any(b < 0))
      stop("temper$betas must be a strictly decreasing ladder starting at 1 and ending at a value >= 0", call. = FALSE)
    if (isTRUE(geweke)) stop("temper is not available in the Geweke test mode", call. = FALSE)
    rb <- FALSE
  }
  if (ensemble == "fixed") {
    if (is.null(M.fixed) || length(M.fixed) != 1L || M.fixed < 1 || M.fixed != round(M.fixed))
      stop("ensemble = \"fixed\" needs a positive integer M.fixed", call. = FALSE)
    if (!is.null(M.init) && M.init != M.fixed) stop("M.init must equal M.fixed (or be NULL) when ensemble = \"fixed\"", call. = FALSE)
    M.init <- as.integer(M.fixed)
    # every count-changing kernel off; tree, leaf and sigma^2 updates unchanged
    H <- 0L; H.S <- 0L; H.p <- 0L; H.A <- 0L
    g.refresh <- 0L                        # no count-changing move: G does not enter any transition
    rb <- FALSE
  } else if (!is.null(M.fixed)) stop("M.fixed is used only with ensemble = \"fixed\"", call. = FALSE)
  if (eps.p == 0) warning("eps.p = 0: the ergodicity argument of Prop. Sweep needs eps.p > 0 (verification use only)")
  y.center <- match.arg(y.center)
  if (length(rho) == 3L) rho <- c(rho, 0)
  if (length(rho) != 4L || any(rho < 0) || abs(sum(rho) - 1) > 1e-12 || rho[1] <= 0 || rho[2] <= 0)
    stop("rho must be (grow, prune, change, redraw) probabilities summing to 1, with grow, prune > 0", call. = FALSE)
  if (is.null(rb.groups)) rb.groups <- c("scan", "bd", "partner", if (H.A > 0) "ae")
  rb.groups <- match.arg(rb.groups, c("scan", "bd", "partner", "ae"), several.ok = TRUE)
  list(rho = rho, H.T = as.integer(H.T), omega = omega, H = as.integer(H), H.S = as.integer(H.S), omega.p = omega.p,
       H.p = as.integer(H.p), omega.g = omega.g, H.A = as.integer(H.A), H.I = as.numeric(H.I), warm.frac = as.numeric(warm.frac), eps.p = eps.p, M.init = M.init,
       lik.off = lik.off, geweke = geweke, table.max = table.max,
       debug.check = debug.check,
       compress = compress, rb = rb, rb.groups = rb.groups, rb.c = as.integer(rb.c), rb.b = as.integer(rb.b),
       profile = profile, y.center = y.center, lazy.death = lazy.death, fused = fused,
       ensemble = ensemble, M.fixed = if (is.null(M.fixed)) NULL else as.integer(M.fixed),
       g.refresh = as.integer(g.refresh), g.refresh.k = as.integer(g.refresh.k), temper = temper, init = init)
}

#' Identifiers of the target and of the transition kernel of a fit
#'
#' Each fit keeps a target identifier (prior and calibration choices:
#' changing any of them changes the posterior) separate from a kernel
#' identifier (the update schedule: changing it leaves the posterior unchanged).
#' Both are stored in every fit (\code{fit$ids}).
#' @param fit A \code{SizeBART} fit.
#' @return List with \code{target_id}, \code{kernel_id} and their components.
#' @export
SizeBART_ids <- function(fit) fit$ids

#' @keywords internal
#' @noRd
ts_make_ids <- function(M.max, a.theta, b.theta, alpha, beta, sigma_mu2, nu, lambda, sigma2.fixed, tau2.mode,
                        cutpoints, n.cuts, n.min, control, leaf.scale = 1, sigma_mu2_user = NULL,
                        intercept = FALSE, sigma_int2_user = NULL) {
  # the target: sigma_mu2 and lambda enter through their calibration rules; their data values are kept
  # in the component list but not in the identifier, so that one target id covers all data sets
  tgt <- list(model = "SizeBART", M.max = M.max, a.theta = a.theta, b.theta = b.theta, alpha = alpha, beta = beta,
              n.min = n.min, cut.rule = cutpoints, n.cuts = n.cuts, tau2.mode = tau2.mode, nu = nu,
              sigma2.fixed = if (is.null(sigma2.fixed)) NA else sigma2.fixed, y.center = control$y.center,
              ensemble = control$ensemble, M.fixed = if (is.null(control$M.fixed)) NA else control$M.fixed)
  # non-default leaf scales enter the identifier (the default leaves it unchanged)
  if (leaf.scale != 1) tgt$leaf.scale <- leaf.scale
  if (!is.null(sigma_mu2_user)) tgt$sigma_mu2.user <- signif(sigma_mu2_user, 10)
  # the intercept enters the identifier only when it is on
  if (isTRUE(intercept)) tgt$intercept <- if (is.null(sigma_int2_user)) "N(0, range rule)" else signif(sigma_int2_user, 10)
  ker <- list(rho = control$rho, H.T = control$H.T, omega = control$omega, H = control$H, H.S = control$H.S,
              omega.p = control$omega.p, H.p = control$H.p, omega.g = control$omega.g, H.A = control$H.A,
              # H.bs, H.sg, mix, H.gc and gc.every are reserved fields of the identifier, always at their off values
              eps.p = control$eps.p, H.bs = 0L, H.sg = 0L, mix = list(),
              g.refresh = control$g.refresh, g.refresh.k = control$g.refresh.k,
              H.gc = 0L, gc.every = 1L, temper = control$temper$betas)
  # the internal redraw and the count warm-up enter the identifier only when they are on
  if (isTRUE(control$H.I > 0)) ker$H.I <- control$H.I
  if (isTRUE(control$warm.frac > 0)) ker$warm.frac <- control$warm.frac
  short <- function(x) ts_digest(paste(deparse(x), collapse = ""))
  base <- "std"
  extras <- c(if (isTRUE(control$g.refresh > 0)) sprintf("ar%d", control$g.refresh),
              if (!is.null(control$temper)) sprintf("pt%d", length(control$temper$betas)))
  list(target_id = paste0("T-", short(tgt)), kernel_id = paste0("K-", paste(c(base, extras), collapse = "+"), "-", short(ker)),
       target = c(tgt, list(sigma_mu2 = sigma_mu2, lambda = lambda)), kernel = ker)
}

# dependency-free string digest for identifiers only: two polynomial hashes modulo the prime
# 2^31 - 1 (exact in double precision), printed as hexadecimal
ts_digest <- function(x) {
  b <- as.integer(charToRaw(enc2utf8(x))); P <- 2147483647
  h1 <- 0; h2 <- 7
  for (v in b) { h1 <- (h1 * 131 + v) %% P; h2 <- (h2 * 257 + v + 1) %% P }
  sprintf("%08x%08x", as.integer(h1), as.integer(h2))
}

#' Recommended run length
#'
#' 1000 burn-in sweeps and 1000 draws at thinning 5 (6000 sweeps), the
#' predictive schedule of the paper.
#' @return List with \code{n.burn}, \code{n.iter}, \code{thin}.
#' @examples
#' s <- SizeBART_schedule()
#' \dontrun{fit <- do.call(SizeBART, c(list(x.train = X, y.train = y), s))}
#' @export
SizeBART_schedule <- function() list(n.burn = 1000L, n.iter = 1000L, thin = 5L)

# ---- internal helpers -------------------------------------------------------

ts_sigma_hat <- function(x, y) {
  n <- nrow(x); p <- ncol(x)
  if (p < n - 1) {
    s <- suppressWarnings(summary(stats::lm(y ~ x))$sigma)   # constant y: "essentially perfect fit"
    if (is.finite(s) && s > 0) return(s)
  }
  stats::sd(y)
}

#' Cut-point rules G1 (fixed grid) and G2 (data grid) of App. C
#' @keywords internal
#' @noRd
ts_cutpoints <- function(x, rule = c("data", "grid"), C = 100L) {
  rule <- match.arg(rule)
  lapply(seq_len(ncol(x)), function(j) {
    if (rule == "grid") {
      if (any(x[, j] < 0 | x[, j] > 1))
        warning("fixed grid assumes covariates on [0,1]; column ", j, " is outside")
      return((1:C) / (C + 1))
    }
    u <- sort(unique(x[, j]))
    U <- length(u)
    if (U <= 1) return(numeric(0))
    if (U <= C + 1) return((u[-1] + u[-U]) / 2)
    u[1] + (1:C) * (u[U] - u[1]) / (C + 1)
  })
}

#' Bin indices b_ij = #{l : c_jl <= x_ij} (ties go right)
#' @keywords internal
#' @noRd
ts_bin <- function(x, cuts) {
  b <- vapply(seq_len(ncol(x)), function(j) {
    if (length(cuts[[j]]) == 0) return(integer(nrow(x)))
    findInterval(x[, j], cuts[[j]])
  }, integer(nrow(x)))
  matrix(as.integer(b), nrow(x), ncol(x))
}

#' Binned design on the bin classes of Lemma BinClass (App. C)
#' @keywords internal
#' @noRd
ts_prepare_data <- function(x, x.test, cuts, n.min, alpha, beta, table.max = 2^22,
                            yc = NULL, compress = "auto", grid = FALSE) {
  C <- vapply(cuts, length, integer(1))
  if (any(C > 65535)) stop("at most 65535 cut-points per covariate")
  Xb <- ts_bin(x, cuts)
  n <- nrow(Xb)
  if (is.null(yc)) yc <- numeric(n)
  key <- if (ncol(Xb) == 1L) as.character(Xb[, 1]) else do.call(paste, c(as.data.frame(Xb), sep = "\r"))
  ukey <- unique(key)
  lab <- match(key, ukey)
  nu <- length(ukey)
  wts <- tabulate(lab, nu)
  # Z1 [App. C]: fixed grid and every one of the J = prod(C_j + 1) cells holds >= n_min points
  logJ <- sum(log(C + 1))
  Z1 <- isTRUE(grid) && logJ <= log(n / n.min) + 1e-9 && nu == round(exp(logJ)) && all(wts >= n.min)
  use <- if (identical(compress, "auto")) nu <= n / 2 else isTRUE(compress)
  if (use) {
    first <- match(seq_len(nu), lab)
    ybar <- as.numeric(rowsum(yc, lab, reorder = TRUE)) / wts
    Qw <- sum((yc - ybar[lab])^2)
    list(Xb = Xb[first, , drop = FALSE], C = as.integer(C), nmin = as.integer(n.min),
         alpha = alpha, beta = beta, w = as.numeric(wts), Qw = Qw, Z1 = Z1,
         Xtb = if (!is.null(x.test)) ts_bin(as.matrix(x.test), cuts) else NULL,
         tableMax = as.integer(min(table.max, .Machine$integer.max)),
         Yc = ybar, labels = lab, first = first)
  } else {
    list(Xb = Xb, C = as.integer(C), nmin = as.integer(n.min), alpha = alpha, beta = beta,
         w = NULL, Qw = 0, Z1 = Z1,
         Xtb = if (!is.null(x.test)) ts_bin(as.matrix(x.test), cuts) else NULL,
         tableMax = as.integer(min(table.max, .Machine$integer.max)),
         Yc = yc, labels = seq_len(n), first = seq_len(n))
  }
}

#' @keywords internal
#' @noRd
ts_params <- function(M.max, a.theta, b.theta, alpha, beta, sigma_mu2, nu, lambda,
                      tau2.mode = "scaled", M_prior = NULL, sigma2.fixed = NULL,
                      sigma2.init = 1, control = SizeBART_control()) {
  if (is.null(M_prior)) M_prior <- M.max * a.theta / (a.theta + b.theta)
  list(Mmax = as.integer(M.max), a_theta = a.theta, b_theta = b.theta,
       alpha = alpha, beta = beta, sigma_mu2 = sigma_mu2, nu = nu, lambda = lambda,
       fixed_tau = identical(tau2.mode, "fixed"),
       tau2_fixed = sigma_mu2 / M_prior,
       rho = as.numeric(control$rho), omega = control$omega, H = as.integer(control$H),
       omega_p = control$omega.p, H_p = as.integer(control$H.p), eps_p = control$eps.p,
       H_S = as.integer(if (is.null(control$H.S)) 1L else control$H.S),
       omega_g = if (is.null(control$omega.g)) 0.5 else control$omega.g,
       H_A = as.integer(if (is.null(control$H.A)) 0L else control$H.A),
       H_I_sweep = if (is.null(control$H.I)) 0 else as.numeric(control$H.I),
       warm_sweeps = 0L,                     # set by SizeBART() from warm.frac and n.burn
       H_T = as.integer(if (is.null(control$H.T)) 1L else control$H.T),
       fused = !isFALSE(control$fused),
       rb = isTRUE(control$rb), profile = isTRUE(control$profile),
       rb_mask = ts_rb_mask(if (is.null(control$rb.groups))
                              c("scan", "bd", "partner", if (isTRUE(control$H.A > 0)) "ae")
                            else control$rb.groups),
       rb_b = as.integer(if (is.null(control$rb.b)) 500L else control$rb.b),
       lazy_death = !isFALSE(control$lazy.death),
       lik_off = isTRUE(control$lik.off), geweke = isTRUE(control$geweke),
       sigma_fixed = !is.null(sigma2.fixed),
       sigma2_init = if (!is.null(sigma2.fixed)) sigma2.fixed else sigma2.init,
       M_init = if (is.null(control$M.init)) -1L else as.integer(control$M.init),
       debug_check = isTRUE(control$debug.check),
       g_refresh = as.integer(if (is.null(control$g.refresh)) 0L else control$g.refresh),
       g_refresh_k = as.integer(if (is.null(control$g.refresh.k)) 0L else control$g.refresh.k),
       init_prior = identical(control$init, "prior"),
       pt_betas = if (is.null(control$temper)) NULL else as.numeric(control$temper$betas))
}
