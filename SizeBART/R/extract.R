#' Extract posterior quantities from a SizeBART fit.
#'
#' Generic function for extracting specific components of a \code{SizeBART} fit.
#' Currently supported types:
#' \describe{
#'   \item{\code{"M_eff"}}{Posterior samples of the effective number of trees
#'     \eqn{M_{\mathrm{eff}}^{(q)} = \sum_m w_m^{(q)}}.}
#'   \item{\code{"theta"}}{Posterior samples of the inclusion probability.}
#'   \item{\code{"sigma2"}}{Posterior samples of the residual variance.}
#'   \item{\code{"f_train"}}{Posterior samples of f at training covariates.}
#'   \item{\code{"f_test"}}{Posterior samples of f at test covariates (if any).}
#'   \item{\code{"w"}}{Inclusion-indicator matrix (iterations x M_max).}
#'   \item{\code{"inclusion_prob"}}{Marginal posterior inclusion probabilities
#'     \eqn{\Pr(w_m = 1 \mid Y)} per tree.}
#' }
#'
#' @param object A \code{SizeBART} fit.
#' @param type One of the supported strings above.
#' @param ... Ignored.
#' @return The requested posterior quantity.
#' @export
extract <- function(object, ...) UseMethod("extract")

#' @rdname extract
#' @export
extract.SizeBART <- function(object, type = c("M_eff", "theta", "sigma2",
                                            "f_train", "f_test",
                                            "w", "inclusion_prob"), ...) {
  type <- match.arg(type)
  switch(type,
    M_eff          = object$M_eff_samples,
    theta          = object$theta_samples,
    sigma2         = object$sigma2_samples,
    f_train        = object$f_train_samples,
    f_test         = object$f_test_samples,
    w              = object$w_samples,
    # Rao-Blackwellised: labels are exchangeable, Pr(w_m = 1 | Y) = E[M_eff | Y] / M.max
    inclusion_prob = rep(mean(object$M_eff_samples) / object$M.max, object$M.max)
  )
}
