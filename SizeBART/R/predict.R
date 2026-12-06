#' Predict method for SizeBART fits.
#'
#' Returns posterior summaries of f at new covariate values. With
#' \code{store.trees = TRUE} at fit time the stored ensembles are evaluated at
#' \code{newdata} (binned with the fitted cut-points), so any covariate values
#' can be used. Without stored ensembles, \code{newdata} must bin identically
#' to the \code{x.test} supplied at fit time (checked; otherwise an error). If
#' \code{newdata} is \code{NULL}, summaries at the training points are returned.
#'
#' @param object A \code{SizeBART} fit.
#' @param newdata Optional matrix of new covariate values.
#' @param level Credible level for intervals (default 0.95).
#' @param draws Also return the n.iter x nrow(newdata) matrix of draws.
#' @param ... Ignored.
#'
#' @return A list with components \code{posterior_mean}, \code{lower},
#'   \code{upper} (and \code{draws} if requested).
#'
#' @export
predict.SizeBART <- function(object, newdata = NULL, level = 0.95, draws = FALSE, ...) {
  if (!is.null(newdata)) {
    if (!is.null(object$trees)) {
      newdata <- as.matrix(newdata)
      if (ncol(newdata) != length(object$cutpoints))
        stop("newdata must have the training columns", call. = FALSE)
      Xb <- ts_bin(newdata, object$cutpoints)
      samples <- ts_native(".ts_predict_trees")(object$trees, Xb) + object$y_bar
      if (!is.null(object$mu0_samples)) samples <- samples + object$mu0_samples   # draw-wise intercept
    } else {
      # Without stored ensembles only the x.test of the fit can be served.  The
      # posterior of f at x depends on x only through its bin vector, so the
      # stored draws are returned exactly when newdata bins identically to
      # x.test; anything else is an error (never a silent fallback).
      newdata <- as.matrix(newdata)
      same <- object$n.test > 0L && !is.null(object$x.test.bins) &&
        ncol(newdata) == length(object$cutpoints) &&
        nrow(newdata) == nrow(object$x.test.bins) &&
        identical(ts_bin(newdata, object$cutpoints), object$x.test.bins)
      if (!same) {
        stop("newdata differs from the x.test supplied at fit time: to predict at new ",
             "covariate values, fit with store.trees = TRUE (or refit with `x.test = newdata`).",
             call. = FALSE)
      }
      samples <- object$f_test_samples
    }
  } else {
    samples <- object$f_train_samples
    if (is.null(samples))
      stop("the fit has no training-point draws (store.train = FALSE): refit with store.train = TRUE, ",
           "or pass newdata", call. = FALSE)
  }

  alpha2 <- (1 - level) / 2
  out <- list(
    posterior_mean = colMeans(samples),
    lower          = apply(samples, 2, stats::quantile, probs = alpha2),
    upper          = apply(samples, 2, stats::quantile, probs = 1 - alpha2)
  )
  if (isTRUE(draws)) out$draws <- samples
  out
}

# small helper for `%||%` (if not already available)
`%||%` <- function(a, b) if (!is.null(a)) a else b
