#' Print, summary, and plot methods for SizeBART fits.
#'
#' @name SizeBART-methods
NULL

#' @export
print.SizeBART <- function(x, ...) {
  cat("SizeBART fit\n")
  cat("  Call: ", deparse(x$call, width.cutoff = 60L), "\n", sep = "")
  cat("  M.max =", x$M.max, "  n.train =", x$n.train,
      "  n.iter =", x$n.iter, "  n.burn =", x$n.burn, "\n")
  cat("  Posterior mean of M_eff: ",
      sprintf("%.1f", mean(x$M_eff_samples)), "\n")
  invisible(x)
}

#' @export
summary.SizeBART <- function(object, level = 0.95, ...) {
  alpha2 <- (1 - level) / 2
  qfun <- function(v) stats::quantile(v, c(alpha2, 0.5, 1 - alpha2))
  m_eff <- object$M_eff_samples

  out <- list(
    M_eff_summary = c(mean = mean(m_eff),
                      sd = stats::sd(m_eff),
                      qfun(m_eff)),
    theta_summary = c(mean = mean(object$theta_samples),
                      sd = stats::sd(object$theta_samples),
                      qfun(object$theta_samples)),
    sigma_summary = c(mean = mean(sqrt(object$sigma2_samples)),
                      sd = stats::sd(sqrt(object$sigma2_samples)),
                      qfun(sqrt(object$sigma2_samples))),
    n.iter = object$n.iter,
    M.max = object$M.max
  )
  class(out) <- "summary.SizeBART"
  out
}

#' @export
print.summary.SizeBART <- function(x, ...) {
  cat("SizeBART posterior summary (n.iter =", x$n.iter,
      "saved samples; M.max =", x$M.max, ")\n\n")
  cat("Effective number of trees (M_eff):\n")
  print(round(x$M_eff_summary, 2))
  cat("\nInclusion probability (theta):\n")
  print(round(x$theta_summary, 3))
  cat("\nResidual standard deviation (sigma):\n")
  print(round(x$sigma_summary, 3))
  invisible(x)
}

#' Diagnostic plots for a SizeBART fit.
#'
#' Produces three diagnostic plots in a 1x3 layout:
#' \enumerate{
#'   \item Trace plot of \eqn{M_{\mathrm{eff}}^{(q)}} across iterations
#'   \item Posterior histogram of \eqn{M_{\mathrm{eff}}}
#'   \item Marginal posterior inclusion probabilities \eqn{\Pr(w_m = 1 \mid Y)} per tree
#' }
#'
#' @param x A \code{SizeBART} fit.
#' @param ... Additional arguments passed to base graphics.
#' @export
plot.SizeBART <- function(x, ...) {
  oldpar <- graphics::par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(oldpar), add = TRUE)

  # 1. Trace
  plot(x$M_eff_samples, type = "l",
       xlab = "Iteration (post-burn-in)", ylab = expression(M[eff]),
       main = "Trace of effective tree count")

  # 2. Posterior histogram
  graphics::hist(x$M_eff_samples, breaks = 30,
                 xlab = expression(M[eff]),
                 main = "Posterior of effective tree count")

  # 3. Marginal inclusion probabilities
  # Labels are exchangeable (Prop. Collapsed): Pr(w_m = 1 | Y) = E[M_eff | Y] / M.max
  inc_probs <- rep(mean(x$M_eff_samples) / x$M.max, x$M.max)
  plot(seq_along(inc_probs), inc_probs, type = "h",
       xlab = "Tree index m", ylab = "Pr(w_m = 1 | Y)",
       main = "Marginal inclusion probabilities",
       ylim = c(0, 1))
  graphics::abline(h = 0.5, lty = 2, col = "gray")

  invisible(x)
}
