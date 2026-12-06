#' Internal helper utilities for SizeBART
#'
#' @keywords internal
#' @noRd
NULL

#' Validate basic input shapes and types.
#'
#' @keywords internal
#' @noRd
validate_inputs <- function(x.train, y.train, M.max, a.theta, b.theta) {
  if (!is.matrix(x.train) && !is.data.frame(x.train)) {
    stop("`x.train` must be a matrix or data frame.", call. = FALSE)
  }
  if (!is.numeric(y.train)) {
    stop("`y.train` must be numeric.", call. = FALSE)
  }
  if (nrow(x.train) != length(y.train)) {
    stop("`x.train` and `y.train` must have the same number of observations.",
         call. = FALSE)
  }
  if (!is.numeric(M.max) || length(M.max) != 1L || M.max < 1L) {
    stop("`M.max` must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(a.theta) || a.theta <= 0 ||
      !is.numeric(b.theta) || b.theta <= 0) {
    stop("`a.theta` and `b.theta` must be positive.", call. = FALSE)
  }
  invisible(NULL)
}

#' Resolve a compiled entry point.
#'
#' Inside the installed package this is the namespace's own wrapper. The
#' simulation drivers \code{source()} the files in \code{R/} instead of
#' attaching the package; the \code{.Call} symbols then live only in the
#' installed namespace, which is loaded on demand.
#'
#' @keywords internal
#' @noRd
ts_native <- function(name) {
  if (!requireNamespace("SizeBART", quietly = TRUE))
    stop("the compiled 'SizeBART' package must be installed (R CMD INSTALL SizeBART)", call. = FALSE)
  get(name, envir = asNamespace("SizeBART"), inherits = FALSE)
}
