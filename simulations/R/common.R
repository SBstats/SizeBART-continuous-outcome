# =============================================================================
# Shared helpers of the simulation studies (SizeBART >= 0.0.0: model with intercept, default sampler).
#   enter_sims_dir()                 setwd() to simulations/ from the script path
#   is_quick(), out_root()           quick test mode (SIZEBART_QUICK_TEST=1 -> tmp/quicktest_output)
#   hash_seed(...)                   deterministic seed per (study, stream, indices) key
#   run_meta(...)                    software / hardware record stored in every result file
#   fn_metrics(), lpd_score(), ess_safe(), meff_summary()
#   save_result_atomic(obj, path)    write to a temp file, then rename (a killed task leaves no partial file)
#   done_file(path, tag)             TRUE if a result file exists, is readable and carries the protocol tag
# =============================================================================
`%||%` <- function(a, b) if (is.null(a)) b else a

enter_sims_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE); f <- a[grep("^--file=", a)]
  here <- if (length(f)) dirname(normalizePath(sub("^--file=", "", f))) else getwd()
  d <- normalizePath(file.path(here, "..")); setwd(d); invisible(d)
}
load_common <- function() {
  for (f in c("R/common.R", "R/dgp.R", "R/methods.R", "protocol.R")) sys.source(f, envir = globalenv())
  suppressPackageStartupMessages({ library(SizeBART); library(dbarts) })
  if (packageVersion("SizeBART") < PROTOCOL$SizeBART_min)
    stop("SizeBART >= ", PROTOCOL$SizeBART_min, " required; loaded ", packageVersion("SizeBART"), " from ", find.package("SizeBART"), call. = FALSE)
  invisible(TRUE)
}

is_quick <- function() isTRUE(nzchar(Sys.getenv("SIZEBART_QUICK_TEST")))
out_root <- function() Sys.getenv("SIZEBART_OUT_ROOT", if (is_quick()) file.path("tmp", "quicktest_output") else "output")

# string hash -> seed; every (study, stream, indices) key gets its own seed (slurm/check_seeds.R checks distinctness)
hash_seed <- function(...) {
  s <- paste(c(...), collapse = "|"); h <- 0
  for (ch in utf8ToInt(s)) h <- (h * 131 + ch) %% 2147483629
  as.integer(h + 1)
}

run_meta <- function(...) {
  pk <- function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
  stamp_file <- tryCatch(file.path(getNamespaceInfo("SizeBART", "path"), "SizeBART_source_stamp.csv"), error = function(e) "")
  list(time = format(Sys.time(), tz = "UTC", usetz = TRUE), host = Sys.info()[["nodename"]], R = R.version.string,
       cpu = tryCatch(if (file.exists("/proc/cpuinfo")) sub(".*: ", "", grep("model name", readLines("/proc/cpuinfo"), value = TRUE)[1])
                      else system("sysctl -n machdep.cpu.brand_string", intern = TRUE), error = function(e) NA_character_),
       SizeBART = pk("SizeBART"), dbarts = pk("dbarts"),
       SizeBART_build_stamp = if (nzchar(stamp_file) && file.exists(stamp_file)) utils::read.csv(stamp_file, stringsAsFactors = FALSE) else NULL,
       threads = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")),
       slurm = Sys.getenv(c("SLURM_JOB_ID", "SLURM_ARRAY_TASK_ID", "SLURM_JOB_PARTITION")),
       code_version = Sys.getenv("SIZEBART_CODE_VERSION", NA_character_), quick = is_quick(), ...)
}

# f_draws: draws x test points; f0: true f; sigma_draws + y_test: log predictive density of new responses
fn_metrics <- function(f_draws, f0, sigma_draws = NULL, y_test = NULL) {
  out <- c(rmse = sqrt(mean((colMeans(f_draws) - f0)^2)))
  if (!is.null(sigma_draws) && !is.null(y_test)) out <- c(out, lpd = lpd_score(f_draws, sigma_draws, y_test))
  out
}
lpd_score <- function(fd, sig, y) {
  S <- nrow(fd); sg <- sig[round(seq(1, length(sig), length.out = S))]
  mean(vapply(seq_along(y), function(i) { l <- stats::dnorm(y[i], fd[, i], sg, log = TRUE); mx <- max(l); mx + log(mean(exp(l - mx))) }, 0))
}
ess_safe <- function(x) tryCatch(if (length(unique(x)) > 1) as.numeric(coda::effectiveSize(x)) else NA_real_, error = function(e) NA_real_)
meff_summary <- function(M, Mmax = 200L) {
  q <- stats::quantile(M, c(0.025, 0.5, 0.975), type = 1, names = FALSE)
  c(mean = mean(M), sd = stats::sd(M), q025 = q[1], median = q[2], q975 = q[3], P_boundary = mean(M >= 0.9 * Mmax))
}

save_result_atomic <- function(obj, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  tmp <- tempfile(pattern = paste0(".", basename(path), ".tmp"), tmpdir = dirname(path)); ok <- FALSE
  on.exit(if (!ok) unlink(tmp), add = TRUE)
  saveRDS(obj, tmp)
  if (!file.rename(tmp, path)) stop("could not rename ", tmp, " to ", path, call. = FALSE)
  ok <- TRUE; invisible(path)
}
done_file <- function(path, tag) {
  if (!file.exists(path)) return(FALSE)
  x <- tryCatch(readRDS(path), error = function(e) NULL)
  !is.null(x) && identical(x$tag, tag)
}
result_tag <- function(study) list(study = study, protocol = PROTOCOL$version, quick = is_quick())
