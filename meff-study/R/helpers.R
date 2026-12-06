# =============================================================================
# Helpers of the count-mixing study (copied from simulations/R/common.R where noted, so the seeds and the data
# generation are those of the other studies).
# =============================================================================
`%||%` <- function(a, b) if (is.null(a)) b else a

# string hash -> seed (identical to simulations/R/common.R)
hash_seed <- function(...) {
  s <- paste(c(...), collapse = "|"); h <- 0
  for (ch in utf8ToInt(s)) h <- (h * 131 + ch) %% 2147483629
  as.integer(h + 1)
}

is_quick <- function() isTRUE(nzchar(Sys.getenv("MEFF_QUICK")))
out_root <- function() Sys.getenv("MEFF_OUT_ROOT", if (is_quick()) file.path("tmp", "quick_output") else "output")

# log predictive density of new responses (identical to simulations/R/common.R)
lpd_score <- function(fd, sig, y) {
  S <- nrow(fd); sg <- sig[round(seq(1, length(sig), length.out = S))]
  mean(vapply(seq_along(y), function(i) { l <- stats::dnorm(y[i], fd[, i], sg, log = TRUE); mx <- max(l); mx + log(mean(exp(l - mx))) }, 0))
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

run_meta <- function() {
  pk <- function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
  stamp_file <- tryCatch(file.path(getNamespaceInfo("SizeBART", "path"), "SizeBART_source_stamp.csv"), error = function(e) "")
  list(time = format(Sys.time(), tz = "UTC", usetz = TRUE), host = Sys.info()[["nodename"]], R = R.version.string,
       cpu = tryCatch(if (file.exists("/proc/cpuinfo")) sub(".*: ", "", grep("model name", readLines("/proc/cpuinfo"), value = TRUE)[1])
                      else system("sysctl -n machdep.cpu.brand_string", intern = TRUE), error = function(e) NA_character_),
       SizeBART = pk("SizeBART"), dbarts = pk("dbarts"), posterior = pk("posterior"),
       SizeBART_build_stamp = if (nzchar(stamp_file) && file.exists(stamp_file)) utils::read.csv(stamp_file, stringsAsFactors = FALSE) else NULL,
       slurm = Sys.getenv(c("SLURM_JOB_ID", "SLURM_ARRAY_TASK_ID", "SLURM_JOB_PARTITION")),
       code_version = Sys.getenv("MEFF_CODE_VERSION", NA_character_), quick = is_quick())
}

load_study <- function() {
  for (f in c("protocol.R", "R/helpers.R", "R/dgp.R", "R/metrics.R")) sys.source(f, envir = globalenv())
  suppressPackageStartupMessages({ library(SizeBART); library(dbarts); library(posterior) })
  if (packageVersion("SizeBART") < PROTOCOL$SizeBART_min) stop("SizeBART >= ", PROTOCOL$SizeBART_min, " required; loaded ", packageVersion("SizeBART"), call. = FALSE)
  if (packageVersion("dbarts") < PROTOCOL$dbarts_min) stop("dbarts >= ", PROTOCOL$dbarts_min, " required", call. = FALSE)
  invisible(TRUE)
}
