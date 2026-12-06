#!/usr/bin/env Rscript
# =============================================================================
# ONE-TIME setup of the count-mixing study (meff-study) on a SLURM cluster.
#
# Run ONCE on a login / dev node, from the meff-study/ folder, BEFORE
# submitting the job (and never while its tasks are running):
#
#   bash slurm/setup.sh        (which runs this script with R_LIBS=./Rlib)
#
# It
#   1. installs the CRAN dependencies into the user library (R_LIBS_USER);
#      dbarts must be >= 0.9.32 and is installed / upgraded into the user
#      library if the version R finds is older;
#   2. checks the dbarts ndpost semantics with a tiny fit (ndpost = 10,
#      keepevery = 5 must return 2 draws: ndpost counts post-burn-in iterations);
#   3. builds and installs the compiled SizeBART package from ../SizeBART into the STUDY library ./Rlib with
#      R CMD INSTALL --preclean --clean (so stale object files copied from another
#      machine are never linked, and none are left behind in ../SizeBART/src); the study library keeps this build
#      separate from any SizeBART that other projects install into the user library;
#   4. writes the build stamp INTO the installed package directory:
#      <lib>/SizeBART/SizeBART_source_stamp.csv (md5 of every SizeBART source file, plus
#      the dbarts version and the build time).
# Array tasks never install anything: they run slurm/check_env.R, which compares the
# ../SizeBART sources with the stamp of the SizeBART it actually loads.  (500 tasks
# compiling into the same library at once would corrupt it.)
# =============================================================================
repo <- "https://cloud.r-project.org"
cran_pkgs <- c("Rcpp", "dbarts", "coda", "R.utils", "posterior")
dbarts_min <- "0.9.32"

user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && !dir.exists(user_lib)) dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
lib <- if (nzchar(user_lib)) normalizePath(user_lib) else .libPaths()[1]
.libPaths(c(lib, .libPaths()))
cat("[install] user library:", lib, "\n")

# Legacy stamp from the old scheme (kept in the source tree, not tied to the build): remove.
if (file.exists(file.path("slurm", ".SizeBART_stamp"))) unlink(file.path("slurm", ".SizeBART_stamp"))

missing <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing)) {
  cat("[install] CRAN packages:", paste(missing, collapse = ", "), "\n")
  install.packages(missing, repos = repo, lib = lib)
}
still <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(still)) stop("[install] failed to install: ", paste(still, collapse = ", "), call. = FALSE)

# dbarts >= 0.9.32 (the version whose ndpost semantics the design and App C rely on)
if (packageVersion("dbarts") < dbarts_min) {
  cat("[install] dbarts", as.character(packageVersion("dbarts")), "found at", find.package("dbarts"),
      "is older than", dbarts_min, "; installing the current CRAN dbarts into", lib, "\n")
  install.packages("dbarts", repos = repo, lib = lib)
  if ("dbarts" %in% loadedNamespaces()) stop("[install] dbarts upgraded; re-run this script in a fresh R session", call. = FALSE)
}
if (packageVersion("dbarts") < dbarts_min)
  stop("[install] dbarts >= ", dbarts_min, " required; found ", as.character(packageVersion("dbarts")),
       " at ", find.package("dbarts"), call. = FALSE)

# dbarts ndpost semantics: ndpost counts post-burn-in ITERATIONS, ndpost / keepevery draws are kept
set.seed(1)
xb <- matrix(stats::runif(100), 50); yb <- stats::rnorm(50)
fb <- dbarts::bart(xb, yb, ndpost = 10L, nskip = 5L, keepevery = 5L, ntree = 5L, verbose = FALSE)
if (nrow(fb$yhat.train) != 2L || length(fb$sigma) != 2L)
  stop("[install] dbarts ndpost semantics differ: ndpost = 10, keepevery = 5 returned ",
       nrow(fb$yhat.train), " draws (expected 2)", call. = FALSE)
cat("[install] dbarts", as.character(packageVersion("dbarts")), "ndpost semantics ok (10 / 5 -> 2 draws)\n")

pkg_dir <- normalizePath("../SizeBART", mustWork = TRUE)
ts_lib <- file.path(getwd(), "Rlib"); dir.create(ts_lib, showWarnings = FALSE); ts_lib <- normalizePath(ts_lib)
.libPaths(c(ts_lib, .libPaths()))
cat("[install] building SizeBART from", pkg_dir, "\n")
status <- system2(file.path(R.home("bin"), "R"),
                  c("CMD", "INSTALL", "--preclean", "--clean", "--no-multiarch",
                    paste0("--library=", shQuote(ts_lib)), shQuote(pkg_dir)))
if (status != 0L) stop("[install] R CMD INSTALL SizeBART failed", call. = FALSE)

# Build stamp, written into the installed package (identical file list and format in check_env.R)
SizeBART_source_files <- function(pkg_dir)
  sort(c(list.files(file.path(pkg_dir, "R"), pattern = "[.]R$", full.names = TRUE),
         list.files(file.path(pkg_dir, "src"), pattern = "[.](cpp|h)$|^Makevars$", full.names = TRUE),
         file.path(pkg_dir, c("DESCRIPTION", "NAMESPACE"))), method = "radix")   # locale-independent order
src <- SizeBART_source_files(pkg_dir)
stamp <- rbind(data.frame(item = paste0("md5:", substring(src, nchar(pkg_dir) + 2L)), value = unname(tools::md5sum(src))),
               data.frame(item = c("dbarts_version", "built", "R_version"),
                          value = c(as.character(packageVersion("dbarts")), format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                                    R.version.string)))
inst_dir <- find.package("SizeBART", lib.loc = ts_lib)
stamp_file <- file.path(inst_dir, "SizeBART_source_stamp.csv")
write.csv(stamp, stamp_file, row.names = FALSE)
cat("[install] stamp written to", stamp_file, "\n")

cat("[install] done. dbarts", as.character(packageVersion("dbarts")), "(", find.package("dbarts"), ")",
    "| SizeBART", as.character(packageVersion("SizeBART", lib.loc = ts_lib)), "(", inst_dir, ")\n")
cat("[install] now run: R_LIBS=$PWD/Rlib Rscript slurm/check_env.R\n")
