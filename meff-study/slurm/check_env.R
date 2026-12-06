#!/usr/bin/env Rscript
# Fast per-task check, run at the start of every array task and by submit.sh
# (from meff-study/).  It never installs anything.  It fails loudly if
#   * a package is missing;
#   * the SizeBART that R actually loads has no build stamp (it was not installed by
#     slurm/install_packages.R, e.g. an older build elsewhere in .libPaths());
#   * the ../SizeBART sources that the drivers source() differ from the sources that
#     loaded build was compiled from (md5 of R/*.R, src/*.cpp|h, src/Makevars,
#     DESCRIPTION, NAMESPACE);
#   * the loaded dbarts differs from the version recorded at install time, or is < 0.9.32.
need <- c("Rcpp", "dbarts", "coda", "R.utils", "posterior", "SizeBART")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
fail <- function(...) stop("[check_env] ", ..., call. = FALSE)
ts_lib <- normalizePath("Rlib", mustWork = FALSE)
if (length(miss)) fail("missing packages: ", paste(miss, collapse = ", "),
                       ". Run 'bash slurm/setup.sh' on a login node first.")
ts_dir <- getNamespaceInfo("SizeBART", "path")
if (!startsWith(normalizePath(ts_dir), ts_lib))
  fail("the loaded SizeBART (", ts_dir, ") is not the study build in ", ts_lib, "; set R_LIBS=$PWD/Rlib (the sbatch file does).")
stamp_file <- file.path(ts_dir, "SizeBART_source_stamp.csv")
if (!file.exists(stamp_file))
  fail("the loaded SizeBART (", ts_dir, ") has no build stamp SizeBART_source_stamp.csv; ",
       "re-run bash slurm/setup.sh.")
stamp <- read.csv(stamp_file, stringsAsFactors = FALSE, colClasses = "character")
built <- stamp[startsWith(stamp$item, "md5:"), ]
pkg_dir <- normalizePath("../SizeBART", mustWork = FALSE)
if (!dir.exists(pkg_dir)) fail("../SizeBART not found (run from meff-study/ inside the repository)")
src <- sort(c(list.files(file.path(pkg_dir, "R"), pattern = "[.]R$", full.names = TRUE),
              list.files(file.path(pkg_dir, "src"), pattern = "[.](cpp|h)$|^Makevars$", full.names = TRUE),
              file.path(pkg_dir, c("DESCRIPTION", "NAMESPACE"))), method = "radix")   # same order as install_packages.R
now <- data.frame(item = paste0("md5:", substring(src, nchar(pkg_dir) + 2L)), value = unname(tools::md5sum(src)),
                  stringsAsFactors = FALSE)
if (!identical(built$item, now$item) || !identical(built$value, now$value)) {
  diff <- union(setdiff(now$item, built$item), now$item[match(now$item, built$item, 0L) > 0L &
                                                         now$value != built$value[match(now$item, built$item)]])
  fail("../SizeBART sources differ from the build of the loaded SizeBART (", ts_dir, "): ",
       paste(sub("^md5:", "", c(diff, setdiff(built$item, now$item))), collapse = ", "),
       ". Re-run bash slurm/setup.sh.")
}
dbv_built <- stamp$value[stamp$item == "dbarts_version"]
dbv_now <- as.character(packageVersion("dbarts"))
if (!identical(dbv_built, dbv_now))
  fail("dbarts ", dbv_now, " (", find.package("dbarts"), ") differs from dbarts ", dbv_built,
       " recorded when SizeBART was installed; re-run bash slurm/setup.sh.")
if (packageVersion("dbarts") < "0.9.32") fail("dbarts >= 0.9.32 required; found ", dbv_now)
cat("[check_env] ok: SizeBART", as.character(packageVersion("SizeBART")), "(", ts_dir, ", built",
    stamp$value[stamp$item == "built"], ") | dbarts", dbv_now, "\n")
