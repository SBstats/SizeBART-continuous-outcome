# =============================================================================
# Shared settings for the second application: California housing (Pace and Barry, 1997).
# 20,640 census block groups from the 1990 US Census, log median house value on the eight recorded
# block-group variables. Public data. Same CV design, methods and MCMC settings as the multiple myeloma
# application (../config.R), so that the shared scripts ../02_cv_compare.R, ../03_app_cv_table.R and
# ../04_app_figure.R run unchanged from this folder:
#
#   cd application/calhousing
#   Rscript 00_prepare_data.R           # once: raw file -> data/calhousing_analysis_data.rds
#   Rscript ../02_cv_compare.R          # 20 x 5-fold CV of SizeBART, BART-200, BART-50, linear regression
#   Rscript ../03_app_cv_table.R && Rscript ../04_app_figure.R
#
#   SIZEBART_CALHOUSING_RAW   path of cal_housing.data (default: data/raw/CaliforniaHousing/cal_housing.data)
#   SIZEBART_APP_QUICK = 1    short chains, 2 CV repeats and a random subset of 2,000 block groups, for testing only
#   SIZEBART_APP_CORES        number of parallel CV jobs (default 1, so that wall times are those of an idle machine)
# =============================================================================
app_mode <- "calhousing"
quick    <- nzchar(Sys.getenv("SIZEBART_APP_QUICK"))
raw_file  <- Sys.getenv("SIZEBART_CALHOUSING_RAW", file.path("data", "raw", "CaliforniaHousing", "cal_housing.data"))
data_file <- file.path("data", "calhousing_analysis_data.rds")
results_dir <- if (quick) file.path("results", "quicktest") else "results"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Eight recorded block-group variables (as distributed) and one outcome.
covariates <- c("longitude", "latitude", "housing_median_age", "total_rooms", "total_bedrooms", "population",
                "households", "median_income")
outcomes   <- c(log_value = "log_value")
outcome_label <- c(log_value = "log median house value (log US dollars)")
covariate_label <- c(longitude = "Longitude", latitude = "Latitude", housing_median_age = "Median house age (years)",
                     total_rooms = "Total rooms", total_bedrooms = "Total bedrooms", population = "Population",
                     households = "Households", median_income = "Median income (10,000 US dollars)")

# Analysis data: id, covariates, outcome.
load_analysis_data <- function() {
  if (!file.exists(data_file)) stop("run 00_prepare_data.R first (", data_file, " not found)")
  d <- readRDS(data_file)
  if (quick) { set.seed(1L); d <- d[sort(sample(nrow(d), 2000L)), ] }
  d
}
# Numeric design matrix used identically by every method: the eight covariates as recorded.
design_matrix <- function(d) as.matrix(d[, covariates])

# MCMC settings: as in the simulation studies (Section 4) and the multiple myeloma application.
mcmc <- if (quick) list(burn = 100L, iter = 100L, thin = 2L) else list(burn = 1000L, iter = 1000L, thin = 5L)
ts_prior <- list(M.max = 200L, a.theta = 1, b.theta = 5)
# dbarts: ndpost counts post-burn-in ITERATIONS (ndpost / keepevery draws are returned).
bart_args <- function(ntree) list(ntree = ntree, nskip = mcmc$burn, ndpost = mcmc$iter * mcmc$thin,
                                  keepevery = mcmc$thin, verbose = FALSE, nthread = 1L)
cv <- list(repeats = if (quick) 2L else 20L, folds = 5L, seed = 20261202L)
cores <- as.integer(Sys.getenv("SIZEBART_APP_CORES", "1"))

read_result <- function(file, ...) {
  x <- readRDS(file, ...)
  # results stored before the rename label the method with its working name; map it to "SizeBART"
  if (is.data.frame(x) && "method" %in% names(x)) x$method[x$method == "TS-BART"] <- "SizeBART"
  x
}
