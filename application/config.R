# =============================================================================
# Shared settings for the real-data application (Section 5): University of Chicago
# Multiple Myeloma Epidemiology (MMEP) study, log beta-2 microglobulin at diagnosis,
# five host covariates: age, sex, race, EMR height and weight at diagnosis.
# Sourced by every script in application/. Run the scripts from application/.
#
#   The multiple myeloma patient-level data are NOT included in this repository and
#   cannot be shared. The scripts run only where the cohort data are available.
#   SIZEBART_APP_DATA = "real"       the only mode in this repository (the default)
#   SIZEBART_UCMMEP_DIR              folder with the UCMMEP cohort files
#                                  (default: ../../UCMMEP Cohort study)
#   SIZEBART_APP_QUICK = 1           short chains and 2 CV repeats, for testing only
# =============================================================================
app_mode  <- Sys.getenv("SIZEBART_APP_DATA", "real")
stopifnot(app_mode == "real")
quick     <- nzchar(Sys.getenv("SIZEBART_APP_QUICK"))
ucmmep_dir <- Sys.getenv("SIZEBART_UCMMEP_DIR", file.path("..", "..", "UCMMEP Cohort study"))

# The real analysis file holds patient-level data and is written OUTSIDE this
# shared folder, next to the cohort files.
real_data_file  <- file.path(ucmmep_dir, "tsbart_derived", "analysis_data_b2m_v3.rds")
# Alternative folder of the derived analysis file on the authors' machine.
if (!dir.exists(dirname(real_data_file)) && dir.exists(file.path(ucmmep_dir, "dwbart_derived")))
  real_data_file <- file.path(ucmmep_dir, "dwbart_derived", "analysis_data_b2m_v3.rds")
data_file       <- real_data_file   # recorded in the results
if (!file.exists(real_data_file))
  stop("the multiple myeloma analysis file is not available: the patient-level data are not included in this ",
       "repository and cannot be shared (set SIZEBART_UCMMEP_DIR where the cohort data are held)", call. = FALSE)
results_dir     <- file.path("results", app_mode)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Five host covariates (all recorded at diagnosis) and one outcome.
covariates <- c("age", "male", "race", "height", "weight")
outcomes   <- c(log_b2m = "log_b2m")
outcome_label <- c(log_b2m = "log beta-2 microglobulin (log mg/L)")
covariate_label <- c(age = "Age at diagnosis", male = "Male sex", race = "Race",
                     height = "Height at diagnosis (cm)", weight = "Weight at diagnosis (kg)")

# Analysis data: id, covariates, outcome (complete cases).
load_analysis_data <- function() {
  d <- readRDS(real_data_file)
  d$race <- factor(d$race, levels = c("White", "Black", "Other"))
  d
}
# Numeric design matrix used identically by SizeBART and dbarts: race enters as
# two indicators (reference White); every other covariate is numeric.
design_matrix <- function(d) {
  cbind(age = d$age, male = d$male, race_black = as.numeric(d$race == "Black"),
        race_other = as.numeric(d$race == "Other"), height = d$height, weight = d$weight)
}
column_to_covariate <- c(age = "age", male = "male", race_black = "race", race_other = "race", height = "height", weight = "weight")

# MCMC settings: as in the simulation studies (Section 4).
#   mcmc      default SizeBART setup (SizeBART_schedule("standard")): 1000 burn-in + 5000 sweeps, thin 5;
#             dbarts at matched iterations. Reported in Section 5.
mcmc <- if (quick) list(burn = 100L, iter = 100L, thin = 2L) else list(burn = 1000L, iter = 1000L, thin = 5L)
ts_prior <- list(M.max = 200L, a.theta = 1, b.theta = 5)
# SizeBART uses the SizeBART 0.0.0 model with intercept and default sampler (SizeBART() and SizeBART_control() defaults).
# Another inclusion prior can be set through SIZEBART_APP_AB="a,b" (not used for the paper).
if (nzchar(Sys.getenv("SIZEBART_APP_AB"))) { ab <- as.numeric(strsplit(Sys.getenv("SIZEBART_APP_AB"), ",")[[1]])
  ts_prior$a.theta <- ab[1]; ts_prior$b.theta <- ab[2] }
# dbarts: ndpost counts post-burn-in ITERATIONS (ndpost / keepevery draws are returned).
bart_args <- function(ntree) list(ntree = ntree, nskip = mcmc$burn, ndpost = mcmc$iter * mcmc$thin,
                                  keepevery = mcmc$thin, verbose = FALSE, nthread = 1L)
cv <- list(repeats = if (quick) 2L else 20L, folds = 5L, seed = 20261001L)
# One core by default, so that the recorded wall times are those of an otherwise idle machine.
cores <- as.integer(Sys.getenv("SIZEBART_APP_CORES", "1"))

# Results are read with read_result().
read_result <- function(file, ...) {
  x <- readRDS(file, ...)
  # results stored before the rename label the method with its working name; map it to "SizeBART"
  if (is.data.frame(x) && "method" %in% names(x)) x$method[x$method == "TS-BART"] <- "SizeBART"
  x
}
