#!/usr/bin/env Rscript
# =============================================================================
# One infinite BART fit on one Study 1 data set.
#   Rscript 08-infinite-bart/run_task.R <task>      task 1..400 = (configuration, setting, replication), see ibart_tasks()
# Output: output/infinite_bart/<cell>/r<rrr>_<config>.rds  (test RMSE, log predictive density, 95% interval coverage and
#         width for f, times of the MCMC and of the prediction step, number of trees, trees used per observation,
#         IBP hyperparameter traces). A rerun skips a result file that already exists.
# Environment (pilot only; production leaves them unset):
#   IBART_NBURN / IBART_NPOST / IBART_NTHIN   override the schedule
#   IBART_OUT_ROOT                            output root (default output/infinite_bart)
#   IBART_SRC                                 the authors' code (default 08-infinite-bart/ibart_src)
# =============================================================================
here <- (function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]; dirname(normalizePath(sub("^--file=", "", f))) })()
setwd(file.path(here, ".."))                                   # simulations/
for (f in c("R/common.R", "R/dgp.R", "protocol.R", "08-infinite-bart/protocol_08.R")) sys.source(f, envir = globalenv())

task <- as.integer(commandArgs(TRUE)[1]); TK <- ibart_tasks()
if (is.na(task) || task < 1 || task > nrow(TK)) stop("task must be in 1..", nrow(TK), call. = FALSE)
st <- IBART$settings[TK$s[task], ]; r <- TK$r[task]; cfg <- TK$cfg[task]
envi <- function(v, d) { x <- Sys.getenv(v); if (nzchar(x)) as.integer(x) else d }
sch <- list(nburn = envi("IBART_NBURN", IBART$schedule$nburn), npost = envi("IBART_NPOST", IBART$schedule$npost),
            nthin = envi("IBART_NTHIN", IBART$schedule$nthin))
pilot <- !identical(sch, IBART$schedule)
oroot <- Sys.getenv("IBART_OUT_ROOT", file.path("output", "infinite_bart"))
src <- normalizePath(Sys.getenv("IBART_SRC", file.path("08-infinite-bart", "ibart_src")), mustWork = TRUE)
out <- file.path(oroot, st$cell, sprintf("r%03d_%s.rds", r, cfg))
tag <- list(study = "infinite_bart", protocol = IBART$version, pilot = pilot)
if (done_file(out, tag)) { cat("exists:", out, "\n"); quit(save = "no") }

# the authors' code (sourced from its own folder, as their scripts do); compiles their small Rcpp kernel
commit <- tryCatch(system2("git", c("-C", shQuote(src), "rev-parse", "HEAD"), stdout = TRUE), error = function(e) NA_character_)
if (!identical(commit, IBART$commit)) stop("ibart_src is at commit ", commit, ", expected ", IBART$commit, " (run setup_ibart.sh)", call. = FALSE)
local({ old <- setwd(src); on.exit(setwd(old)); suppressMessages(source("myBART-IBP.R", local = FALSE)) })
if (!exists(".ibp_row_kernel_cpp", mode = "function")) warning("Rcpp kernel not compiled: pure-R W sweep (slower, same draws)")

# the Study 1 data set of this setting and replication (same seeds as 02-prediction)
d <- study_data("prediction", st$signal, st$n, r, sigma = st$sigma, snr = st$snr, n_test = st$n_test)
key <- c(st$cell, r); stored <- file.path("output", "prediction", st$cell, sprintf("r%03d_TS.rds", r))
if (file.exists(stored)) { s0 <- readRDS(stored)$data_seed; if (!identical(s0, d$seed)) stop("data seed differs from Study 1", call. = FALSE) }

# authors' Section 4.2 calibration on the standardised response (timing_study.R: calib())
ys <- (d$y - mean(d$y)) / stats::sd(d$y)
K0 <- IBART$ibp_init$trees_per_obs
cal <- list(lambda = stats::qchisq(0.1, 3) / 3, sigma2_mu = (diff(range(ys)) / 2 / (2 * sqrt(K0)))^2)
ibp_init <- IBART$ibp_init
if (cfg == "IBART_paper") { cal$sigma2_mu <- 0.1; ibp_init <- NULL }
seed <- hash_seed("v5", "infinite_bart", "fit", cfg, key)
cat(sprintf("=== %s | %s | r %d | n %d | schedule %d + %d x %d%s | %s ===\n", cfg, st$cell, r, st$n, sch$nburn,
            sch$npost, sch$nthin, if (pilot) " (PILOT)" else "", format(Sys.time())))

t0 <- proc.time()[["elapsed"]]
fit <- bart.ibp(d$X, d$y, x.pred = NULL, sparse = FALSE, nburn = sch$nburn, npost = sch$npost, nthin = sch$nthin,
                lambda = cal$lambda, sigma2_mu = cal$sigma2_mu, ibp_init = ibp_init, seed = seed,
                n_cores = 1, progress = FALSE)
t_mcmc <- proc.time()[["elapsed"]] - t0
t1 <- proc.time()[["elapsed"]]
f_draws <- predict_bart_ibp(fit, d$Xt, n_cores = 1, seed = seed + 1L)       # draws x test points, response scale
t_pred <- proc.time()[["elapsed"]] - t1

sig <- sqrt(fit$sigma2)
lo <- apply(f_draws, 2, stats::quantile, 0.025); hi <- apply(f_draws, 2, stats::quantile, 0.975)
metrics <- c(fn_metrics(f_draws, d$f0t, sig, d$y_test), cover_f = mean(d$f0t >= lo & d$f0t <= hi), width_f = mean(hi - lo))
K <- fit$ntrees
per_obs <- vapply(fit$W, function(W) mean(rowSums(W)), 0)                   # trees used per observation, per draw
res <- list(tag = tag, method = cfg, cell = st$cell, signal = st$signal, n = st$n, sigma = d$sigma, snr = st$snr,
            replication = r, data_seed = d$seed, seed = seed, schedule = sch, metrics = metrics,
            wall = t_mcmc + t_pred, wall_mcmc = t_mcmc, wall_pred = t_pred,
            M = c(mean = mean(K), meff_summary(K, Mmax = .Machine$integer.max)[c("sd", "q025", "median", "q975")]),
            K_draws = as.integer(K), trees_per_obs = summary(per_obs), ess_K = ess_safe(K),
            ibp_hyper = fit$IBP.hyper, ibp_start = fit$ibp_start, ibp_prior = fit$ibp_prior,
            sigma_post = mean(sig), ess_sigma2 = ess_safe(fit$sigma2), calibration = cal, config = cfg,
            ibart_commit = commit, meta = run_meta(study = "infinite_bart"))
save_result_atomic(res, out)
cat(sprintf("  RMSE %.4f  LPD %.4f  cover_f %.3f  K %.1f (trees/obs %.1f)  MCMC %.1f s  predict %.1f s\n",
            metrics[["rmse"]], metrics[["lpd"]], metrics[["cover_f"]], mean(K), mean(per_obs), t_mcmc, t_pred))
