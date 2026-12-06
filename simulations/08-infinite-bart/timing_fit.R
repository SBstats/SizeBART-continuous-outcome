#!/usr/bin/env Rscript
# =============================================================================
# Computing time of one fit, SizeBART against infinite BART, on one machine (local, not on the cluster).
#   Rscript 08-infinite-bart/timing_fit.R <setting 1..4> <method TS | IBART_paper | IBART_cal>
# (from simulations/; run all 12 fits one after another with 08-infinite-bart/run_timing.sh)
#
# One data set per setting (replication 1 of Study 1, the Study 1 seeds) for the four settings of protocol_08.R.
# Both methods use the infinite BART schedule of protocol_08.R: 1000 burn-in + 5000 iterations, every 10th kept
# (500 draws). No test set is passed to either method, so the timed call is the sampler only (burn-in + kept
# iterations), with no prediction. One core, single-threaded BLAS (set by run_timing.sh).
#   TS           SizeBART 0.0.0 with the defaults of Study 1 (M_max = 200), built from the source of the Study 1 fits
#                (library ../Rlib_SizeBART)
#   IBART_paper  infinite BART, the configuration of the authors' prediction experiments (as run_task.R)
#   IBART_cal    infinite BART, the calibrated configuration of the authors' timing study (as run_task.R)
# Output: output/infinite_bart_timing/<cell>_<method>.rds (elapsed and CPU seconds of the sampler call, posterior
#         mean number of trees, machine and package versions)
# =============================================================================
here <- (function() { a <- commandArgs(FALSE); f <- a[grep("^--file=", a)]; dirname(normalizePath(sub("^--file=", "", f))) })()
setwd(file.path(here, ".."))                                   # simulations/
.libPaths(c(normalizePath("../Rlib_SizeBART"), .libPaths()))
for (f in c("R/common.R", "R/dgp.R", "protocol.R", "08-infinite-bart/protocol_08.R")) sys.source(f, envir = globalenv())

args <- commandArgs(TRUE); s <- as.integer(args[1]); method <- args[2]
stopifnot(!is.na(s), s >= 1, s <= nrow(IBART$settings), method %in% c("TS", IBART$configs))
st <- IBART$settings[s, ]; r <- 1L; sch <- IBART$schedule
odir <- file.path("output", "infinite_bart_timing"); dir.create(odir, showWarnings = FALSE, recursive = TRUE)
out <- file.path(odir, sprintf("%s_%s.rds", st$cell, method))
if (file.exists(out)) { cat("exists:", out, "\n"); quit(save = "no") }

d <- study_data("prediction", st$signal, st$n, r, sigma = st$sigma, snr = st$snr, n_test = st$n_test)
seed <- hash_seed("v5", "infinite_bart_timing", method, st$cell, r)
cat(sprintf("=== %s | %s | n %d | %d + %d x %d | %s ===\n", method, st$cell, st$n, sch$nburn, sch$npost, sch$nthin, format(Sys.time())))
gc()

if (method == "TS") {
  stopifnot(packageVersion("SizeBART") == "0.0.0")
  t0 <- proc.time()
  f <- SizeBART::SizeBART(d$X, d$y, NULL, M.max = PROTOCOL$M.max, n.burn = sch$nburn, n.iter = sch$npost, thin = sch$nthin,
                      verbose = FALSE, seed = seed, store.train = FALSE, store.w = FALSE, control = SizeBART::SizeBART_control())
  tt <- proc.time() - t0
  trees <- mean(f$M_eff_samples); pkg <- as.character(packageVersion("SizeBART"))
} else {
  src <- normalizePath(file.path("08-infinite-bart", "ibart_src"), mustWork = TRUE)
  commit <- system2("git", c("-C", shQuote(src), "rev-parse", "HEAD"), stdout = TRUE)
  stopifnot(identical(commit, IBART$commit))
  local({ old <- setwd(src); on.exit(setwd(old)); suppressMessages(source("myBART-IBP.R", local = FALSE)) })
  stopifnot(exists(".ibp_row_kernel_cpp", mode = "function"))    # compiled kernel, as on the cluster
  ys <- (d$y - mean(d$y)) / stats::sd(d$y)                         # calibration exactly as run_task.R
  K0 <- IBART$ibp_init$trees_per_obs
  cal <- list(lambda = stats::qchisq(0.1, 3) / 3, sigma2_mu = (diff(range(ys)) / 2 / (2 * sqrt(K0)))^2)
  ibp_init <- IBART$ibp_init
  if (method == "IBART_paper") { cal$sigma2_mu <- 0.1; ibp_init <- NULL }
  t0 <- proc.time()
  fit <- bart.ibp(d$X, d$y, x.pred = NULL, sparse = FALSE, nburn = sch$nburn, npost = sch$npost, nthin = sch$nthin,
                  lambda = cal$lambda, sigma2_mu = cal$sigma2_mu, ibp_init = ibp_init, seed = seed, n_cores = 1, progress = FALSE)
  tt <- proc.time() - t0
  trees <- mean(fit$ntrees); pkg <- paste0("ibart@", substr(commit, 1, 7))
}
res <- list(cell = st$cell, signal = st$signal, n = st$n, replication = r, method = method, data_seed = d$seed, seed = seed,
            schedule = sch, elapsed = tt[["elapsed"]], cpu = tt[["user.self"]] + tt[["sys.self"]], trees = trees, package = pkg,
            machine = paste(system("sysctl -n machdep.cpu.brand_string", intern = TRUE), "|", R.version.string),
            threads = Sys.getenv(c("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS")), time = format(Sys.time()))
saveRDS(res, out)
cat(sprintf("  elapsed %.1f s  CPU %.1f s  trees %.1f\n", res$elapsed, res$cpu, trees))
