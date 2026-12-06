#!/usr/bin/env Rscript
# How often does a single chain settle in a region with worse f, and is it the count? A chain is affected if its RMSE
# exceeds that of the four chains of the same length pooled by > 10% (at 20x: the median RMSE of the other three chains).  From meff-study/:
#   Rscript stuck_chains.R  -> results/stuck_chains.txt
f <- sort(Sys.glob(file.path(Sys.getenv("MEFF_OUT_ROOT", "output"), "*", "r*.rds"))); R <- lapply(f, readRDS)
sink("results/stuck_chains.txt")
for (s in c("friedman", "piecewise", "additive")) {
  L <- R[sapply(R, `[[`, "signal") == s]
  for (Ln in c("x1", "x5", "x20")) {
    ch <- do.call(rbind, lapply(L, function(z) { c0 <- z$lengths[[Ln]]$chains; ref <- z$lengths$x20
      # for x20 compare a chain with the pooled mean of the OTHER three 20x chains' RMSE (leave-one-out reference)
      rr <- if (Ln == "x20") vapply(seq_len(nrow(c0)), function(k) median(c0$rmse[-k]), 0) else rep(z$lengths[[Ln]]$pooled[["rmse"]], nrow(c0))   # same-length pooled
      cbind(c0, rel = c0$rmse / rr, rep = z$replication,
            dM = c0$M_mean - (if (Ln == "x20") vapply(seq_len(nrow(c0)), function(k) mean(c0$M_mean[-k]), 0) else ref$count[["mean"]]),
            Msd = ref$count[["sd"]]) }))
    b <- do.call(rbind, lapply(L, function(z) data.frame(rel = z$bart$seeds$rmse / z$bart$spread[["rmse_pooled"]])))
    st <- ch$rel > 1.10
    cat(sprintf("%-9s %-3s affected chains (RMSE > 1.10 x same-length pooled): %2d / %d (%d data sets); by start: %s | default start (34 stumps): %d / 20 | |dM|/sd of those: %s\n",
        s, Ln, sum(st), nrow(ch), length(unique(ch$rep[st])), paste(names(table(ch$start[st])), table(ch$start[st]), collapse = ", "),
        sum(st & ch$start == "stumps 34"), paste(round(abs(ch$dM[st]) / ch$Msd[st], 2), collapse = " ")))
    if (Ln == "x1") cat(sprintf("%-9s     BART-200 seeds with RMSE > 1.10 x BART pooled: %d / %d; max %.3f | TS default-start chain RMSE / ref: mean %.3f, max %.3f\n",
        s, sum(b$rel > 1.10), nrow(b), max(b$rel), mean(ch$rel[ch$start == "stumps 34"]), max(ch$rel[ch$start == "stumps 34"])))
  }
}
sink(); cat(readLines("results/stuck_chains.txt"), sep = "\n")
