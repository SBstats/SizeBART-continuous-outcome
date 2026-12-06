#!/usr/bin/env Rscript
# =============================================================================
# 00_build_analysis_data.R -- build the real analysis file (REAL DATA ONLY).
#
# Reads the prepared UCMMEP patient metadata (patient_metadata_full_n797.RData),
# keeps patients with multiple myeloma (dx_errc_md_reclassified), and keeps only
# the variables of the analysis, all measured at diagnosis:
#   outcome    : log beta-2 microglobulin (log mg/L)
#   covariates : age at diagnosis, sex, race (White / Black / Other), EMR height
#                and weight at diagnosis (recorded in inches and pounds, converted
#                to cm and kg)
# Patients are kept if the outcome and all five covariates are observed.
# Identifiers, dates and every other variable are dropped. The file is written
# to the derived-data folder next to the cohort files (config.R), outside application/.
# =============================================================================
source("config.R")
e <- new.env()
load(file.path(ucmmep_dir, "patient_metadata_full_n797.RData"), envir = e)
d <- e$analysis_data
d <- d[d$dx_errc_md_reclassified %in% "Multiple Myeloma", ]

# Lab values are partly stored as text: a number followed by reference-range text
# ("346  Reference range: ..."), a value at a detection limit ("<0.0001", ">1000"),
# or a note ("Test not performed"). Keep the leading number (a limit is kept at its
# reported bound, an extreme value of the ratio) and set notes to NA.
parse_lab <- function(x) {
  if (is.numeric(x)) return(x)
  m <- regmatches(x, regexpr("^\\s*[<>]?\\s*[0-9]*\\.?[0-9]+", x))
  out <- rep(NA_real_, length(x)); hit <- grepl("^\\s*[<>]?\\s*[0-9]*\\.?[0-9]+", x)
  out[hit] <- as.numeric(gsub("[<> ]", "", m))
  out
}
lab <- function(v) parse_lab(d[[v]])

race3 <- ifelse(d$race_composite == "White", "White",
                ifelse(d$race_composite == "Black/African-American", "Black", "Other"))
a <- data.frame(
  age           = d$age_diag,
  male          = as.numeric(d$sex_errc == "M"),
  race          = factor(race3, levels = c("White", "Black", "Other")),
  height        = 2.54 * as.numeric(d$height_dx_emr),        # inches -> cm
  weight        = 0.45359237 * as.numeric(d$weight_dx_emr),  # pounds -> kg
  log_b2m       = log(lab("BETA-2 MICROGLOBULIN_value_(mg/L)")))
# One recorded height at diagnosis is not physiological (24 in; the next smallest is 53 in):
# heights outside 48-84 in (121.92-213.36 cm) and weights outside 30-300 kg are treated as
# recording errors and set to NA (only that height is affected).
a$height[!is.na(a$height) & (a$height < 121.92 | a$height > 213.36)] <- NA
a$weight[!is.na(a$weight) & (a$weight < 30 | a$weight > 300)] <- NA
stopifnot(all(is.finite(a$log_b2m) | is.na(a$log_b2m)))
a <- a[complete.cases(a[, c(covariates, unname(outcomes))]), ]
a <- cbind(id = seq_len(nrow(a)), a)          # analysis id only; no link to the cohort IDs is kept
rownames(a) <- NULL

dir.create(dirname(real_data_file), showWarnings = FALSE, recursive = TRUE)
saveRDS(a, real_data_file)
cat(sprintf("Analysis file: %d of %d MM patients with log beta-2 microglobulin and all five covariates\n", nrow(a), nrow(d)))
cat(sprintf("beta-2 microglobulin >= 5.5 mg/L (ISS III threshold): %.1f%%; < 3.5 mg/L: %.1f%%\n",
            100 * mean(exp(a$log_b2m) >= 5.5), 100 * mean(exp(a$log_b2m) < 3.5)))
cat("Written to", normalizePath(real_data_file), "\n")
