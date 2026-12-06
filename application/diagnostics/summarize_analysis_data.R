# Aggregate description of the five-predictor analysis file and counts for Appendix E (REAL DATA, LOCAL; aggregates only).
Sys.setenv(SIZEBART_APP_DATA = "real"); source("config.R")
e <- new.env(); load(file.path(ucmmep_dir, "patient_metadata_full_n797.RData"), envir = e); d <- e$analysis_data
d <- d[d$dx_errc_md_reclassified %in% "Multiple Myeloma", ]
h <- as.numeric(d$height_dx_emr); h[!is.na(h) & (h < 48 | h > 84)] <- NA; w <- as.numeric(d$weight_dx_emr)
b2 <- d[["BETA-2 MICROGLOBULIN_value_(mg/L)"]]
cc <- complete.cases(data.frame(d$age_diag, d$sex_errc, d$race_composite, h, w))
rx <- "^\\s*[<>]?\\s*[0-9]*\\.?[0-9]+"
cat("MM:", nrow(d), " complete 5 covariates:", sum(cc), "\n")
cat("b2M entries among them: numeric-parsable", sum(cc & grepl(rx, b2)), " with < or >:", sum(cc & grepl("^\\s*[<>]", b2)), " missing/non-numeric:", sum(cc & !grepl(rx, b2)), "\n")
a <- load_analysis_data(); y <- a$log_b2m
cat(sprintf("n %d; age median %.0f (IQR %.0f-%.0f); male %.1f%%; race W/B/O %s; height median %.0f cm; weight median %.0f kg\n", nrow(a),
            median(a$age), quantile(a$age, .25), quantile(a$age, .75), 100 * mean(a$male), paste(table(a$race), collapse = "/"), median(a$height), median(a$weight)))
b <- exp(y); cat(sprintf("b2M median %.2f; <3.5 %.1f%%; >=5.5 %.1f%%; sd(log b2M) %.4f; var %.4f\n", median(b), 100 * mean(b < 3.5), 100 * mean(b >= 5.5), sd(y), var(y)))
