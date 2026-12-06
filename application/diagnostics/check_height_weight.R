# Summary-only check of height/weight at diagnosis for the b2M application (REAL DATA, LOCAL ONLY; prints aggregates).
source("config.R")
e <- new.env(); load(file.path(ucmmep_dir, "patient_metadata_full_n797.RData"), envir = e); d <- e$analysis_data
d <- d[d$dx_errc_md_reclassified %in% "Multiple Myeloma", ]
rx <- "^\\s*[<>]?\\s*[0-9]*\\.?[0-9]+"
parse_lab <- function(x) { if (is.numeric(x)) return(x); m <- regmatches(x, regexpr(rx, x)); out <- rep(NA_real_, length(x)); hit <- grepl(rx, x); out[hit] <- as.numeric(gsub("[<> ]", "", m)); out }
lab <- function(v) parse_lab(d[[v]])
h <- as.numeric(d$height_dx_emr); w <- as.numeric(d$weight_dx_emr); bmi <- d$bmi_dx_emr
cat("MM patients:", nrow(d), "\n")
cat("height quantiles (0,1,5,50,95,99,100%):\n"); print(round(quantile(h, c(0,.01,.05,.5,.95,.99,1), na.rm=TRUE),1))
cat("weight quantiles:\n"); print(round(quantile(w, c(0,.01,.05,.5,.95,.99,1), na.rm=TRUE),1))
cat("missing: height", sum(is.na(h)), " weight", sum(is.na(w)), " bmi", sum(is.na(bmi)), "\n")
bmi_kgcm <- w / (h/100)^2; bmi_lbin <- 703 * w / h^2
cat("median |implied BMI - recorded BMI|: kg/cm", round(median(abs(bmi_kgcm - bmi), na.rm=TRUE),2), " lb/in", round(median(abs(bmi_lbin - bmi), na.rm=TRUE),2), "\n")
cat("n with |implied(kg/cm) - recorded| > 2:", sum(abs(bmi_kgcm - bmi) > 2, na.rm=TRUE), "\n")
b2m <- log(lab("BETA-2 MICROGLOBULIN_value_(mg/L)"))
base <- data.frame(age=d$age_diag, sex=d$sex_errc, race=d$race_composite, alb=lab("ALBUMIN_value_(g/dL)"), cr=lab("CREATININE_value_(mg/dL)"),
                   ca=lab("CALCIUM_value_(mg/dL)"), flc=log(lab("KAPPA/LAMBDA RATIO, S_value_(NA)")), b2m=b2m)
bmi_c <- ifelse(bmi > 80, NA, bmi)
cat("complete cases with log B2M | current set (BMI):", sum(complete.cases(cbind(base, bmi_c))),
    "| height+weight, no BMI:", sum(complete.cases(cbind(base, h, w))),
    "| height+weight+BMI:", sum(complete.cases(cbind(base, h, w, bmi_c))), "\n")
cc <- complete.cases(cbind(base, h, w))
cat("ISS stage (iss_cr) among height+weight complete cases:\n"); print(table(d$iss_cr[cc], useNA = "ifany"))
cat("b2M (mg/L) quantiles among them:\n"); print(round(quantile(exp(b2m[cc]), c(.1,.25,.5,.75,.9)), 2))
cat("share b2M >= 5.5 mg/L:", round(mean(exp(b2m[cc]) >= 5.5), 3), " share < 3.5:", round(mean(exp(b2m[cc]) < 3.5), 3), "\n")
