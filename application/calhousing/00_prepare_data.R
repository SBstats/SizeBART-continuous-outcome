#!/usr/bin/env Rscript
# =============================================================================
# 00_prepare_data.R -- California housing analysis file from the distributed raw file.
#
# Input: cal_housing.data from cal_housing.tgz (Pace and Barry, 1997; the copy distributed by L. Torgo's
# regression data sets page and mirrored by scikit-learn), extracted to data/raw/ (see README.md). The file has
# 20,640 rows and 9 comma-separated columns, no header, in the order given in cal_housing.domain.
# Output: data/calhousing_analysis_data.rds with id, the eight covariates and log_value = log(median house value).
# All 20,640 block groups are kept. The median house value is top-coded at 500,001 US dollars in the source data
# (counted below); the values are analysed as recorded.
# =============================================================================
source("config.R")
expected_md5 <- "2c9da11498c5aa9ed02cf8b7f6e77ea7"   # cal_housing.data in cal_housing.tgz
if (!file.exists(raw_file)) stop("raw file not found: ", raw_file, " (see README.md)")
md5 <- unname(tools::md5sum(raw_file))
if (md5 != expected_md5) warning("cal_housing.data has md5 ", md5, ", expected ", expected_md5, ": check the download")

raw <- utils::read.csv(raw_file, header = FALSE,
                       col.names = c("longitude", "latitude", "housing_median_age", "total_rooms", "total_bedrooms",
                                     "population", "households", "median_income", "median_house_value"))
stopifnot(nrow(raw) == 20640L, ncol(raw) == 9L, !anyNA(raw), all(raw$median_house_value > 0))

d <- data.frame(id = seq_len(nrow(raw)), raw[, covariates], log_value = log(raw$median_house_value))
dir.create("data", showWarnings = FALSE)
saveRDS(d, data_file)

cat(sprintf("Written %s: %d block groups, %d covariates\n", data_file, nrow(d), length(covariates)))
cat(sprintf("Median house value top-coded at 500,001: %d block groups (%.1f%%)\n",
            sum(raw$median_house_value >= 500001), 100 * mean(raw$median_house_value >= 500001)))
cat(sprintf("log_value: mean %.3f, SD %.3f\n", mean(d$log_value), sd(d$log_value)))
print(summary(d[, covariates]))
