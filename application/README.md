# Real-data application (Section 5): University of Chicago Multiple Myeloma Epidemiology (MMEP) study

SizeBART is compared with BART using 200 and 50 trees (`dbarts`) and with Bayesian linear regression on one continuous
outcome measured at diagnosis in patients with multiple myeloma from the MMEP study:

- **log beta-2 microglobulin** (log mg/L), one of the two markers of the International Staging System.

The outcome is regressed on five host covariates: age at diagnosis, sex, race (White, Black, Other), and EMR height
and weight at diagnosis (cm, kg). Section 5 asks how much of the variation in beta-2 microglobulin these routinely
recorded characteristics explain, so laboratory covariates are not used. The analysis uses complete cases: 424
patients.

## Files

| File | Purpose |
|---|---|
| `config.R` | Shared settings: variables, MCMC settings (as in Section 4), CV design, paths |
| `00_build_analysis_data.R` | Builds the analysis file from the cohort data and writes it outside this folder, next to the cohort files |
| `02_cv_compare.R` | 20 repeats of 5-fold cross-validation of SizeBART (SizeBART 0.0.0 model with intercept and default sampler), BART-200, BART-50 and linear regression: RMSE, CRPS, 95% predictive coverage and width, time |
| `03_app_cv_table.R` | Body of the Section 5 table and the numbers quoted in the text |
| `04_app_figure.R` | Section 5 figure: per-repetition RMSE relative to BART-200 and seconds per fit |
| `diagnostics/verify_small_ensemble.R` | Appendix E checks: fixed size 200, permuted outcome, known injected signal, flatter inclusion prior |
| `diagnostics/full_data_count.R` | Appendix E: count diagnostics of the full-data fit, 4 dispersed chains at 1x and 5x length; aggregates only |
| `diagnostics/summarize_analysis_data.R`, `diagnostics/check_height_weight.R` | Summary-only descriptions of the cohort variables (Appendix E; aggregates only) |
| `run_all.sh` | Waits for an idle machine, then runs 02, the Appendix E checks, 03 and 04 one after another (logs in `logs/`) |
| `results/` | Written by the scripts (aggregated results only; not included in this repository) |
| `calhousing/` | Second application on public data (California housing), run with the same scripts (`calhousing/README.md`) |

## Running

From this folder, with SizeBART 0.0.0 installed (for example in `../Rlib_SizeBART`):

```bash
SIZEBART_APP_DATA=real Rscript 00_build_analysis_data.R           # builds the analysis file from the cohort data
SIZEBART_APP_DATA=real bash run_all.sh                            # local machine, idle
SIZEBART_APP_QUICK=1 Rscript 02_cv_compare.R                      # short chains, 2 CV repeats: a quick test of the code
```

Linear regression uses the same design matrix (main effects and an intercept) under the reference prior
p(beta, sigma^2) proportional to 1/sigma^2, with exact posterior draws, so its point predictions are least squares and its
intervals are the classical prediction intervals. `SIZEBART_APP_METHODS=Linear` fits only that method on the same folds
and adds its rows to an existing `cv_results.rds` (every method sets its own seed, so the other rows do not change):

```bash
SIZEBART_APP_DATA=real SIZEBART_APP_METHODS=Linear Rscript 02_cv_compare.R
```

The scripts 02, 03 and 04 read the application settings from `config.R` in the working directory, so the same scripts
run the second application from `calhousing/`.

`SIZEBART_APP_CORES` sets the number of parallel CV jobs (default 1, so that wall times are those of an otherwise idle
machine). Each job fits the three methods one after another on one core, so the time comparison is paired.

## Data availability

**The multiple myeloma data are not included in this repository.** The patient-level data of the MMEP cohort
cannot be shared, and no file derived from them (analysis file, synthetic copy, summary statistics or per-patient
results) is included. The scripts in this folder document the analysis of Section 5 exactly, but they run only where
the cohort data are available (`SIZEBART_UCMMEP_DIR` in `config.R`); elsewhere `config.R` stops with a message.
The second application (`calhousing/`) uses public data and runs anywhere.
