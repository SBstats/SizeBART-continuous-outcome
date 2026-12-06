# SizeBART simulation studies

Every study uses **one SizeBART model and sampler: the SizeBART 0.0.0 defaults** (model with intercept, `SizeBART()` and
`SizeBART_control()` defaults), one chain per fit, the standard schedule (1000 burn-in + 5000 sweeps, every 5th kept),
`M_max = 200`, Beta(1, 5) inclusion prior and leaf scale c = 1. dbarts uses the same schedule. Settings, replications
and methods are fixed in [`protocol.R`](protocol.R) (study 07 in `07-convergence/protocol_07.R`). The protocol
version tag and the seed family `"v5"` identify the runs and must not be changed. Every data and test seed is
distinct within and across studies (`slurm/check_seeds.R`, `07-convergence/check_seeds_07.R`).

Study 4 of the paper (mixing of the count) is in [`../meff-study/`](../meff-study/).

## Studies

| Folder | Paper | Tasks | What |
|---|---|---|---|
| `01-motivating/` | Section 1, Appendix A | 400 | Data from 10 generating trees (p = 5), n = 1000, 3000, 200 replications. BART with 5, 10, 20, 50, 100, 200, 500 trees and SizeBART. RMSE, squared bias and variance on a fixed test grid, time |
| `02-prediction/` | Study 1 (Section 4.2) | 400 | Friedman (6 settings) and piecewise / additive / localized signals (12 settings), 200 replications. SizeBART, Fix-50, Fix-200, BART-50, BART-200; CV-selected fixed size (50 replications); equal-time arm on Friedman (50 replications, 1/4, 1/2, 1 x the BART-200 time) |
| `04-sensitivity/` | Study 3 (Section 4.4), Appendix D | 500 | Friedman n = 1500, 500 paired data sets: inclusion prior (16), leaf scale (4), M_max (50-1000); count summaries from a separate 26000-sweep chain |
| `05-scaling/` | Study 2 (Section 4.3) | 240 | Time and RMSE as n grows (1000 to 50000) for Friedman, piecewise and additive signals, SizeBART vs BART-50 / BART-200, 20 replications |
| `07-convergence/` | Appendix C | 40 | Convergence check: 4 dispersed chains x 1x / 5x / 20x length on Friedman and a null signal, 20 data sets each; split-Rhat, bulk / tail ESS, Monte Carlo SE, empty-ensemble and count diagnostics |
| `08-infinite-bart/` | Study 1 (Section 4.2), Appendix D.3 | 400 | Infinite BART (Battiston and Luo 2026, authors' R code) on 4 Study 1 settings, replications 1-50, same data sets as `02-prediction/`; compared with the stored Study 1 fits. Own setup and submit scripts (see its README) |

Shared code: `R/common.R` (seeds, metadata, metrics, result files), `R/dgp.R` (data-generating functions),
`R/methods.R` (method definitions). The folder numbers are part of the seed keys, so they are kept as they are.

## Running on a SLURM cluster

All arrays are submitted whole. Set the account and QOS in the `slurm/*.sbatch` files first. From `simulations/`:

```bash
bash slurm/setup.sh                 # once: dependencies, SizeBART build stamp, seed check, code-version check
bash slurm/submit_all.sh all        # 5 arrays, 1580 tasks (or one study: bash slurm/submit_all.sh prediction)
Rscript slurm/check_progress.R      # after the jobs leave the queue: missing tasks and their resubmit lines
```

Each task checks the environment first (`slurm/check_env.R`: the SizeBART it loads was built from `../SizeBART`), then
writes its result files atomically. A rerun skips the files that already exist, so resubmitting a task is safe.
`CODE_VERSION` (written by `Rscript slurm/stamp_code.R`) is a hash of the code that a task reads and is recorded in
every result. `submit_all.sh` refuses to submit if it does not match the code. See `slurm/README.md` for the steps.

## Aggregation, figures and tables (from `simulations/`)

```bash
Rscript paper/aggregate.R                  # output/summaries/<study>.rds
Rscript paper/make_figures.R               # figures/: motivating, prediction (accuracy + time, all 18 settings; supplement), scaling
Rscript paper/make_fig_adaptation.R        # figures/fig_adaptation.png: Study 1 main-text figure (trees, RMSE, time by function complexity)
Rscript paper/make_tables.R                # tables/: prediction (RMSE, time), equal time, sensitivity, scaling, motivating, convergence
Rscript paper/make_tab_prediction_lpd.R    # tables/: log predictive density of Study 1
```

The application figure is made by `../application/04_app_figure.R`.

## Quick test

`SIZEBART_QUICK_TEST=1` shortens every chain and writes to `tmp/quicktest_output/`, never to `output/`. The
aggregation, figure and table scripts then read and write there. Production jobs unset it.
