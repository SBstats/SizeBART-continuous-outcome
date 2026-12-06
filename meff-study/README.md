# Count-mixing study (Study 4)

This folder contains Study 4 of the paper (Section 4.5 and Appendix D.4). It has two purposes:

1. Show how well the number of active trees, the count M_eff, mixes. Four chains start from dispersed states and run
   at 1x, 5x and 20x the standard length. The study reports R-hat, effective sample sizes and the spread of the
   chain means for the count, f(x) and the number of leaves per tree.
2. Show how much the mixing of the count changes the predictions:
   - single chains of standard length are compared with the 20x reference, for f(x) and for the count;
   - E[f | M = k] is fitted at 14 sizes with 3 seeds each, which gives the size effect net of Monte Carlo error;
   - the share of the posterior variance of f explained by the count is computed;
   - BART-200 is fitted with 4 seeds as a reference for the Monte Carlo spread of f.

The full design is in `protocol.R`. Tasks 1–20 are Friedman (n 1500, sigma 1), 21–40 piecewise (n 1500, SNR 2) and
41–60 additive (n 1500, SNR 2). Each task is one data set on one core and takes about 15–30 minutes.

## Upload

The study builds the package from `../SizeBART`, so upload `meff-study/` together with `SizeBART/`, keeping the
repository layout, to a path without spaces. Do not upload `Rlib/`, `logs/`, `output/` or `results/` if they exist
locally.

## Run (from the meff-study/ folder on the cluster)

    bash slurm/setup.sh          # once, on a login node: CRAN packages, builds ../SizeBART into ./Rlib, checks
    bash slurm/submit.sh         # 60 array tasks
    Rscript slurm/check_progress.R
    bash slurm/submit.sh 5,17    # resubmit only the tasks that failed (check_progress.R lists them)

Set the account and QOS in `slurm/meff.sbatch` before submitting. Results are written to `output/<cell>/r<rr>.rds`,
about 1 MB each, and contain summaries only.

## Afterwards

Run `Rscript aggregate.R` from this folder. It writes the following to `results/`:

- `table_mixing.csv` and `table_prediction.csv`
- `summary.txt`
- diagnostic figures

`Rscript make_paper_figures.R` writes the manuscript figures `fig_count_flatness.png` and `fig_count_traces.png`
to `figures/`.
