# Second application: California housing

SizeBART is compared with BART using 200 and 50 trees (`dbarts`) and with Bayesian linear regression on the California
housing data (Pace and Barry, 1997): 20,640 census block groups from the 1990 US Census.

- **Outcome:** log median house value of the block group (US dollars).
- **Covariates (8, as recorded):** longitude, latitude, median house age, total rooms, total bedrooms, population,
  households, median income.

The regression function has strong spatial and non-linear structure, so many more trees are needed than in the
multiple myeloma application. The CV design, the methods and the MCMC settings are those of the multiple myeloma
application, and the shared scripts in `../` are run from this folder with this folder's `config.R`.

## Data

The data are public. Download `cal_housing.tgz` from either source (same file):

- L. Torgo's regression data sets page: <https://www.dcc.fc.up.pt/~ltorgo/Regression/cal_housing.html>
  (file `cal_housing.tgz`)
- the scikit-learn mirror: <https://ndownloader.figshare.com/files/5976036> (saves as `5976036`; rename to
  `cal_housing.tgz`)

Extract it into `data/raw/`:

```bash
cd application/calhousing
tar xzf ~/Downloads/cal_housing.tgz -C data/raw
ls data/raw/CaliforniaHousing          # cal_housing.data  cal_housing.domain
```

`00_prepare_data.R` checks the file (20,640 rows, 9 columns, md5 `2c9da11498c5aa9ed02cf8b7f6e77ea7`) and writes
`data/calhousing_analysis_data.rds`. All block groups are kept. The median house value is top-coded at 500,001 US
dollars in 965 block groups (4.7%) and is analysed as recorded.

## Files

| File | Purpose |
|---|---|
| `config.R` | Variables, MCMC settings (as in Section 4), CV design (20 x 5-fold, seed 20261202), paths |
| `00_prepare_data.R` | Raw file to analysis file (`data/calhousing_analysis_data.rds`) |
| `../02_cv_compare.R` | 20 repeats of 5-fold CV of SizeBART, BART-200, BART-50 and linear regression: RMSE, CRPS, 95% predictive coverage and width, time |
| `../03_app_cv_table.R` | Table body and the numbers quoted in the text (`results/tables/`) |
| `../04_app_figure.R` | Figure: per-repetition RMSE relative to BART-200 and seconds per fit (`results/tables/`) |
| `run_all.sh` | Prepares the data if needed, waits for an idle machine, then runs 02, 03 and 04 on one core (logs in `logs/`) |

## Running

From this folder, with SizeBART 0.0.0 installed in `../../Rlib_SizeBART`:

```bash
bash run_all.sh                                                   # full analysis, idle machine, one core
SIZEBART_APP_QUICK=1 Rscript 00_prepare_data.R                      # (once) then a quick test of the code:
SIZEBART_APP_QUICK=1 Rscript ../02_cv_compare.R                     # 2,000 block groups, short chains, 2 CV repeats
```

The quick test writes to `results/quicktest/`, never to `results/`.

## Reference

Pace, R. K. and Barry, R. (1997). Sparse spatial autoregressions. *Statistics and Probability Letters*, 33, 291-297.
