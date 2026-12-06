# SizeBART for continuous outcomes: code for the simulations and data analyses of the paper

[![License: GPL-3](https://img.shields.io/badge/License-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

This repository contains the code for the simulation studies and real-data analyses of the paper

> Bhandari, S., Chiu, B., and Ji, Y. (2026). *SizeBART for adaptive ensemble size in Bayesian additive regression trees*.
> Submitted.

The R package itself is developed at <https://github.com/SBstats/SizeBART>.

> **Data availability: this repository does not contain the multiple myeloma dataset.**
> The multiple myeloma application (Section 5 of the paper) uses patient-level data from the University of Chicago
> Multiple Myeloma Epidemiology (MMEP) study. These data cannot be shared, so neither the data nor any file derived
> from them (analysis file, synthetic copy, summary statistics or per-patient results) is included here. The code of
> that analysis is included so that it is fully documented, but it runs only where the cohort data are available.
> All other results (the simulation studies, the count-mixing study, the validation checks and the second
> application on the public California housing data) can be reproduced from this repository alone.

## About SizeBART

SizeBART gives each tree in a generous pool of candidate trees an inclusion indicator and averages over the number of
active trees, so that its posterior is a Bayesian model average of BART models of different sizes. The inactive trees
are integrated out exactly, so the cost of a sweep follows the number of trees that the data support.

## Installation

The results of the paper were produced with SizeBART 0.0.0, whose sources are in `SizeBART/`. The scripts look for
it in `Rlib_SizeBART/` at the root of this repository:

```bash
mkdir -p Rlib_SizeBART
R CMD INSTALL -l Rlib_SizeBART SizeBART
```

The released package (<https://github.com/SBstats/SizeBART>) contains the same code and gives identical fits:

```r
# install.packages("remotes")
remotes::install_github("SBstats/SizeBART")
```

## Repository structure

```
SizeBART-continuous-outcome/
├── SizeBART/      the R package, version 0.0.0, as used for the paper
├── simulations/   simulation studies 1-3, the motivating example, the convergence check and the infinite BART
│                  comparison: protocol, runners, SLURM job files, aggregation, figures and tables
│                  (simulations/README.md)
├── meff-study/    Study 4: mixing of the number of trees and its effect on prediction (meff-study/README.md)
├── application/   multiple myeloma application (Section 5): code only, the data are NOT included;
│                  calhousing/: second application on the public California housing data (application/README.md)
└── validation/    exact-posterior and Geweke checks of the sampler, and numerical checks of the theory
```

## Reproducing the results

The package was developed under the working name tsbart (version 0.6.0), and the stored result files and run logs
record that name. SizeBART 0.0.0 is the same code with the names changed: its fits are bit-identical to those of
tsbart 0.6.0.

The simulation studies were run as SLURM array jobs. Set the account and QOS of your allocation in the `*.sbatch`
files before submitting (see `simulations/slurm/README.md`).

```bash
# simulation studies 1-3, motivating example, convergence check (SLURM cluster)
cd simulations
bash slurm/setup.sh && bash slurm/submit_all.sh all
Rscript slurm/check_progress.R
Rscript paper/aggregate.R && Rscript paper/make_figures.R && Rscript paper/make_tables.R
Rscript paper/make_tab_prediction_lpd.R

# Study 4 (SLURM cluster)
cd ../meff-study
bash slurm/setup.sh && bash slurm/submit.sh
Rscript aggregate.R && Rscript make_paper_figures.R

# second application: California housing (public data; download instructions in application/calhousing/README.md)
cd ../application/calhousing
bash run_all.sh

# multiple myeloma application: requires the cohort data, which are NOT included in this repository
# cd .. && SIZEBART_APP_DATA=real bash run_all.sh

# validation
cd ../../validation
Rscript enumeration_checks.R
```

See the README of each folder for details.

## Citation

```bibtex
@unpublished{bhandari2026SizeBART,
  title   = {{SizeBART} for adaptive ensemble size in {B}ayesian additive regression trees},
  author  = {Bhandari, Saurabh and Chiu, Brian and Ji, Yuan},
  note    = {Submitted},
  year    = {2026}
}
```

## License

GPL-3. See [LICENSE](LICENSE).
