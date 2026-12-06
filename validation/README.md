# Validation

The correctness tests of the sampler are in the package test suite (`../SizeBART/tests/testthat/`: exact
enumeration of small posteriors for every kernel, brute-force conditionals of the redraw moves, primitives and
acceptance ratios). Run them with `NOT_CRAN=true` to include the slow tests. This folder holds the checks reported
in the paper.

| File | What |
|---|---|
| `enumeration_checks.R` | Exact-posterior (n = 8, M_max = 3, Z_X = 0.50) checks for 10 sampler configurations and a Geweke test (Appendix C, Table of validation checks). Results: `results/enumeration_checks.txt`, `results/tab_validation.tex` |
| `theory_checks/check_general_results.R` | Exact-enumeration checks of Propositions 2 and 3 (Section 3.4), independent of the package code |
| `results/tests_0.6.0.txt` | Summary of the full test suite of the package with `NOT_CRAN=true` |

Run from this folder, with SizeBART 0.0.0 installed (for example in `../Rlib_SizeBART`):

    R_LIBS=../Rlib_SizeBART Rscript enumeration_checks.R
    Rscript theory_checks/check_general_results.R
