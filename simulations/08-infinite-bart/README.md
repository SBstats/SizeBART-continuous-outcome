# Infinite BART as an extra comparator on Study 1 data

Fits infinite BART (Battiston and Luo, *Statistics and Computing* 2026, 36:244) to the **same data sets** as Study 1
(`02-prediction/`) and compares it with the stored SizeBART, BART-50, BART-200 and CV-selected fits. Nothing of Study 1
is rerun: the data sets are regenerated from the Study 1 seeds, and `run_task.R` checks each data seed against the
stored SizeBART result.

| | |
|---|---|
| Settings | Friedman $n=1500$ and $n=5000$ ($\sigma=1$); piecewise and additive, $n=1500$, SNR 10 |
| Replications | 1-50 of each setting (the replications that also have the CV-selected size) |
| Tasks | 400, one fit each (array `1-400`): 2 configurations x 4 settings x 50 replications |
| Code | the authors' R code, `github.com/yumcgill/Infinite-BART`, pinned commit in `protocol_08.R` |
| Configurations | both of the authors' configurations, each on every data set: `IBART_paper`, that of their prediction experiments (leaf variance 0.1 on the standardised response, IBP start and hyperpriors of their Section 4 = code defaults); `IBART_cal`, the calibrated one of their Section 4.2 timing study (`timing_study.R`: IBP start of 40 trees per observation, sharing probability 0.5, 100 trees in total; leaf variance by the Chipman et al. rule, $k=2$, 40 trees). Both: $P(\sigma<1)=0.9$ on the standardised response, no sparse split prior |
| Schedule | 1000 burn-in + 5000 sweeps (as Study 1), every 10th kept (500 draws, to bound the memory of the stored $W$ matrices) |
| Output | `output/infinite_bart/<cell>/r<rrr>_IBART_paper.rds`, `r<rrr>_IBART_cal.rds` |

The repository of the authors has no licence, so its code is not copied here. `setup_ibart.sh` clones it into
`08-infinite-bart/ibart_src/` (ignored by git) at the pinned commit.

## On a SLURM cluster (from `simulations/`)

```bash
bash 08-infinite-bart/setup_ibart.sh       # once: clone the pinned commit, compile check
bash 08-infinite-bart/submit_ibart.sh      # 400 tasks (1 core, 8 GB, 12 h)
```

A task whose result file exists exits at once, so resubmitting the array after failures is safe.

## Afterwards (locally, from `simulations/`)

Copy `output/infinite_bart/` back next to the existing `output/prediction/`.

Computing time (panel (b) of the figure) comes from a separate local run, not from the cluster fits: SizeBART
(SizeBART 0.0.0, installed in the project library `../Rlib_SizeBART`) and both infinite BART configurations are fitted
to replication 1 of each setting on one machine, one core, single-threaded BLAS, same schedule (1000 + 5000, every 10th
kept), no test points, so the timed call is the sampler only. 12 fits, each in a fresh R process:

```bash
nohup caffeinate -i bash 08-infinite-bart/run_timing.sh > logs/infinite_bart_timing.log 2>&1 &
                                           # timing_fit.R <setting 1..4> <TS|IBART_paper|IBART_cal>
                                           # -> output/infinite_bart_timing/<cell>_<method>.rds (about 2.5 h)
```

Then

```bash
Rscript 08-infinite-bart/compare.R         # needs all 12 timing files; also writes tables/infinite_bart_timing.csv
                                           # tables/infinite_bart_{rows,summary}.csv, tables/tab_infinite_bart_trees.tex,
                                           # figures/fig_infinite_bart.png (copy to the manuscript figures/ folder)
```
