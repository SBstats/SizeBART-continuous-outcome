# Cluster runs (SLURM)

SizeBART 0.0.0 (model with intercept, default sampler). Five arrays, 1580 tasks, each on one core. Every array is
submitted whole. Set `--account` and `--qos` in the `*.sbatch` files for your allocation before submitting.

| Study | sbatch | Tasks | Memory | Time limit |
|---|---|---|---|---|
| motivating | `motivating.sbatch` | 400 | 4 GB | 6 h |
| prediction | `prediction.sbatch` | 400 | 4 GB | 24 h |
| sensitivity | `sensitivity.sbatch` | 500 | 4 GB | 12 h |
| scaling | `scaling.sbatch` | 240 | 8 GB | 24 h |
| convergence | `convergence.sbatch` | 40 | 4 GB | 4 h |

## Step 1: upload

Upload the repository to a path without spaces. The application data and the local libraries are not needed:

```bash
rsync -av --exclude application --exclude 'Rlib_*' --exclude 'simulations/output' \
      --exclude 'simulations/logs' --exclude 'simulations/tmp' --exclude validation/output --exclude .git \
      ./ <user>@<cluster>:<path>/SizeBART-continuous-outcome/
```

## Step 2: set up (once, on a login node)

```bash
cd <path>/SizeBART-continuous-outcome/simulations
bash slurm/setup.sh
```

It installs the dependencies, builds `../SizeBART` (0.0.0) into your R library with a build stamp, and runs four
checks. The last lines must read `[check_env] ok: SizeBART 0.0.0 ...`, `[check_seeds] OK ...`,
`[check_seeds_07] OK ...` and `[stamp_code] ok: ...`.

## Step 3: submit

```bash
bash slurm/submit_all.sh all
squeue -u $USER          # ts_motiv, ts_pred, ts_sens, ts_scale, ts_conv
```

If the scheduler refuses part of it, submit the missing studies by name, e.g. `bash slurm/submit_all.sh scaling`.
A study whose job is still queued or running is never submitted twice.

## Step 4: after all jobs have left the queue

```bash
Rscript slurm/check_progress.R
ls output/convergence/*/ | grep -c rds     # 40
```

`check_progress.R` prints one `sbatch --array=<ids> slurm/<study>.sbatch` line per study with missing tasks. For
study 07, rerun missing ids with `sbatch --array=<ids> slurm/convergence.sbatch`. Reruns use the same seeds and skip
the files that already exist.

## Step 5: bring the results back

```bash
rsync -av <user>@<cluster>:<path>/SizeBART-continuous-outcome/simulations/output/ output/
```

Then aggregate as described in `../README.md`.
