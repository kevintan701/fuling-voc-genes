# Analysis code

Statistical analysis of the nematicidal bioassays: S1 (dose-response
re-modelling) and S2 (time course). Python is the main analysis; R serves one
cross-check script and nothing else.

Nothing here reads the genome. Nothing here needs the genome.

## Rebuilding the environment

One command, from the repository root:

```bash
bash code/setup_env.sh
```

It creates `.venv/` from `code/requirements.txt` and restores the R library from
`code/r/renv.lock`. Everything is installed inside the repository: no global
site-packages, no global R library, no system package manager. `bash
code/setup_env.sh python` and `bash code/setup_env.sh r` do one half each.

Then check it:

```bash
.venv/bin/python -m pytest code/tests -q
```

### What gets built where

| path | contents | tracked? |
| --- | --- | --- |
| `.venv/` | Python 3.13 virtual environment | no |
| `code/requirements.in` | the packages we actually ask for | yes |
| `code/requirements.txt` | the full pinned resolution (`pip freeze`) | yes |
| `code/r/renv.lock` | pinned R packages | yes |
| `code/r/renv/library/` | the restored R library | no |
| `code/r/.bootstrap/` | renv itself, so the global R library stays untouched | no |

`PYTHON_BIN` overrides the interpreter (default `python3.13`; 3.11 and 3.12 also
work). To add a Python package, add it to `requirements.in`, install, and
re-freeze:

```bash
.venv/bin/python -m pip install -r code/requirements.in
.venv/bin/python -m pip freeze > code/requirements.txt
```

To add an R package: `cd code/r && Rscript -e 'renv::install("pkg"); renv::snapshot()'`.

### The R build on macOS

The R packages build from source and need a Fortran compiler (`brew install gcc`
provides `gfortran`). The first `setup_env.sh r` therefore takes ten to twenty
minutes, mostly `TMB`; the Python half takes about one.

Homebrew's gfortran 14 works out `-mmacosx-version-min` from the Darwin kernel
version and arrives at `18.0`, which clang rejects now that macOS numbering has
jumped from 15 to 26. Every package containing Fortran — `minqa`, `lmtest`,
`SparseM`, and so the whole `glmmTMB` and `drc` dependency trees — then fails to
compile. `setup_env.sh` exports `MACOSX_DEPLOYMENT_TARGET=15.0` for the duration
of the install, which is enough. If you install an R package by hand and it dies
on a `.f` file, that is the reason.

## Layout

```
code/
  setup_env.sh          rebuild both environments
  requirements.in/.txt  Python dependencies
  bioassay/             the analysis package
    simulated/          generated simulated data (never tracked)
  r/                    the R cross-check script and its renv lock
  tests/                pytest suite
```

## The bioassay analyses

Run from `code/`, with the virtual environment's interpreter:

```bash
../.venv/bin/python -m bioassay.simulate                      # writes SIMULATED_* tables
../.venv/bin/python -m bioassay.s1_dose_response <csv> --assay contact   [--simulated]
../.venv/bin/python -m bioassay.s2_time_course  <csv> --assay coculture_juvenile [--simulated]
../.venv/bin/python -m bioassay.s2_survival     <csv> --assay coculture_juvenile [--simulated]   # sensitivity analysis
cd r && Rscript crosscheck_s1.R <csv> contact [--simulated]    # after the Python run
```

Tests: `.venv/bin/python -m pytest code/tests -q` from the repository root
(`-m "not slow"` skips the model fits).

Real tables are read only from `data/raw/` and write to `results/bioassay/`.
Simulated tables are read only from `code/bioassay/simulated/` and write to
`code/bioassay/simulated/output/`; every simulated file name starts with
`SIMULATED_` and every simulated figure is watermarked. The loader refuses to
mix the two.

### What is pre-specified

Fixed on 2026-12-26, before any raw counts were received. Changes after the
data arrive are allowed but must be listed here with the date and the reason,
and the affected output is then labelled exploratory.

**Primary analysis** is the Python hierarchical model. The R script is a
cross-check, not an alternative to choose from afterwards.

**S1, dose-response** (`bioassay/s1_dose_response.py`), one assay type at a time:

- curve: `p = c + (1 - c) * expit(slope * (log10 dose - log10 EC50 - u_experiment))`;
  control units have `p = c`. The control response `c` is estimated with the
  curves; counts are not corrected beforehand.
- likelihood: beta-binomial, to allow unit-to-unit scatter beyond binomial.
- experiment shifts `u` sum to zero, so EC50 describes the experiments run; the
  `ec50_new_experiment` interval adds the between-experiment spread.
- reported: EC50 and EC90 (posterior median, central 95 % interval), slope,
  all pairwise EC50 ratios, R-hat, effective sample size, divergences, and the
  share of units inside their 95 % posterior predictive interval.

| parameter | prior |
| --- | --- |
| mean control response (logit) | Normal(logit 0.05, 1) |
| between-experiment sd of control response (logit) | HalfNormal(0.5) |
| log10 EC50, per compound | Normal(mean log10 of the tested concentrations, 1.5) |
| slope, per compound | LogNormal(log 4, 0.75) |
| between-experiment sd of log10 EC50 | HalfNormal(0.15) |
| beta-binomial concentration kappa | LogNormal(log 50, 1) |

The EC50 prior is centred using the design (which concentrations were tested),
never the responses.

**S2, time course** (`bioassay/s2_time_course.py`):

- `logit p = a_group + b_group * log2(t / 48 h) + experiment + unit`, binomial.
  Groups are the treatment and each kind of control, fitted together.
- reported: LT50 for treated groups with its 95 % interval, the probability that
  it lies inside the observed time range, and fitted against observed
  proportions for every group and time.
- sensitivity analysis (`bioassay/s2_survival.py`): the same counts as
  interval-censored survival data. Each unit's counts become the numbers that
  responded within each interval, with a multinomial likelihood. A constant
  background hazard is estimated from the control groups and shared with the
  treated units; the treatment adds a Weibull hazard. Reported: the LT50
  attributable to the treatment, the LT50 of the total response, the Weibull
  shape and the background response at the last time point. A later count
  lower than an earlier one is treated as a recount and raised to the earlier
  value; the number of such corrections is written to the run record.

| parameter | prior |
| --- | --- |
| intercept at 48 h, per group (logit) | Normal(0, 2.5) |
| slope per doubling of time, per group | Normal(0, 2.5) |
| between-experiment sd (logit) | HalfNormal(0.5) |
| between-unit sd (logit) | HalfNormal(0.5) |

| parameter (survival model) | prior |
| --- | --- |
| log background rate (per hour) | Normal(log of the rate giving 5 % by 72 h, 1) |
| log ratio between control groups | Normal(0, 0.5), summing to zero |
| log Weibull scale (hours), per treated group | Normal(log 48, 1) |
| Weibull shape, per treated group | LogNormal(log 2, 0.5) |
| between-experiment sd (log hazard) | HalfNormal(0.5) |
| between-unit sd (log hazard) | HalfNormal(0.5) |

**Sampling**: 4 chains, 1000 warm-up and 1000 draws each, target acceptance
0.98, seed 20261226. A run is acceptable when R-hat < 1.01 for the reported
parameters, there are no divergences, and bulk effective sample size > 400.

## Exploratory analyses

Analyses outside the pre-specified plan live in `code/exploratory/` and say so
in their output. Their written summaries are in `results/*.md`.

```bash
.venv/bin/python code/exploratory/tan2025_wood_decline.py    # from the repository root
```

`tan2025_wood_decline.py` re-analyses a published table
(`data/published/tan2025_table1.csv`): the decline of nematode density in
inoculated logs. It writes a summary table to `results/` and a figure to
`docs/assets/figures/`.
