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
