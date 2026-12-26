#!/usr/bin/env bash
# Rebuild both analysis environments from the lock files, inside the project only.
#
#   bash code/setup_env.sh          # Python + R
#   bash code/setup_env.sh python   # Python only
#   bash code/setup_env.sh r        # R only
#
# Nothing is installed outside the repository: Python goes into .venv/,
# R goes into code/r/renv/library/ and code/r/.bootstrap/.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

WHAT="${1:-all}"
PYTHON_BIN="${PYTHON_BIN:-python3.13}"
CRAN="${CRAN:-https://cloud.r-project.org}"

setup_python() {
  echo "==> Python environment in .venv/ (using $PYTHON_BIN)"
  command -v "$PYTHON_BIN" >/dev/null 2>&1 || {
    echo "  $PYTHON_BIN not found. Set PYTHON_BIN to a Python 3.11+ interpreter." >&2
    exit 1
  }
  [ -d .venv ] || "$PYTHON_BIN" -m venv .venv
  .venv/bin/python -m pip install --quiet --upgrade pip setuptools wheel
  .venv/bin/python -m pip install --quiet -r code/requirements.txt
  echo "  done: $(.venv/bin/python --version)"
}

setup_r() {
  echo "==> R environment in code/r/renv/"
  command -v Rscript >/dev/null 2>&1 || {
    echo "  Rscript not found; skipping the R control script environment." >&2
    return 0
  }
  # Homebrew's gfortran 14 derives -mmacosx-version-min from the Darwin version
  # and gets 18.0, which clang rejects now that macOS numbering has jumped to 26.
  # Every package with Fortran in it (minqa, lmtest, SparseM, ...) then fails to
  # build. Pinning the deployment target for this install fixes it and changes
  # nothing outside this process.
  if [ "$(uname -s)" = "Darwin" ]; then
    export MACOSX_DEPLOYMENT_TARGET="${MACOSX_DEPLOYMENT_TARGET:-15.0}"
  fi
  mkdir -p code/r/.bootstrap
  R_LIBS_USER="$REPO_ROOT/code/r/.bootstrap" Rscript -e \
    "if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv', repos = '$CRAN', lib = Sys.getenv('R_LIBS_USER'))"
  (cd code/r && R_LIBS_USER="$REPO_ROOT/code/r/.bootstrap" Rscript -e \
    "options(repos = c(CRAN = '$CRAN')); renv::restore(prompt = FALSE)")
  echo "  done"
}

case "$WHAT" in
  all)    setup_python; setup_r ;;
  python) setup_python ;;
  r)      setup_r ;;
  *) echo "usage: bash code/setup_env.sh [all|python|r]" >&2; exit 2 ;;
esac

echo
echo "Check it worked:  .venv/bin/python -m pytest code/tests -q"
