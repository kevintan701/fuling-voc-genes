"""Shared pieces: sampling defaults, output locations, run metadata."""

from __future__ import annotations

import json
import platform
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SIM_DIR = Path(__file__).resolve().parent / "simulated"
RESULTS_DIR = REPO / "results" / "bioassay"

SAMPLE_DEFAULTS = dict(draws=1000, tune=1000, chains=4, target_accept=0.98)
HDI_PROB = 0.95


def output_dir(simulated: bool) -> Path:
    """Simulated runs never write under results/; real runs never under simulated/."""
    out = SIM_DIR / "output" if simulated else RESULTS_DIR
    out.mkdir(parents=True, exist_ok=True)
    return out


def prefix(simulated: bool) -> str:
    return "SIMULATED_" if simulated else ""


def run_metadata(analysis: str, source: Path, simulated: bool, seed: int, status: str, **extra) -> dict:
    import arviz
    import numpy
    import pandas
    import pymc

    return {
        "analysis": analysis,
        "status": status,  # "pre-specified" or "exploratory"
        "simulated": simulated,
        "source": str(source),
        "seed": seed,
        "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "versions": {"python": platform.python_version(), "pymc": pymc.__version__,
                     "arviz": arviz.__version__, "numpy": numpy.__version__,
                     "pandas": pandas.__version__},
        **extra,
    }


def write_metadata(path: Path, meta: dict) -> None:
    path.write_text(json.dumps(meta, indent=2, default=str) + "\n")


def stamp_simulated(fig) -> None:
    fig.text(0.5, 0.5, "SIMULATED", fontsize=60, color="0.6", alpha=0.25,
             ha="center", va="center", rotation=30)


def diagnostics(idata, var_names) -> dict:
    import arviz as az

    summ = az.summary(idata, var_names=var_names)
    ess_col = "ess_bulk" if "ess_bulk" in summ.columns else [c for c in summ.columns if "ess" in c][0]
    div = int(idata.sample_stats["diverging"].sum()) if "diverging" in idata.sample_stats else None
    return {"max_r_hat": float(summ["r_hat"].max()), "min_ess_bulk": float(summ[ess_col].min()),
            "divergences": div}


def interval(draws, prob: float = HDI_PROB) -> tuple[float, float, float]:
    """Posterior median and the central (equal-tailed) interval."""
    import numpy as np

    lo, mid, hi = np.quantile(np.asarray(draws).ravel(), [(1 - prob) / 2, 0.5, 1 - (1 - prob) / 2])
    return float(mid), float(lo), float(hi)
