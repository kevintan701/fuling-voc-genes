"""Simulated count tables with known parameters, for testing the models only.

Everything written here is fiction. Files carry ``SIMULATED_`` in their names,
go to ``code/bioassay/simulated/`` (ignored by git), and must never be quoted
as a result.

    python -m bioassay.simulate          # from code/
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

SIM_DIR = Path(__file__).resolve().parent / "simulated"


def _expit(x):
    return 1.0 / (1.0 + np.exp(-x))


def simulate_s1(
    ec50: dict[str, float],
    slope: dict[str, float],
    control_rate: float = 0.05,
    sd_control_logit: float = 0.3,
    sd_experiment_log10: float = 0.05,
    n_experiments: int = 3,
    n_units: int = 3,
    n_total: int = 100,
    n_conc: int = 6,
    fold: float = 2.0,
    assay_type: str = "contact",
    exposure_h: float = 24.0,
    seed: int = 1,
) -> pd.DataFrame:
    """Dose-response counts: p = c + (1 - c) * expit(slope * (log10 d - log10 EC50))."""
    rng = np.random.default_rng(seed)
    rows = []
    for e in range(1, n_experiments + 1):
        exp_id = f"E{e}"
        c_e = _expit(np.log(control_rate / (1 - control_rate)) + rng.normal(0, sd_control_logit))
        shift = rng.normal(0, sd_experiment_log10)
        for u in range(1, n_units + 1):
            rows.append(("solvent_control", 0.0, exp_id, f"{exp_id}_ctrl_{u}",
                         rng.binomial(n_total, c_e), True, "solvent"))
        for name, mid in ec50.items():
            steps = np.arange(n_conc) - (n_conc - 1) / 2
            for j, conc in enumerate(mid * fold**steps):
                eta = slope[name] * (np.log10(conc) - np.log10(mid) - shift)
                p = c_e + (1 - c_e) * _expit(eta)
                for u in range(1, n_units + 1):
                    rows.append((name, round(float(conc), 6), exp_id,
                                 f"{exp_id}_{name}_c{j}_{u}", rng.binomial(n_total, p), False, ""))
    df = pd.DataFrame(rows, columns=["compound", "concentration_mg_per_L", "experiment_id",
                                     "unit_id", "n_responded", "is_control", "control_type"])
    df["assay_type"] = assay_type
    df["exposure_h"] = exposure_h
    df["n_total"] = n_total
    df["is_control"] = df["is_control"].map({True: "TRUE", False: "FALSE"})
    return df[["compound", "assay_type", "concentration_mg_per_L", "exposure_h", "experiment_id",
               "unit_id", "n_responded", "n_total", "is_control", "control_type"]]


def simulate_s2(
    lt50_h: float = 50.0,
    slope_per_doubling: float = 3.0,
    control_logit_at_48h: float = -3.5,
    control_slope: float = 0.3,
    sd_experiment: float = 0.2,
    sd_unit: float = 0.2,
    times_h=(24.0, 48.0, 72.0),
    n_experiments: int = 3,
    n_units: int = 3,
    n_total: int = 100,
    assay_type: str = "coculture_juvenile",
    seed: int = 2,
) -> pd.DataFrame:
    """Time-course counts: the same unit is counted at every time point.

    Treated: logit p = slope * log2(t / LT50) + experiment + unit effects.
    Each time point is drawn independently given p (as if a fresh subsample
    were scored); real cumulative counts are more tightly coupled than that.
    """
    rng = np.random.default_rng(seed)
    groups = [("treated", False, ""), ("reference_fungus_control", True, "reference_fungus"),
              ("blank_control", True, "blank")]
    rows = []
    for e in range(1, n_experiments + 1):
        exp_id = f"E{e}"
        u_e = rng.normal(0, sd_experiment)
        for name, is_ctrl, ctype in groups:
            for u in range(1, n_units + 1):
                unit = f"{exp_id}_{name}_{u}"
                u_u = rng.normal(0, sd_unit)
                for t in times_h:
                    if is_ctrl:
                        eta = control_logit_at_48h + control_slope * np.log2(t / 48.0)
                    else:
                        eta = slope_per_doubling * np.log2(t / lt50_h)
                    p = _expit(eta + u_e + u_u)
                    rows.append((name, assay_type, 0.0 if is_ctrl else np.nan, t, exp_id, unit,
                                 rng.binomial(n_total, p), n_total,
                                 "TRUE" if is_ctrl else "FALSE", ctype))
    return pd.DataFrame(rows, columns=["compound", "assay_type", "concentration_mg_per_L",
                                       "exposure_h", "experiment_id", "unit_id", "n_responded",
                                       "n_total", "is_control", "control_type"])


def simulate_s2_cumulative(
    lt50_h: float = 50.0,
    shape: float = 3.0,
    background_at_72h: float = 0.05,
    sd_experiment: float = 0.0,
    sd_unit: float = 0.2,
    times_h=(24.0, 48.0, 72.0),
    n_experiments: int = 3,
    n_units: int = 3,
    n_total: int = 100,
    assay_type: str = "coculture_juvenile",
    seed: int = 3,
) -> pd.DataFrame:
    """Time-course counts that are truly cumulative within a unit.

    Each individual has a response time. Background responses arrive at a
    constant rate in every group; treated units add a Weibull hazard whose
    median is ``lt50_h``. The count at each time is the number that have
    responded by then, so it never decreases.
    """
    rng = np.random.default_rng(seed)
    times = np.asarray(times_h, float)
    rate0 = -np.log(1 - background_at_72h) / 72.0
    scale = lt50_h / np.log(2.0) ** (1.0 / shape)
    groups = [("treated", False, ""), ("reference_fungus_control", True, "reference_fungus"),
              ("blank_control", True, "blank")]
    rows = []
    for e in range(1, n_experiments + 1):
        exp_id = f"E{e}"
        r_e = rng.normal(0, sd_experiment)
        for name, is_ctrl, ctype in groups:
            for u in range(1, n_units + 1):
                unit = f"{exp_id}_{name}_{u}"
                frailty = np.exp(r_e + rng.normal(0, sd_unit))
                hazard = rate0 * times + (0.0 if is_ctrl else (times / scale) ** shape)
                cdf = 1.0 - np.exp(-frailty * hazard)
                cells = np.diff(np.concatenate([[0.0], cdf, [1.0]]))
                counts = np.cumsum(rng.multinomial(n_total, cells)[:-1])
                for t, y in zip(times, counts):
                    rows.append((name, assay_type, 0.0 if is_ctrl else np.nan, t, exp_id, unit,
                                 int(y), n_total, "TRUE" if is_ctrl else "FALSE", ctype))
    return pd.DataFrame(rows, columns=["compound", "assay_type", "concentration_mg_per_L",
                                       "exposure_h", "experiment_id", "unit_id", "n_responded",
                                       "n_total", "is_control", "control_type"])


# Made-up parameter values, chosen only to give well-separated curves.
DEMO_EC50 = {"compound_A": 20.0, "compound_B": 200.0, "compound_C": 450.0}
DEMO_SLOPE = {"compound_A": 4.0, "compound_B": 3.0, "compound_C": 5.0}


def write_demo(out_dir: Path = SIM_DIR) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, df in [("SIMULATED_s1_contact.csv", simulate_s1(DEMO_EC50, DEMO_SLOPE)),
                     ("SIMULATED_s2_coculture.csv", simulate_s2()),
                     ("SIMULATED_s2_coculture_cumulative.csv", simulate_s2_cumulative())]:
        path = out_dir / name
        df.to_csv(path, index=False)
        paths.append(path)
    return paths


if __name__ == "__main__":
    for p in write_demo():
        print("wrote", p)
