"""S2: time course of the response under volatile exposure (co-culture assays).

The same unit (dish) is counted at 24, 48 and 72 h, so its counts are not
independent. Model, for groups g (the treatment and each kind of control),
experiments e and units u:

    logit p = a_g + b_g * log2(t / 48 h) + r_e + r_u
    y       ~ Binomial(n, p)

``a_g`` is the logit response at 48 h and ``b_g`` the change per doubling of
time. The median response time of a group is LT50_g = 48 h * 2 ** (-a_g / b_g);
it is reported for treated groups only, together with the share of posterior
draws that put it inside the observed time range. Outside that range it is an
extrapolation and is flagged as such.

Experiment effects sum to zero, so LT50 describes the experiments actually
run; the ``new_experiment`` columns add the between-experiment spread.

Control groups are modelled alongside, not subtracted: the table of fitted
proportions at each time shows treated and control side by side.
Limitation: counts are cumulative within a unit; a unit-level random intercept
captures most but not all of that dependence. An interval-censored survival
model is the planned sensitivity analysis.

    python -m bioassay.s2_time_course data/raw/<file>.csv --assay coculture_juvenile
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import common
from .io import index_of, load_counts

T_REF = 48.0
PRIORS = {"intercept_sd": 2.5, "slope_sd": 2.5, "experiment_sd": 0.5, "unit_sd": 0.5}


def prepare(df: pd.DataFrame, assay_type: str) -> dict:
    d = df[df["assay_type"] == assay_type].copy()
    if d.empty:
        raise ValueError(f"no rows for assay_type={assay_type!r}")
    if d["exposure_h"].isna().any():
        raise ValueError("every row of a time-course table needs exposure_h")
    if d["exposure_h"].nunique() < 2:
        raise ValueError("a time course needs at least two time points")
    d["group"] = np.where(d["is_control"], d["control_type"] + "_control", d["compound"])
    # unit ids are only unique within an experiment unless the team made them so
    d["unit_key"] = d["experiment_id"] + "|" + d["unit_id"]
    if d.duplicated(["unit_key", "exposure_h"]).any():
        raise ValueError("a unit appears twice at the same time point")
    g_idx, groups = index_of(d["group"])
    e_idx, experiments = index_of(d["experiment_id"])
    u_idx, units = index_of(d["unit_key"])
    treated_groups = sorted(d.loc[~d["is_control"], "group"].unique())
    return dict(frame=d.reset_index(drop=True), g_idx=g_idx, groups=groups, e_idx=e_idx,
                experiments=experiments, u_idx=u_idx, units=units, treated_groups=treated_groups,
                x=np.log2(d["exposure_h"].to_numpy(float) / T_REF),
                y=d["n_responded"].to_numpy(), n=d["n_total"].to_numpy(),
                t_min=float(d["exposure_h"].min()), t_max=float(d["exposure_h"].max()))


def build_model(data: dict):
    import pymc as pm

    coords = {"group": data["groups"], "experiment": data["experiments"], "unit": data["units"]}
    with pm.Model(coords=coords) as model:
        a = pm.Normal("intercept", 0.0, PRIORS["intercept_sd"], dims="group")
        b = pm.Normal("slope", 0.0, PRIORS["slope_sd"], dims="group")
        sd_e = pm.HalfNormal("experiment_sd", PRIORS["experiment_sd"])
        sd_u = pm.HalfNormal("unit_sd", PRIORS["unit_sd"])
        z_e = pm.ZeroSumNormal("z_experiment", sigma=1.0, dims="experiment")
        r_e = pm.Deterministic("experiment_effect", sd_e * z_e, dims="experiment")
        z_u = pm.Normal("z_unit", 0.0, 1.0, dims="unit")
        eta = (a[data["g_idx"]] + b[data["g_idx"]] * data["x"]
               + r_e[data["e_idx"]] + sd_u * z_u[data["u_idx"]])
        pm.Binomial("y", n=data["n"], logit_p=eta, observed=data["y"])
    return model


def fit(data: dict, seed: int = 20261226, **sample_kwargs):
    import pymc as pm

    kwargs = {**common.SAMPLE_DEFAULTS, **sample_kwargs}
    with build_model(data):
        idata = pm.sample(random_seed=seed, progressbar=False, **kwargs)
        pm.sample_posterior_predictive(idata, random_seed=seed, progressbar=False,
                                       extend_inferencedata=True)
    return idata


def lt50_draws(idata, group: str, new_experiment: bool = False) -> np.ndarray:
    a = idata.posterior["intercept"].sel(group=group).values.ravel()
    if new_experiment:  # add the between-experiment spread
        sd = idata.posterior["experiment_sd"].values.ravel()
        a = a + sd * np.random.default_rng(0).normal(size=a.size)
    b = idata.posterior["slope"].sel(group=group).values.ravel()
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        lt = T_REF * 2.0 ** (-a / b)
    return np.where(b > 0, lt, np.inf)  # no rise with time: 50 % is never reached


def summarise(idata, data: dict) -> pd.DataFrame:
    rows = []
    for g in data["treated_groups"]:
        lt = lt50_draws(idata, g)
        mid, lo, hi = common.interval(lt)
        inside = float(((lt >= data["t_min"]) & (lt <= data["t_max"])).mean())
        _, nlo, nhi = common.interval(lt50_draws(idata, g, new_experiment=True))
        rows.append({"group": g, "lt50_h_median": mid, "lt50_h_lo95": lo, "lt50_h_hi95": hi,
                     "lt50_h_new_experiment_lo95": nlo, "lt50_h_new_experiment_hi95": nhi,
                     "prob_lt50_within_observed_times": inside,
                     "extrapolated": bool(mid < data["t_min"] or mid > data["t_max"])})
    return pd.DataFrame(rows)


def fitted_proportions(idata, data: dict) -> pd.DataFrame:
    """Posterior proportion for a typical unit, each group at each observed time."""
    rows = []
    for g in data["groups"]:
        a = idata.posterior["intercept"].sel(group=g).values.ravel()
        b = idata.posterior["slope"].sel(group=g).values.ravel()
        for t in sorted(data["frame"]["exposure_h"].unique()):
            p = 1.0 / (1.0 + np.exp(-(a + b * np.log2(t / T_REF))))
            mid, lo, hi = common.interval(p)
            obs = data["frame"].query("group == @g and exposure_h == @t")
            rows.append({"group": g, "exposure_h": t, "fitted_median": mid, "fitted_lo95": lo,
                         "fitted_hi95": hi,
                         "observed_pooled": obs["n_responded"].sum() / obs["n_total"].sum()})
    return pd.DataFrame(rows)


def plot(idata, data: dict, path: Path, simulated: bool, title: str) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    grid = np.linspace(data["t_min"] * 0.8, data["t_max"] * 1.1, 100)
    d = data["frame"]
    for i, g in enumerate(data["groups"]):
        colour = f"C{i}"
        a = idata.posterior["intercept"].sel(group=g).values.ravel()[:, None]
        b = idata.posterior["slope"].sel(group=g).values.ravel()[:, None]
        p = 1.0 / (1.0 + np.exp(-(a + b * np.log2(grid[None, :] / T_REF))))
        lo, mid, hi = np.quantile(p, [0.025, 0.5, 0.975], axis=0)
        ax.fill_between(grid, lo, hi, color=colour, alpha=0.18, linewidth=0)
        ax.plot(grid, mid, color=colour, label=g)
        m = d["group"] == g
        ax.scatter(d.loc[m, "exposure_h"], d.loc[m, "n_responded"] / d.loc[m, "n_total"],
                   s=14, color=colour, alpha=0.6, edgecolor="none")
    ax.set_xlabel("Exposure time (h)")
    ax.set_ylabel("Proportion responding")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title(("SIMULATED DATA: " if simulated else "") + title)
    ax.legend(frameon=False, fontsize=8)
    if simulated:
        common.stamp_simulated(fig)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def run(path: Path, assay_type: str, simulated: bool, seed: int = 20261226, **sample_kwargs) -> dict:
    df = load_counts(path, simulated=simulated)
    data = prepare(df, assay_type)
    idata = fit(data, seed=seed, **sample_kwargs)
    out = common.output_dir(simulated)
    stem = f"{common.prefix(simulated)}s2_{assay_type}"
    summary = summarise(idata, data)
    fitted = fitted_proportions(idata, data)
    summary.to_csv(out / f"{stem}_lt50.csv", index=False)
    fitted.to_csv(out / f"{stem}_fitted.csv", index=False)
    plot(idata, data, out / f"{stem}_time_course.png", simulated, f"time course, {assay_type}")
    diag = common.diagnostics(idata, ["intercept", "slope", "experiment_sd", "unit_sd"])
    meta = common.run_metadata("S2 time course", Path(path), simulated, seed, "pre-specified",
                               assay_type=assay_type, priors=PRIORS, diagnostics=diag,
                               n_rows=int(len(data["y"])))
    common.write_metadata(out / f"{stem}_run.json", meta)
    return {"summary": summary, "fitted": fitted, "diagnostics": diag, "idata": idata}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("path", type=Path)
    ap.add_argument("--assay", required=True, choices=["coculture_juvenile", "coculture_egg"])
    ap.add_argument("--simulated", action="store_true")
    ap.add_argument("--seed", type=int, default=20261226)
    args = ap.parse_args()
    res = run(args.path, args.assay, args.simulated, args.seed)
    if args.simulated:
        print("SIMULATED DATA - not a result")
    print(res["summary"].round(2).to_string(index=False))
    print(res["fitted"].round(3).to_string(index=False))
    print(res["diagnostics"])


if __name__ == "__main__":
    main()
