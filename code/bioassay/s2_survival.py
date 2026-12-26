"""S2 sensitivity analysis: the time course as interval-censored survival data.

The main S2 model treats the counts at 24, 48 and 72 h as separate binomial
observations of the same unit. They are in fact cumulative: an individual that
has responded by 24 h is still counted at 48 h. Here each unit's counts are
turned into the numbers that responded within each interval (and the number
that had not responded by the last count), and those follow a multinomial
distribution whose cell probabilities come from a survival curve:

    H_unit(t) = frailty_unit * exp(r_experiment) * [ rate_g * t + treated * (t / scale_g) ** shape_g ]
    F(t)      = 1 - exp(-H_unit(t))

``rate_g * t`` is a constant background hazard, estimated from the control
groups and shared with the treated units, so the Weibull term is the response
attributable to the treatment. Its median, LT50 = scale * ln(2) ** (1 / shape),
is what is reported, next to the LT50 of the total response.

If this model and the main S2 model give LT50 values that agree within their
intervals, the simpler model's treatment of the dependence is adequate.

    python -m bioassay.s2_survival data/raw/<file>.csv --assay coculture_juvenile
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import common
from .io import index_of, load_counts

PRIORS = {
    "log_background_rate": (float(np.log(-np.log(0.95) / 72.0)), 1.0),  # Normal: about 5 % by 72 h
    "control_group_log_ratio_sd": 0.5,   # Normal, sum to zero over control groups
    "log_scale_h": (float(np.log(48.0)), 1.0),   # Normal
    "shape_lognormal": (float(np.log(2.0)), 0.5),
    "experiment_sd": 0.5,                # HalfNormal
    "unit_sd": 0.5,                      # HalfNormal
}


def prepare(df: pd.DataFrame, assay_type: str) -> dict:
    d = df[df["assay_type"] == assay_type].copy()
    if d.empty:
        raise ValueError(f"no rows for assay_type={assay_type!r}")
    d["group"] = np.where(d["is_control"], d["control_type"] + "_control", d["compound"])
    d["unit_key"] = d["experiment_id"] + "|" + d["unit_id"]
    times = np.sort(d["exposure_h"].unique())
    if len(times) < 2:
        raise ValueError("a time course needs at least two time points")
    counts = d.pivot(index="unit_key", columns="exposure_h", values="n_responded")
    if counts.isna().any().any():
        raise ValueError("every unit must be counted at every time point")
    units = d.drop_duplicates("unit_key").set_index("unit_key").loc[counts.index]
    if d.groupby("unit_key")["n_total"].nunique().max() > 1:
        raise ValueError("n_total must be the same at every time point of a unit")
    cum = counts.to_numpy(int)
    monotone = np.maximum.accumulate(cum, axis=1)   # a later count below an earlier one is a recount
    n_fixed = int((monotone != cum).sum())
    n = units["n_total"].to_numpy(int)
    cells = np.column_stack([np.diff(np.column_stack([np.zeros(len(n), int), monotone]), axis=1),
                             n - monotone[:, -1]])
    g_idx, groups = index_of(units["group"])
    e_idx, experiments = index_of(units["experiment_id"])
    is_ctrl = units["is_control"].to_numpy(bool)
    control_groups = sorted(units.loc[is_ctrl, "group"].unique())
    treated_groups = sorted(units.loc[~is_ctrl, "group"].unique())
    if not control_groups:
        raise ValueError("the survival model needs at least one control group for the background hazard")
    return dict(times=times.astype(float), cells=cells, n=n, g_idx=g_idx, groups=groups,
                e_idx=e_idx, experiments=experiments, units=list(counts.index), is_ctrl=is_ctrl,
                control_groups=control_groups, treated_groups=treated_groups,
                n_counts_made_monotone=n_fixed)


def build_model(data: dict):
    import pymc as pm
    import pytensor.tensor as pt

    groups = data["groups"]
    ctrl_pos = np.array([data["control_groups"].index(g) if g in data["control_groups"] else 0
                         for g in groups])[data["g_idx"]]
    trt_pos = np.array([data["treated_groups"].index(g) if g in data["treated_groups"] else 0
                        for g in groups])[data["g_idx"]]
    treated = (~data["is_ctrl"]).astype(float)
    coords = {"control_group": data["control_groups"], "treated_group": data["treated_groups"],
              "experiment": data["experiments"], "unit": data["units"]}
    t = data["times"]
    with pm.Model(coords=coords) as model:
        log_rate = pm.Normal("log_background_rate", *PRIORS["log_background_rate"])
        if len(data["control_groups"]) > 1:
            delta = pm.ZeroSumNormal("control_group_log_ratio",
                                     sigma=PRIORS["control_group_log_ratio_sd"], dims="control_group")
        else:
            delta = pt.zeros(1)
        log_scale = pm.Normal("log_scale_h", *PRIORS["log_scale_h"], dims="treated_group")
        shape = pm.LogNormal("shape", *PRIORS["shape_lognormal"], dims="treated_group")
        sd_e = pm.HalfNormal("experiment_sd", PRIORS["experiment_sd"])
        sd_u = pm.HalfNormal("unit_sd", PRIORS["unit_sd"])
        z_e = pm.ZeroSumNormal("z_experiment", sigma=1.0, dims="experiment")
        z_u = pm.Normal("z_unit", 0.0, 1.0, dims="unit")

        rate = pt.exp(log_rate + delta[ctrl_pos] * (1.0 - treated))          # per unit
        background = rate[:, None] * t[None, :]
        weibull = (t[None, :] / pt.exp(log_scale[trt_pos])[:, None]) ** shape[trt_pos][:, None]
        hazard = background + treated[:, None] * weibull
        frailty = pt.exp(sd_e * z_e[data["e_idx"]] + sd_u * z_u)
        cdf = 1.0 - pt.exp(-frailty[:, None] * hazard)
        edges = pt.concatenate([pt.zeros((len(data["n"]), 1)), cdf, pt.ones((len(data["n"]), 1))], axis=1)
        p = pt.clip(edges[:, 1:] - edges[:, :-1], 1e-9, 1.0)
        p = p / p.sum(axis=1, keepdims=True)
        pm.Multinomial("cells", n=data["n"], p=p, observed=data["cells"])

        pm.Deterministic("lt50_attributable_h",
                         pt.exp(log_scale) * np.log(2.0) ** (1.0 / shape), dims="treated_group")
    return model


def fit(data: dict, seed: int = 20261226, **sample_kwargs):
    import pymc as pm

    kwargs = {**common.SAMPLE_DEFAULTS, **sample_kwargs}
    with build_model(data):
        idata = pm.sample(random_seed=seed, progressbar=False, **kwargs)
    return idata


def _total_lt50(rate, scale, shape, grid):
    """Time at which background plus treatment hazard reaches ln 2, by interpolation on a grid."""
    hazard = rate[:, None] * grid[None, :] + (grid[None, :] / scale[:, None]) ** shape[:, None]
    reached = hazard >= np.log(2.0)
    first = reached.argmax(axis=1)
    out = grid[first].astype(float)
    out[~reached.any(axis=1)] = np.inf
    return out


def summarise(idata, data: dict) -> pd.DataFrame:
    post = idata.posterior
    rate = np.exp(post["log_background_rate"].values.ravel())
    grid = np.linspace(0.5, 4 * data["times"].max(), 4000)
    rows = []
    for g in data["treated_groups"]:
        attr = post["lt50_attributable_h"].sel(treated_group=g).values.ravel()
        scale = np.exp(post["log_scale_h"].sel(treated_group=g).values.ravel())
        shape = post["shape"].sel(treated_group=g).values.ravel()
        total = _total_lt50(rate, scale, shape, grid)
        a_mid, a_lo, a_hi = common.interval(attr)
        t_mid, t_lo, t_hi = common.interval(total)
        s_mid, s_lo, s_hi = common.interval(shape)
        rows.append({"group": g,
                     "lt50_attributable_h_median": a_mid, "lt50_attributable_h_lo95": a_lo,
                     "lt50_attributable_h_hi95": a_hi,
                     "lt50_total_h_median": t_mid, "lt50_total_h_lo95": t_lo, "lt50_total_h_hi95": t_hi,
                     "weibull_shape_median": s_mid, "weibull_shape_lo95": s_lo, "weibull_shape_hi95": s_hi})
    out = pd.DataFrame(rows)
    b_mid, b_lo, b_hi = common.interval(1.0 - np.exp(-rate * data["times"].max()))
    out["background_response_at_last_time_median"] = b_mid
    out["background_response_at_last_time_lo95"] = b_lo
    out["background_response_at_last_time_hi95"] = b_hi
    return out


def run(path: Path, assay_type: str, simulated: bool, seed: int = 20261226, **sample_kwargs) -> dict:
    df = load_counts(path, simulated=simulated)
    data = prepare(df, assay_type)
    idata = fit(data, seed=seed, **sample_kwargs)
    out = common.output_dir(simulated)
    stem = f"{common.prefix(simulated)}s2_{assay_type}_survival"
    summary = summarise(idata, data)
    summary.to_csv(out / f"{stem}_lt50.csv", index=False)
    diag = common.diagnostics(idata, ["log_background_rate", "log_scale_h", "shape",
                                      "experiment_sd", "unit_sd"])
    meta = common.run_metadata("S2 interval-censored survival (sensitivity)", Path(path), simulated,
                               seed, "pre-specified sensitivity analysis", assay_type=assay_type,
                               priors=PRIORS, diagnostics=diag,
                               n_units=int(len(data["n"])),
                               n_counts_made_monotone=data["n_counts_made_monotone"])
    common.write_metadata(out / f"{stem}_run.json", meta)
    return {"summary": summary, "diagnostics": diag, "idata": idata, "data": data}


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
    print(res["summary"].round(3).T.to_string(header=False))
    print(res["diagnostics"], "| counts made monotone:", res["data"]["n_counts_made_monotone"])


if __name__ == "__main__":
    main()
