"""S1: dose-response model for the contact and fumigant assays.

Model, one assay type at a time (compounds k, experiments e, units i):

    c_e      = expit(mu_c + sd_c * z_e)                     control response, per experiment
    F_i      = expit(slope_k * (log10 dose_i - log10 EC50_k - u_e))   sum_e u_e = 0
    p_i      = c_e + (1 - c_e) * F_i                        treated units
    p_i      = c_e                                          control units
    y_i      ~ BetaBinomial(n_i, p_i * kappa, (1 - p_i) * kappa)

The control response is a parameter fitted together with the curves; nothing is
subtracted from the counts beforehand. The experiment shifts sum to zero, so
EC50_k describes the experiments actually run; the ``ec50_new_experiment``
columns widen the interval by the estimated between-experiment spread. EC50 is therefore the concentration at
which half of the individuals that would not have responded anyway do respond.
``u_e`` lets a whole experiment sit a little left or right; ``kappa`` absorbs
unit-to-unit scatter beyond binomial. Priors are listed in code/README.md.

    python -m bioassay.s1_dose_response data/raw/<file>.csv --assay contact
    python -m bioassay.s1_dose_response bioassay/simulated/SIMULATED_s1_contact.csv --assay contact --simulated
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import common
from .io import index_of, load_counts

PRIORS = {
    "control_logit_mean": (float(np.log(0.05 / 0.95)), 1.0),  # Normal(mean, sd): centred on 5 %
    "control_logit_sd": 0.5,           # HalfNormal
    "log10_ec50_sd": 1.5,              # Normal, centred on the middle of the tested log10 range
    "slope_lognormal": (float(np.log(4.0)), 0.75),
    "experiment_log10_sd": 0.15,       # HalfNormal: experiments typically within ~1.4-fold
    "kappa_lognormal": (float(np.log(50.0)), 1.0),
}


def prepare(df: pd.DataFrame, assay_type: str, exposure_h: float | None = None) -> dict:
    d = df[df["assay_type"] == assay_type].copy()
    if exposure_h is not None:
        d = d[d["exposure_h"] == exposure_h]
    if d.empty:
        raise ValueError(f"no rows for assay_type={assay_type!r}, exposure_h={exposure_h}")
    times = d["exposure_h"].dropna().unique()
    if len(times) > 1:
        raise ValueError(f"several exposure times {sorted(times)}; choose one with exposure_h")
    treated = ~d["is_control"].to_numpy()
    if not treated.any():
        raise ValueError("no treated rows")
    exp_idx, experiments = index_of(d["experiment_id"])
    comp_idx_t, compounds = index_of(d.loc[treated, "compound"])
    comp_idx = np.zeros(len(d), dtype=int)
    comp_idx[treated] = comp_idx_t
    log10_dose = np.zeros(len(d))
    log10_dose[treated] = np.log10(d.loc[treated, "concentration_mg_per_L"].to_numpy(float))
    return dict(frame=d.reset_index(drop=True), treated=treated, exp_idx=exp_idx,
                experiments=experiments, comp_idx=comp_idx, compounds=compounds,
                log10_dose=log10_dose, y=d["n_responded"].to_numpy(), n=d["n_total"].to_numpy(),
                centre=float(log10_dose[treated].mean()))


def build_model(data: dict, overdispersed: bool = True):
    import pymc as pm

    coords = {"compound": data["compounds"], "experiment": data["experiments"]}
    with pm.Model(coords=coords) as model:
        mu_c = pm.Normal("control_logit_mean", *PRIORS["control_logit_mean"])
        sd_c = pm.HalfNormal("control_logit_sd", PRIORS["control_logit_sd"])
        z_c = pm.Normal("z_control", 0.0, 1.0, dims="experiment")
        c = pm.Deterministic("control_rate", pm.math.invlogit(mu_c + sd_c * z_c), dims="experiment")

        log10_ec50 = pm.Normal("log10_ec50", data["centre"], PRIORS["log10_ec50_sd"], dims="compound")
        slope = pm.LogNormal("slope", *PRIORS["slope_lognormal"], dims="compound")
        sd_e = pm.HalfNormal("experiment_log10_sd", PRIORS["experiment_log10_sd"])
        # Sum-to-zero: EC50_k is the average over the experiments in hand.
        z_e = pm.ZeroSumNormal("z_experiment", sigma=1.0, dims="experiment")
        u = pm.Deterministic("experiment_shift", sd_e * z_e, dims="experiment")

        k, e = data["comp_idx"], data["exp_idx"]
        eta = slope[k] * (data["log10_dose"] - log10_ec50[k] - u[e])
        effect = pm.math.invlogit(eta) * data["treated"].astype(float)
        p = c[e] + (1.0 - c[e]) * effect
        p = pm.math.clip(p, 1e-6, 1 - 1e-6)

        if overdispersed:
            kappa = pm.LogNormal("kappa", *PRIORS["kappa_lognormal"])
            pm.BetaBinomial("y", n=data["n"], alpha=p * kappa, beta=(1.0 - p) * kappa, observed=data["y"])
        else:
            pm.Binomial("y", n=data["n"], p=p, observed=data["y"])

        pm.Deterministic("ec50", 10.0**log10_ec50, dims="compound")
        pm.Deterministic("ec90", 10.0 ** (log10_ec50 + np.log(9.0) / slope), dims="compound")
    return model


def fit(data: dict, seed: int = 20261226, overdispersed: bool = True, **sample_kwargs):
    import pymc as pm

    kwargs = {**common.SAMPLE_DEFAULTS, **sample_kwargs}
    with build_model(data, overdispersed=overdispersed):
        idata = pm.sample(random_seed=seed, progressbar=False, **kwargs)
        pm.sample_posterior_predictive(idata, random_seed=seed, progressbar=False,
                                       extend_inferencedata=True)
    return idata


def summarise(idata, data: dict) -> pd.DataFrame:
    post = idata.posterior
    rows = []
    for name in data["compounds"]:
        row = {"compound": name}
        for var in ["ec50", "ec90", "slope"]:
            mid, lo, hi = common.interval(post[var].sel(compound=name).values)
            row.update({f"{var}_median": mid, f"{var}_lo95": lo, f"{var}_hi95": hi})
        # EC50 expected in a further, not yet run, experiment: adds the
        # between-experiment spread to the uncertainty above.
        l50 = post["log10_ec50"].sel(compound=name).values.ravel()
        sd = post["experiment_log10_sd"].values.ravel()
        new = 10.0 ** (l50 + sd * np.random.default_rng(0).normal(size=l50.size))
        _, lo, hi = common.interval(new)
        row.update({"ec50_new_experiment_lo95": lo, "ec50_new_experiment_hi95": hi})
        rows.append(row)
    return pd.DataFrame(rows)


def potency_ratios(idata, data: dict) -> pd.DataFrame:
    """EC50 of the row compound divided by EC50 of the column compound, all pairs."""
    log_ec50 = idata.posterior["log10_ec50"]
    rows = []
    for a in data["compounds"]:
        for b in data["compounds"]:
            if a == b:
                continue
            diff = (log_ec50.sel(compound=a) - log_ec50.sel(compound=b)).values
            mid, lo, hi = common.interval(10.0**diff)
            rows.append({"numerator": a, "denominator": b, "ec50_ratio_median": mid,
                         "ec50_ratio_lo95": lo, "ec50_ratio_hi95": hi,
                         "prob_ratio_gt_1": float((diff > 0).mean())})
    return pd.DataFrame(rows)


def posterior_predictive_check(idata, data: dict) -> dict:
    """Share of units whose observed count falls inside the 95 % predictive interval."""
    yrep = idata.posterior_predictive["y"].values.reshape(-1, len(data["y"]))
    lo, hi = np.quantile(yrep, [0.025, 0.975], axis=0)
    inside = (data["y"] >= lo) & (data["y"] <= hi)
    return {"coverage_95": float(inside.mean()), "n_units": int(len(inside))}


def plot(idata, data: dict, path: Path, simulated: bool, title: str) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    post = idata.posterior
    c = post["control_rate"].mean("experiment").values.ravel()
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    d = data["frame"]
    treated = data["treated"]
    grid = np.linspace(data["log10_dose"][treated].min() - 0.3, data["log10_dose"][treated].max() + 0.3, 120)
    for i, name in enumerate(data["compounds"]):
        colour = f"C{i}"
        l50 = post["log10_ec50"].sel(compound=name).values.ravel()[:, None]
        sl = post["slope"].sel(compound=name).values.ravel()[:, None]
        curve = c[:, None] + (1 - c[:, None]) / (1 + np.exp(-sl * (grid[None, :] - l50)))
        lo, mid, hi = np.quantile(curve, [0.025, 0.5, 0.975], axis=0)
        ax.fill_between(10**grid, lo, hi, color=colour, alpha=0.18, linewidth=0)
        ax.plot(10**grid, mid, color=colour, label=name)
        m = treated & (d["compound"] == name).to_numpy()
        ax.scatter(d.loc[m, "concentration_mg_per_L"], d.loc[m, "n_responded"] / d.loc[m, "n_total"],
                   s=14, color=colour, alpha=0.6, edgecolor="none")
    ax.set_xscale("log")
    ax.set_xlabel("Concentration (mg/L)")
    ax.set_ylabel("Proportion responding")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title(("SIMULATED DATA: " if simulated else "") + title)
    ax.legend(frameon=False, fontsize=8)
    if simulated:
        common.stamp_simulated(fig)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def run(path: Path, assay_type: str, simulated: bool, exposure_h: float | None = None,
        seed: int = 20261226, **sample_kwargs) -> dict:
    df = load_counts(path, simulated=simulated)
    data = prepare(df, assay_type, exposure_h)
    idata = fit(data, seed=seed, **sample_kwargs)
    out = common.output_dir(simulated)
    stem = f"{common.prefix(simulated)}s1_{assay_type}"
    summary = summarise(idata, data)
    ratios = potency_ratios(idata, data)
    summary.to_csv(out / f"{stem}_ec50.csv", index=False)
    ratios.to_csv(out / f"{stem}_potency_ratios.csv", index=False)
    plot(idata, data, out / f"{stem}_curves.png", simulated, f"dose-response, {assay_type}")
    diag = common.diagnostics(idata, ["log10_ec50", "slope", "control_logit_mean", "experiment_log10_sd"])
    ppc = posterior_predictive_check(idata, data)
    meta = common.run_metadata("S1 dose-response", Path(path), simulated, seed, "pre-specified",
                               assay_type=assay_type, priors=PRIORS, diagnostics=diag,
                               posterior_predictive=ppc, n_rows=int(len(data["y"])))
    common.write_metadata(out / f"{stem}_run.json", meta)
    return {"summary": summary, "ratios": ratios, "diagnostics": diag, "ppc": ppc, "idata": idata}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("path", type=Path)
    ap.add_argument("--assay", required=True, choices=["contact", "fumigant"])
    ap.add_argument("--exposure-h", type=float, default=None)
    ap.add_argument("--simulated", action="store_true")
    ap.add_argument("--seed", type=int, default=20261226)
    args = ap.parse_args()
    res = run(args.path, args.assay, args.simulated, args.exposure_h, args.seed)
    if args.simulated:
        print("SIMULATED DATA - not a result")
    print(res["summary"].round(3).to_string(index=False))
    print(res["diagnostics"], res["ppc"])


if __name__ == "__main__":
    main()
