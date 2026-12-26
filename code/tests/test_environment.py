"""Smoke test: the analysis environment is present and can fit a binomial model.

Deliberately tiny -- a few hundred draws on eight rows of made-up numbers. It
checks that PyMC, Bambi and ArviZ are installed and talk to each other, not that
any scientific result is right.
"""

import numpy as np
import pandas as pd
import pytest


def test_core_packages_import():
    import arviz  # noqa: F401
    import bambi  # noqa: F401
    import pymc  # noqa: F401
    import statsmodels.api  # noqa: F401


def test_pymc_samples_a_binomial_model():
    import arviz as az
    import pymc as pm

    # Fixed counts, not drawn: a smoke test should not fail on a bad seed.
    n_total = np.full(8, 50)
    n_responded = np.array([15, 14, 16, 15, 17, 13, 15, 15])
    observed_p = n_responded.sum() / n_total.sum()

    with pm.Model():
        p = pm.Beta("p", alpha=1.0, beta=1.0)
        pm.Binomial("obs", n=n_total, p=p, observed=n_responded)
        idata = pm.sample(
            draws=300,
            tune=300,
            chains=2,
            cores=1,
            progressbar=False,
            random_seed=1,
        )

    summary = az.summary(idata, var_names=["p"])
    assert float(summary.loc["p", "r_hat"]) < 1.05
    # arviz >= 1.0 spells this `prob`, not `hdi_prob`.
    low, high = az.hdi(idata, prob=0.95)["p"].values
    assert low < observed_p < high
    assert abs(float(idata.posterior["p"].mean()) - observed_p) < 0.02


def test_bambi_fits_a_binomial_glm():
    bmb = pytest.importorskip("bambi")

    rng = np.random.default_rng(7)
    log_dose = np.repeat(np.log10([10.0, 50.0, 100.0, 500.0]), 3)
    p = 1.0 / (1.0 + np.exp(-(-4.0 + 2.0 * log_dose)))
    n_total = np.full(log_dose.size, 40)
    df = pd.DataFrame(
        {
            "log_dose": log_dose,
            "n_responded": rng.binomial(n_total, p),
            "n_total": n_total,
        }
    )

    model = bmb.Model(
        "p(n_responded, n_total) ~ log_dose", df, family="binomial"
    )
    idata = model.fit(
        draws=300, tune=300, chains=2, cores=1, progressbar=False, random_seed=2
    )
    assert "log_dose" in idata.posterior
    assert float(idata.posterior["log_dose"].mean()) > 0.0
