"""Parameter recovery: simulate with known values, fit, check the truth is recovered.

These fits take a minute or two in total. Run only the quick tests with
``pytest -m "not slow"``.
"""

import numpy as np
import pytest

from bioassay import s1_dose_response as s1
from bioassay import s2_time_course as s2
from bioassay import simulate
from bioassay.io import validate

FAST = dict(draws=600, tune=1000, chains=2, cores=1)
TRUE_EC50 = {"compound_A": 20.0, "compound_B": 200.0, "compound_C": 450.0}
TRUE_SLOPE = {"compound_A": 4.0, "compound_B": 3.0, "compound_C": 5.0}


@pytest.fixture(scope="module")
def s1_fit():
    # No experiment-to-experiment shift, so the truth is exactly the simulated EC50.
    df = validate(simulate.simulate_s1(TRUE_EC50, TRUE_SLOPE, control_rate=0.06,
                                       sd_experiment_log10=0.0, seed=11))
    data = s1.prepare(df, "contact")
    return data, s1.fit(data, seed=5, **FAST)


@pytest.mark.slow
def test_s1_sampler_is_healthy(s1_fit):
    data, idata = s1_fit
    diag = s1.common.diagnostics(idata, ["log10_ec50", "slope", "control_logit_mean"])
    assert diag["max_r_hat"] < 1.05
    assert diag["divergences"] <= 5


@pytest.mark.slow
def test_s1_recovers_ec50_slope_and_control_rate(s1_fit):
    data, idata = s1_fit
    table = s1.summarise(idata, data).set_index("compound")
    for name, truth in TRUE_EC50.items():
        row = table.loc[name]
        assert row["ec50_lo95"] < truth < row["ec50_hi95"], (name, row.to_dict())
        assert abs(row["ec50_median"] / truth - 1) < 0.15
        assert row["slope_lo95"] < TRUE_SLOPE[name] < row["slope_hi95"]
    control = float(idata.posterior["control_rate"].mean())
    assert 0.03 < control < 0.10


@pytest.mark.slow
def test_s1_potency_ratio_and_predictive_coverage(s1_fit):
    data, idata = s1_fit
    ratios = s1.potency_ratios(idata, data)
    row = ratios.query("numerator == 'compound_B' and denominator == 'compound_A'").iloc[0]
    assert row["ec50_ratio_lo95"] < 10.0 < row["ec50_ratio_hi95"]
    assert s1.posterior_predictive_check(idata, data)["coverage_95"] > 0.85


@pytest.mark.slow
def test_s2_recovers_lt50():
    df = validate(simulate.simulate_s2(lt50_h=50.0, slope_per_doubling=3.0, sd_experiment=0.0, seed=21))
    data = s2.prepare(df, "coculture_juvenile")
    idata = s2.fit(data, seed=6, **FAST)
    diag = s2.common.diagnostics(idata, ["intercept", "slope"])
    assert diag["max_r_hat"] < 1.05
    assert diag["divergences"] <= 5
    row = s2.summarise(idata, data).set_index("group").loc["treated"]
    assert row["lt50_h_lo95"] < 50.0 < row["lt50_h_hi95"], row.to_dict()
    assert abs(row["lt50_h_median"] - 50.0) < 6.0
    assert not row["extrapolated"]
    assert row["lt50_h_new_experiment_lo95"] <= row["lt50_h_lo95"]
    fitted = s2.fitted_proportions(idata, data)
    assert np.all(np.abs(fitted["fitted_median"] - fitted["observed_pooled"]) < 0.08)


@pytest.mark.slow
def test_s2_survival_recovers_attributable_lt50_and_background():
    from bioassay import s2_survival

    df = validate(simulate.simulate_s2_cumulative(lt50_h=50.0, shape=3.0, background_at_72h=0.05, seed=31))
    data = s2_survival.prepare(df, "coculture_juvenile")
    assert data["n_counts_made_monotone"] == 0
    assert (data["cells"].sum(axis=1) == data["n"]).all()
    idata = s2_survival.fit(data, seed=7, **FAST)
    diag = s2_survival.common.diagnostics(idata, ["log_background_rate", "log_scale_h", "shape"])
    assert diag["max_r_hat"] < 1.05
    assert diag["divergences"] <= 5
    row = s2_survival.summarise(idata, data).iloc[0]
    assert row["lt50_attributable_h_lo95"] < 50.0 < row["lt50_attributable_h_hi95"], row.to_dict()
    assert row["weibull_shape_lo95"] < 3.0 < row["weibull_shape_hi95"]
    assert row["background_response_at_last_time_lo95"] < 0.05 < row["background_response_at_last_time_hi95"]
    assert row["lt50_total_h_median"] <= row["lt50_attributable_h_median"]


def test_s2_survival_makes_recounts_monotone():
    from bioassay import s2_survival

    df = validate(simulate.simulate_s2_cumulative(n_experiments=1, n_units=1, seed=32))
    unit = df["unit_id"].iloc[0]
    rows = df.index[df["unit_id"] == unit]
    df.loc[rows[1], "n_responded"] = df.loc[rows[0], "n_responded"] - 1 if df.loc[rows[0], "n_responded"] > 0 else 0
    df.loc[rows[0], "n_responded"] = max(df.loc[rows[0], "n_responded"], 1)
    data = s2_survival.prepare(df, "coculture_juvenile")
    assert data["n_counts_made_monotone"] >= 1
    assert (data["cells"] >= 0).all() and (data["cells"].sum(axis=1) == data["n"]).all()
