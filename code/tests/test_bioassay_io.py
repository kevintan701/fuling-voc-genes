"""The loader's guards: simulated and real data cannot be mixed, bad tables are refused."""

from pathlib import Path

import pandas as pd
import pytest

from bioassay import simulate
from bioassay.io import DataError, check_source, load_counts, validate


def test_real_mode_refuses_simulated_file(tmp_path):
    with pytest.raises(DataError):
        check_source(Path("code/bioassay/simulated/SIMULATED_s1_contact.csv"), simulated=False)
    with pytest.raises(DataError):
        check_source(Path("data/raw/SIMULATED_anything.csv"), simulated=False)


def test_simulated_mode_refuses_data_directory():
    with pytest.raises(DataError):
        check_source(Path("data/raw/counts.csv"), simulated=True)
    with pytest.raises(DataError):
        check_source(Path("data/raw/simulated/SIMULATED_counts.csv"), simulated=True)


def test_real_mode_reads_only_data_raw():
    with pytest.raises(DataError):
        check_source(Path("somewhere/else/counts.csv"), simulated=False)
    check_source(Path("data/raw/counts.csv"), simulated=False)


def test_simulated_tables_pass_validation():
    s1 = validate(simulate.simulate_s1(simulate.DEMO_EC50, simulate.DEMO_SLOPE))
    s2 = validate(simulate.simulate_s2())
    assert s1["is_control"].dtype == bool and s2["is_control"].any()


@pytest.mark.parametrize(
    "column, value",
    [("n_responded", "12.5"), ("n_responded", "101"), ("n_total", "0"),
     ("assay_type", "spray"), ("is_control", "yes"), ("concentration_mg_per_L", "0")],
)
def test_bad_values_are_refused(column, value):
    df = simulate.simulate_s1({"a": 10.0}, {"a": 4.0}, n_experiments=1, n_units=1).astype(str)
    row = df.index[df["is_control"] == "FALSE"][0]
    df.loc[row, column] = value
    with pytest.raises(DataError):
        validate(df)


def test_percentages_are_refused():
    df = simulate.simulate_s1({"a": 10.0}, {"a": 4.0}, n_experiments=1, n_units=1).astype(str)
    df["n_responded"] = "0.45"
    with pytest.raises(DataError):
        validate(df)
