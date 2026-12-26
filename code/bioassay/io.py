"""Loading and validating bioassay count tables.

One loader for both analyses. Real data live under ``data/raw/``; simulated
data live under ``code/bioassay/simulated/`` and carry ``SIMULATED`` in the file
name. The loader refuses to cross the two, so a simulated table can never be
analysed as if it were real, and the reverse.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

COLUMNS = [
    "compound",
    "assay_type",
    "concentration_mg_per_L",
    "exposure_h",
    "experiment_id",
    "unit_id",
    "n_responded",
    "n_total",
    "is_control",
    "control_type",
]
ASSAY_TYPES = {"contact", "fumigant", "coculture_juvenile", "coculture_egg"}
CONTROL_TYPES = {"solvent", "blank", "reference_fungus"}
SIMULATED_TAG = "SIMULATED"


class DataError(ValueError):
    """The table breaks one of the rules in data/templates/README.md."""


def check_source(path: Path, simulated: bool) -> None:
    """Refuse a simulated file in real mode and a real file in simulated mode."""
    path = Path(path).resolve()
    tagged = SIMULATED_TAG in path.name
    in_sim_dir = "simulated" in path.parts
    in_data_dir = "data" in path.parts
    if simulated:
        if not (tagged and in_sim_dir) or in_data_dir:
            raise DataError(
                f"simulated mode reads only {SIMULATED_TAG}_* files under "
                f"code/bioassay/simulated/, not {path}"
            )
    else:
        if tagged or in_sim_dir:
            raise DataError(f"{path} is simulated data; pass simulated=True to use it")
        if "raw" not in path.parts or not in_data_dir:
            raise DataError(f"real data are read only from data/raw/, not {path}")


def _as_bool(series: pd.Series) -> pd.Series:
    text = series.astype(str).str.strip().str.upper()
    bad = ~text.isin(["TRUE", "FALSE"])
    if bad.any():
        raise DataError(f"is_control must be TRUE or FALSE; rows {list(series.index[bad][:5])}")
    return text.eq("TRUE")


def validate(df: pd.DataFrame) -> pd.DataFrame:
    """Return a cleaned copy, or raise DataError naming the first broken rule."""
    missing = [c for c in COLUMNS if c not in df.columns]
    if missing:
        raise DataError(f"missing columns: {missing}")
    df = df[COLUMNS].copy()
    df["is_control"] = _as_bool(df["is_control"])
    for col in ["compound", "assay_type", "experiment_id", "unit_id"]:
        df[col] = df[col].astype(str).str.strip()
    df["control_type"] = df["control_type"].fillna("").astype(str).str.strip()

    bad = sorted(set(df["assay_type"]) - ASSAY_TYPES)
    if bad:
        raise DataError(f"unknown assay_type: {bad}")
    for col in ["n_responded", "n_total", "concentration_mg_per_L", "exposure_h"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    for col in ["n_responded", "n_total"]:
        if df[col].isna().any() or (df[col] % 1 != 0).any():
            raise DataError(f"{col} must be whole counts, not percentages or blanks")
        df[col] = df[col].astype(int)
    if (df["n_total"] <= 0).any():
        raise DataError("n_total must be positive")
    if ((df["n_responded"] < 0) | (df["n_responded"] > df["n_total"])).any():
        raise DataError("n_responded must lie between 0 and n_total")

    ctrl = df["is_control"]
    bad = sorted(set(df.loc[ctrl, "control_type"]) - CONTROL_TYPES)
    if bad:
        raise DataError(f"unknown control_type on control rows: {bad}")
    if (df.loc[~ctrl, "control_type"] != "").any():
        raise DataError("control_type must be empty on treated rows")
    conc = df["concentration_mg_per_L"]
    dose_assay = df["assay_type"].isin(["contact", "fumigant"])
    if (dose_assay & ~ctrl & ~(conc > 0)).any():
        raise DataError("treated rows of contact/fumigant assays need a positive concentration")
    if (dose_assay & ctrl & ~(conc.fillna(0) == 0)).any():
        raise DataError("control rows carry concentration 0")
    if (df["exposure_h"].dropna() <= 0).any():
        raise DataError("exposure_h must be positive where given")
    return df.reset_index(drop=True)


def load_counts(path: str | Path, simulated: bool = False) -> pd.DataFrame:
    """Read one count table and validate it."""
    path = Path(path)
    check_source(path, simulated)
    return validate(pd.read_csv(path, dtype=str, keep_default_na=False, na_values=[""]))


def index_of(values: pd.Series) -> tuple[np.ndarray, list[str]]:
    """Integer codes and their labels, labels sorted for a stable order."""
    labels = sorted(values.unique())
    lookup = {v: i for i, v in enumerate(labels)}
    return values.map(lookup).to_numpy(), labels
