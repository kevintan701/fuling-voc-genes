"""Exploratory re-analysis of Table 1 in Tan et al. (2025).

Eight samples of pinewood-nematode-infested logs were inoculated with
Wolfiporia hoelen and sampled at 0, 20, 40, 60 and 83 days. This script
recomputes the reductions from the published densities, summarises them by day
and draws the decline.

Status: exploratory. It was not part of the pre-specified plan. The trial had
no uninoculated control logs, the eight samples come from two trees, and each
sampling took a different position on the log, so the numbers describe the
decline and do not attribute it.

    .venv/bin/python code/exploratory/tan2025_wood_decline.py     # from the repository root
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

REPO = Path(__file__).resolve().parents[2]
SOURCE = REPO / "data" / "published" / "tan2025_table1.csv"
RESULTS = REPO / "results"
FIGURE = REPO / "docs" / "assets" / "figures" / "tan2025-wood-decline.png"
SEED = 20261226
N_BOOT = 20000
FLOOR = 0.03  # plotting position for "none detected" on the log axis


def load() -> pd.DataFrame:
    tan = pd.read_csv(SOURCE)
    d0 = tan[tan.day == 0].set_index("sample")["density_per_g"]
    tan["reduction_pct"] = (1 - tan["density_per_g"] / tan["sample"].map(d0)) * 100
    tan.loc[tan.day == 0, "reduction_pct"] = np.nan
    return tan


def summarise(tan: pd.DataFrame) -> pd.DataFrame:
    wide = tan.pivot(index="sample", columns="day", values="density_per_g")
    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, len(wide), size=(N_BOOT, len(wide)))  # resample logs
    rows = []
    for day in wide.columns:
        g = tan[tan.day == day]
        row = {"day": int(day), "n": len(g), "n_none_detected": int((g.density_per_g == 0).sum()),
               "mean_density": g.density_per_g.mean(), "median_density": g.density_per_g.median(),
               "max_density": g.density_per_g.max()}
        if day > 0:
            pooled = (1 - wide[day].to_numpy()[idx].sum(1) / wide[0].to_numpy()[idx].sum(1)) * 100
            lo, hi = np.quantile(pooled, [0.025, 0.975])
            row.update({"median_reduction_pct": g.reduction_pct.median(),
                        "min_reduction_pct": g.reduction_pct.min(),
                        "pooled_reduction_pct": (1 - wide[day].sum() / wide[0].sum()) * 100,
                        "pooled_lo95": lo, "pooled_hi95": hi})
        rows.append(row)
    return pd.DataFrame(rows)


def plot(tan: pd.DataFrame, path: Path) -> None:
    wide = tan.pivot(index="sample", columns="day", values="density_per_g")
    days = np.array(wide.columns, dtype=float)
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
    fig, ax = plt.subplots(figsize=(5.4, 4.0), layout="constrained")
    ax.axhspan(FLOOR / 1.6, FLOOR * 1.6, color="0.93", zorder=0, linewidth=0)
    for s in wide.index:
        y = wide.loc[s].to_numpy(float)
        yp = np.where(y > 0, y, FLOOR)
        ax.plot(days, yp, color="0.55", linewidth=0.9, zorder=2)
        ax.plot(days[y > 0], y[y > 0], "o", color="0.45", markersize=4.5, zorder=3, linestyle="none")
        ax.plot(days[y == 0], yp[y == 0], "o", markerfacecolor="white", markeredgecolor="0.45",
                markersize=4.5, zorder=3, linestyle="none")
    ax.plot(days, wide.mean(axis=0).to_numpy(float), "-D", color="#1f6049", linewidth=2.2, markersize=6, zorder=4)
    ax.set_yscale("log")
    ax.set_ylim(FLOOR / 1.6, 600)
    ax.set_yticks([FLOOR, 0.1, 1, 10, 100])
    ax.set_yticklabels(["0", "0.1", "1", "10", "100"])
    ax.minorticks_off()
    ax.set_xticks(days)
    ax.set_xlim(-4, 87)
    ax.set_xlabel(r"Days after inoculation with $\it{W. hoelen}$", fontsize=11)
    ax.set_ylabel("Live nematodes per gram of wood", fontsize=11)
    ax.tick_params(labelsize=9)
    ax.set_title("Nematode density in eight infested log samples\n(Tan et al. 2025, Table 1)",
                 loc="left", fontsize=11)
    handles = [
        Line2D([], [], color="#1f6049", marker="D", linewidth=2.2, markersize=6, label="Mean of the 8 samples"),
        Line2D([], [], color="0.55", marker="o", markerfacecolor="0.45", markeredgecolor="0.45",
               linewidth=0.9, markersize=4.5, label="One log sample"),
        Line2D([], [], color="none", marker="o", markerfacecolor="white", markeredgecolor="0.45",
               markersize=4.5, label="None detected"),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncols=3, fontsize=10)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def main() -> None:
    tan = load()
    summary = summarise(tan)
    RESULTS.mkdir(exist_ok=True)
    summary.to_csv(RESULTS / "tan2025_wood_decline_summary.csv", index=False)
    plot(tan, FIGURE)
    pd.set_option("display.width", 200)
    print("EXPLORATORY - published data, no control group")
    print(summary.round(2).to_string(index=False))
    odd = tan[(tan.reduction_pct - tan.printed_reduction_pct).abs() > 1]
    print("\nReductions that differ from the printed table by more than one point:")
    print(odd[["sample", "day", "density_per_g", "printed_reduction_pct", "reduction_pct"]].round(2).to_string(index=False))
    print("\nfigure:", FIGURE.relative_to(REPO))


if __name__ == "__main__":
    main()
