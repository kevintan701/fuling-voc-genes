# Decline of nematode density in inoculated logs (Tan et al. 2025, Table 1)

**Status: exploratory.** A re-analysis of a published table, outside the
pre-specified plan. Reproduce with
`.venv/bin/python code/exploratory/tan2025_wood_decline.py`.

Source: Tan Z-M et al. (2025), *Hunan Forestry Science & Technology* 52(1):
91-95, Table 1. Eight samples of pinewood-nematode-infested logs, inoculated
with *Wolfiporia hoelen* strain Xiangjing-28, sampled at 0, 20, 40, 60 and 83
days. Densities are live nematodes per gram of wood.

| Day | Samples with none detected | Mean density | Median reduction | Pooled reduction (95% interval) |
| --- | --- | --- | --- | --- |
| 0 | 0 of 8 | 60.92 | | |
| 20 | 4 of 8 | 1.29 | 99.5% | 97.9% (89.2 to 99.1) |
| 40 | 1 of 8 | 1.83 | 91.3% | 97.0% (76.8 to 98.2) |
| 60 | 5 of 8 | 0.17 | 100% | 99.7% (97.3 to 99.9) |
| 83 | 5 of 8 | 0.07 | 100% | 99.9% (99.4 to 100.0) |

Pooled reduction is one minus the ratio of summed densities; its interval is a
percentile bootstrap over the eight samples (20,000 resamples, seed 20261226).

## What the table shows

- Most of the decline had happened by the first sampling at 20 days.
- The pooled figures are dominated by two samples: they held 91% of the total
  initial density.
- Five of the eight samples rose between day 20 and day 40, and only one sample
  read zero at day 40 against four at day 20. A zero at one sampling is
  therefore not evidence that a log was free of nematodes; the authors
  attribute the fluctuation to sampling a different position each time.
- In the four samples still detectable at day 20, the decline over the first 20
  days corresponds to an apparent half-life of 3.0 to 8.0 days, if the decline
  were exponential.

## Limits

- The trial had no uninoculated control logs, so the decline cannot be divided
  between the fungus and natural die-off in cut wood.
- The eight samples came from two trees and are not independent, so the
  bootstrap interval is narrower than the real uncertainty.
- Two printed reductions in Table 1 (samples 3 and 5 at day 40: 0.59 and 0.08)
  do not match the densities, which give 59.3% and 8.2%. All figures here are
  recomputed from the densities.
