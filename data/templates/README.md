# Bioassay count template

`bioassay_counts_template.csv` is the single input format for the dose-response
(S1) and time-course (S2) analyses. One row = one observation unit at one
concentration at one time point. Copy the template, fill it in, and save the
filled file under `data/raw/` (which is never tracked by git).

Counts, not percentages. Do not pre-correct for control mortality: the models
estimate the control response rate as a parameter, so the raw control rows are
needed.

## Columns

| column | type | meaning |
| --- | --- | --- |
| `compound` | text | Test substance, lower case, hyphenated, as in the paper: `phenylacetaldehyde`, `1-octen-3-ol`, `3-octanol`, `3-octanone`, `Z-5-octen-1-ol`, `phenylglyoxal`. For a control row, the carrier or reference used (e.g. `acetone`, `water`, `none`). One spelling per substance across the whole file. |
| `assay_type` | enum | One of `contact`, `fumigant`, `coculture_juvenile`, `coculture_egg`. `contact` and `fumigant` are the pure-compound assays; `coculture_*` are the inverted no-contact plate assays against J2 juveniles or eggs. |
| `concentration_mg_per_L` | number ≥ 0 | Nominal concentration in mg/L. `0` for solvent and blank controls. For co-culture rows, where there is no applied concentration, leave empty. |
| `exposure_h` | number > 0 | Hours from the start of exposure to this count: `24`, `48`, `72`. For a single-endpoint dose-response assay, the one endpoint time. |
| `experiment_id` | text | Which independent repeat of the whole experiment this row belongs to: `exp1`, `exp2`, `exp3`. Different days / different culture batches = different `experiment_id`. This is the unit of between-experiment variation in the model, so it must be right. |
| `unit_id` | text | The well or dish the count came from. **Unique within the whole file**, and the **same across time points** for the same physical well: a well counted at 24, 48 and 72 h gives three rows sharing one `unit_id`. Suggested form `exp1-contact-pa-200-w3` (experiment, assay, compound, concentration, well). |
| `n_responded` | integer ≥ 0 | Number of nematodes scored as responding (dead / immobile by the paper's criterion; unhatched for the egg assay) in this unit at this time. Must be ≤ `n_total`. |
| `n_total` | integer > 0 | Number of nematodes placed in this unit, e.g. `100`. Not the number recovered. If some were lost and the denominator really changed, enter the denominator actually scored and say so in the notes. |
| `is_control` | `TRUE`/`FALSE` | `TRUE` for any row that received no test compound. Control rows are modelled, not discarded. |
| `control_type` | enum or empty | Empty when `is_control` is `FALSE`. Otherwise one of: `solvent` (carrier only, e.g. acetone at the same volume), `blank` (nothing added, or an uninoculated plate), `reference_fungus` (a co-culture control with a non-nematicidal fungus). |

## Rules the loader checks

- The ten column names above, exactly, in this order.
- `n_responded` ≤ `n_total`; both non-negative integers; `n_total` > 0.
- `assay_type` and `control_type` are from the allowed sets.
- `is_control` is `TRUE` exactly when `concentration_mg_per_L` is `0` or empty.
- `control_type` is present on every control row and absent on every other row.
- A given (`unit_id`, `exposure_h`) appears at most once.
- A given `unit_id` carries only one `compound`, `assay_type`,
  `concentration_mg_per_L` and `experiment_id` across its time points.

A file that fails any of these is rejected rather than silently repaired.

## Example rows

```csv
compound,assay_type,concentration_mg_per_L,exposure_h,experiment_id,unit_id,n_responded,n_total,is_control,control_type
phenylacetaldehyde,contact,0,72,exp1,exp1-contact-pa-000-w1,3,100,TRUE,solvent
phenylacetaldehyde,contact,10,72,exp1,exp1-contact-pa-010-w1,21,100,FALSE,
phenylacetaldehyde,contact,20,72,exp1,exp1-contact-pa-020-w1,54,100,FALSE,
none,coculture_juvenile,,24,exp1,exp1-cocult-blank-w1,2,100,TRUE,blank
none,coculture_juvenile,,48,exp1,exp1-cocult-blank-w1,4,100,TRUE,blank
```

The last two rows show one dish counted twice: same `unit_id`, different
`exposure_h`.

## Still to confirm with the team

- Whether `n_total` was fixed at 100 per unit or varied.
- Whether the three independent repeats used separate fungal cultures.
- Which immobility criterion was used, and whether probing was applied.
- For the co-culture assay, whether anything stood in as a `reference_fungus`
  control or only blank plates were used.
