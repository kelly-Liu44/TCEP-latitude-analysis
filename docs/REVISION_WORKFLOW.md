# Revision analysis workflow (version 1.2.0)

The revised analyses retain the original TC-associated extreme-precipitation
identification, storm–three-hour event definition and 1980–2023 period.
The land–ocean analysis now uses the same equal-event weights as the main analysis.
All commands below run from the repository root in the environment described in
the README. Outputs under `results/` are ignored by Git.

## Recompute the compact analysis inputs

```bash
python scripts/07_analyze_sensitivity.py --output-dir results/sensitivity
python scripts/08_analyze_land_ocean.py --output-dir results/land_ocean
python figures/Fig04_basin_decomposition/prepare_Fig04.py --output-dir results/figure4
python scripts/09_build_sensitivity_tables.py --input-dir results/sensitivity --output-dir results/tables
python scripts/verify_revision.py --bootstrap
```

`07` recalculates 26 domain/configuration cases: three P99 partitions in each of
two hemispheres and six basins, plus P95 with Original bands in both hemispheres.
It estimates 95% intervals from 1,000 residual moving-block bootstrap replicates,
four-year blocks and seed 42. Original-band hemisphere results also include the
count/intensity-sum bootstrap used for bandwise trends. The two procedures are
preserved because they estimate uncertainty for different quantities.

The included annual inputs are sufficient for these decompositions. They are not
a substitute for the event or extreme-cell catalogues when changing event
selection, land masks or precipitation attribution. Full-precision expected
results and source hashes are retained under `metadata/`.

## Render the revised figures

```bash
python figures/Fig04_basin_decomposition/plot_Fig04.py --data-dir results/figure4 --output-dir results/rendered/Fig04 --formats png pdf svg tif
python figures/FigS05_land_ocean/plot_FigS05.py --data-dir results/land_ocean --output-dir results/rendered/FigS05 --formats png pdf svg tif
python figures/FigS06_latitude_sensitivity/plot_FigS06.py --data-dir results/sensitivity --output-dir results/rendered/FigS06 --formats png pdf svg tif
python figures/FigS07_basin_sensitivity/plot_FigS07.py --data-dir results/sensitivity --output-dir results/rendered/FigS07 --formats png pdf svg tif
python figures/FigS08_bandwise_sensitivity/plot_FigS08.py --data-dir results/sensitivity --output-dir results/rendered/FigS08 --formats png pdf svg tif
```

`figures/run_all_figures.py` also renders these figures from their included CSVs.
Figure 4 retains the six-basin panel order and muted red/blue palette used in
the manuscript. Labels are Redistribution, Within-band intensity and Residual.
The no-event North Indian outer band is displayed as unavailable. Figure S6
shows net points only; S7 includes all basin intervals without truncation; S8
shows bandwise redistribution, within-band intensity and residuals.
Tables S4–S6 use P99/P95 rows; each Table S6 band cell lists
redistribution / within-band intensity / residual, as in Table S1.
The same table command also produces the unnumbered
`tables/latitude_band_sensitivity/latitude_band_sensitivity.md` with the
three latitude-band configurations in the format of Table S1. It does not
assign a new supplementary table number.

## Start from the event catalogues

```bash
python scripts/07_analyze_sensitivity.py --events99-dir /path/to/events_pot99 --events95-dir /path/to/events_pot95 --output-dir results/from_events
python scripts/08_analyze_land_ocean.py --events-dir /path/to/events_pot99 --cells-dir /path/to/extreme_cells_pot99 --output-dir results/from_cells
```

The P99 and P95 directories contain `tcep_events_YYYY_pot99.parquet` and
`tcep_events_YYYY_pot95.parquet`, respectively. The surface calculation streams
`tcep_extreme_cells_YYYY_pot99.parquet`, classifies each grid location, and checks
event keys, cell counts and reconstructed intensities before aggregation.
Land and ocean use the total event cell count as denominator. An ocean-only
event contributes zero to land while retaining its normal event weight.
The resulting land and ocean annual means therefore sum to the original
hemispheric event mean; their separately estimated Theil–Sen slopes need not.

For the raw workflow, `05_prepare_figure_inputs.py --sections surface` now calls
this event-weighted calculation. The former grid-cell-weighted S5 input is
removed to prevent accidental reuse. `06_build_supplementary_tables.py` rebuilds
S1–S3; `--surface-annual-input` can point to independently generated annual sums.

## Reselect P95 events from TCPF cells

Use the original 1980–2023 wet-period sample; non-TC periods remain included.
The threshold calculation retains the production histogram binning, nearest-rank
selection and exact refinement above the histogram ceiling. Only the quantile
changes. A completed cumulative histogram may be reused with `--derive-only`.

```bash
python scripts/03_compute_pot99_thresholds.py --source-dir /path/to/MSWEP --override-dir /path/to/overrides --work-dir /path/to/histograms_1980_2023 --output /path/to/pot95_thresholds.parquet --quantile .95 --derive-only
python scripts/03_build_tcep_events.py --tcpf /path/to/tc_gridded_1980.parquet --thresholds /path/to/pot95_thresholds.parquet --threshold-column POT95_MM_3H --output /path/to/events_pot95/tcep_events_1980_pot95.parquet --cells-output /path/to/extreme_cells_pot95/tcep_extreme_cells_1980_pot95.parquet
python scripts/03b_audit_tcep_output.py --events /path/to/events_pot95/tcep_events_1980_pot95.parquet --cells /path/to/extreme_cells_pot95/tcep_extreme_cells_1980_pot95.parquet --threshold-column POT95_MM_3H --year 1980 --report results/p95_event_audit.csv
```

Repeat event selection and validation for 1981–2023. Do not relabel P99 event
intensities as P95 results: both events and selected-cell means must be rebuilt.
Raw MSWEP, TCPF and full event/cell archives are obtained or constructed by the
user and are not redistributed here. Existing data-license restrictions apply.

## Numerical anchors

Trend units are mm (3 h)⁻¹ decade⁻¹.

| Quantity | Value |
|---|---:|
| P99 events (NH / SH) | 173,966 / 81,805 |
| P95 events (NH / SH) | 187,448 / 86,531 |
| NH redistribution, Original bands | +0.0487653241493 |
| NH redistribution, Uniform 5° bands | +0.0651 (rounded) |
| NH redistribution, Uniform 10° bands | +0.0494 (rounded) |
| NH P95 redistribution, Original bands | +0.0363094435323 |
| NH ocean total contribution | +0.200727758926 (MK p = 0.00933962949) |
| SH land total contribution | +0.237696101419 (MK p = 0.00154676178) |

The NH P99 total trend has MK p = 0.0362909654; its 95% block-bootstrap interval
includes zero. MK tests and bootstrap exclusion of zero are reported separately.
The six-basin-total Benjamini–Hochberg adjustment is stored in
`metadata/revision_results/basin_multiple_comparisons.csv`; only SI is below .05.
It is not an adjustment of the decomposition-component confidence intervals.

## Verification scope

`verify_revision.py` recomputes exact annual identities, aggregate slopes and
surface contributions. `--bootstrap` also repeats net intervals and the four
Original-band hemisphere band-interval calculations. `verify_release.py` checks
source hashes and original numerical anchors plus the revised analyses.
`pytest` includes a mixed-surface example that detects grid-cell weighting,
band-boundary/polar-event checks, a P95/P99 nearest-rank test and the six-basin
multiple-testing family. Verification does not download raw data.

The included surface sums preserve the calculations used for the revision.
Float64 rescanning of the extreme cells removes rounding in the archived
float32 surface subtotals; corresponding annual means agree within 1e-7 mm per
3 h. This rounding difference does not affect displayed trends or test decisions.
