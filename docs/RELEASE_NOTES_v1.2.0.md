# Version 1.2.0

This version adds the analyses used to check the revised TCEP results and
replaces the former grid-cell-weighted land–ocean summaries with an
equal-event partition of the main hemispheric intensity series.

- Recalculate the decomposition under Original bands, Uniform 5° bands and
  Uniform 10° bands for both hemispheres and six basins; reproduce Figures
  S6–S8 from full-precision inputs.
- Reselect and compare P95/P99 events, with configurable threshold-field
  names and histogram quantiles; reproduce Tables S4–S6.
- Sum land and ocean rainfall within each event using the event's full
  extreme-cell count as denominator, then average events equally. Update
  Figure S5, Table S3 and release checks to this definition.
- Add Figure 4 input regeneration from annual event counts and intensity
  sums, and use consistent Redistribution / Within-band intensity / Residual
  labels. Preserve all original Figure 4 estimates and interval endpoints.
- Include annual sufficient statistics, expected results, source hashes,
  archive provenance, plotting exports and reproduction instructions.
- Report the six-basin-total Benjamini–Hochberg adjustment separately from
  decomposition-component intervals.

Validation covered 255,771 P99 events and 110,525,522 P99 extreme-cell
records, plus 273,979 P95 events and 406,219,903 P95 extreme-cell records.
Both threshold fields use identical wet-sample counts at 6,480,000 grid
cells, and P95 does not exceed P99 anywhere. Aggregate and bandwise trend
estimates and bootstrap intervals reproduce the archived calculations.

The 24 scientific tests and 92 release checks passed locally. Raw MSWEP
fields and full TCPF/event/cell catalogues are not included; data terms are
unchanged. The source-code license remains MIT. See
[REVISION_WORKFLOW.md](REVISION_WORKFLOW.md) for commands and numerical anchors.
