"""Latitude-band and local-percentile comparisons using equal-weight TCEP events."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .bootstrap import bootstrap_component_trends
from .decomposition import LATITUDE_BANDS, decompose_hemisphere
from .figure_inputs import stats_from

CONFIGURATIONS = {
    "Original bands": LATITUDE_BANDS,
    "Uniform 5° bands": {
        h: tuple((i, i + 5) for i in range(0, 90, 5)) for h in ("NH", "SH")
    },
    "Uniform 10° bands": {
        h: tuple((i, i + 10) for i in range(0, 90, 10)) for h in ("NH", "SH")
    },
}
DOMAINS = [
    ("NH", "NH"),
    ("SH", "SH"),
    ("WP", "NH"),
    ("EP", "NH"),
    ("NA", "NH"),
    ("NI", "NH"),
    ("SI", "SH"),
    ("SP", "SH"),
]
YEARS = np.arange(1980, 2024)


def aggregate_events(events, hemisphere, bands, years=YEARS):
    """Count events and sum event intensities; empty year-band cells retain zero weight."""
    frame = events.loc[events.HEMISPHERE.eq(hemisphere)].copy()
    latitude = np.abs(frame.TC_LAT.to_numpy(float))
    index = np.full(len(frame), -1, dtype=int)
    for k, (low, high) in enumerate(bands):
        inside = (latitude >= low) & (latitude < high)
        if k == len(bands) - 1:
            inside |= latitude == 90
        index[inside] = k
    if (index < 0).any():
        raise ValueError("Unassigned or invalid storm-center latitude")
    frame["BAND"] = index
    grouped = frame.groupby(["YEAR", "BAND"]).TCEP_INTENSITY_MM_3H.agg(["size", "sum"])
    grid = pd.MultiIndex.from_product(
        [years, range(len(bands))], names=["YEAR", "BAND"]
    )
    annual = (
        grouped.reindex(grid, fill_value=0)
        .rename(columns={"size": "N_EVENTS", "sum": "INTENSITY_SUM_MM_3H"})
        .reset_index()
    )
    annual["MEAN_INTENSITY_MM_3H"] = annual.INTENSITY_SUM_MM_3H.div(
        annual.N_EVENTS.replace(0, np.nan)
    )
    annual["RELATIVE_FREQUENCY"] = annual.N_EVENTS / annual.groupby(
        "YEAR"
    ).N_EVENTS.transform("sum")
    annual["HEMISPHERE"] = hemisphere
    annual["BAND_LABEL"] = annual.BAND.map(
        {k: f"{lo:g}-{min(hi, 90):g}" for k, (lo, hi) in enumerate(bands)}
    )
    annual["lower_abs_lat"] = annual.BAND.map(
        {k: lo for k, (lo, _) in enumerate(bands)}
    )
    annual["upper_abs_lat"] = annual.BAND.map(
        {k: min(hi, 90) for k, (_, hi) in enumerate(bands)}
    )
    return annual


def summarize_annual(annual, repetitions=1000, block_length=4, seed=42):
    """Fit aggregate component series and independent bandwise slopes."""
    active = annual.groupby("BAND").N_EVENTS.sum().loc[lambda x: x > 0].index
    components, trends = decompose_hemisphere(annual.loc[annual.BAND.isin(active)])
    intervals, _ = bootstrap_component_trends(
        components, repetitions, block_length, seed
    )
    intervals["COMPONENT"] = intervals.COMPONENT.replace({"ANNUAL_MEAN": "TOTAL"})
    net = trends.merge(intervals, on="COMPONENT", validate="one_to_one")
    net = net.rename(
        columns={
            "THEIL_SEN_MM_3H_PER_DECADE": "slope",
            "MANN_KENDALL_P": "MK_p",
            "CI_LOWER_MM_3H_PER_DECADE": "CI_low",
            "CI_UPPER_MM_3H_PER_DECADE": "CI_high",
        }
    )
    n = annual.pivot(index="YEAR", columns="BAND", values="N_EVENTS").to_numpy(float)
    v = annual.pivot(
        index="YEAR", columns="BAND", values="INTENSITY_SUM_MM_3H"
    ).to_numpy(float)
    if n.shape[0] != len(YEARS):
        raise ValueError("Sensitivity analysis requires the complete 1980–2023 period")
    estimates = stats_from(n, v)
    rows = []
    for k, group in annual.groupby("BAND", sort=True):
        observed = int(group.N_EVENTS.gt(0).sum())
        row = dict(
            band_index=int(k),
            band_label=group.BAND_LABEL.iloc[0],
            lower_abs_lat=group.lower_abs_lat.iloc[0],
            upper_abs_lat=group.upper_abs_lat.iloc[0],
            n_events=int(group.N_EVENTS.sum()),
            years_observed=observed,
            climatological_mean=group.MEAN_INTENSITY_MM_3H.mean(),
            mean_event_share=group.RELATIVE_FREQUENCY.mean(),
        )
        for label, key in [
            ("redistribution", "mig"),
            ("within_band", "inten"),
            ("residual", "resid"),
            ("total", "total"),
        ]:
            value = estimates[key][int(k)]
            row[label] = (
                np.nan
                if observed == 0
                or (label in {"within_band", "residual"} and observed < 3)
                else value
            )
        row["status"] = (
            "empty" if observed == 0 else ("sparse_NE" if observed < 3 else "observed")
        )
        rows.append(row)
    return components, net, pd.DataFrame(rows)
