"""Land and ocean contributions with the same event denominator as the main analysis."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .decomposition import (
    LATITUDE_BANDS,
    decompose_hemisphere,
    mann_kendall_pvalue,
    theil_sen_per_decade,
)
from .figure_inputs import stats_from, sen_line, YEARS
from .bootstrap import moving_block_indices


def event_surface_contributions(events, cell_totals, tolerance=1e-4):
    """Join additive cell statistics to events and verify event intensities and counts.

    cell_totals has SID, TIME, cell_sum, cell_count, land_sum and land_count.
    Both surfaces use cell_count, including events with zero cells on that surface.
    """
    if (
        events.duplicated(["SID", "TIME"]).any()
        or cell_totals.duplicated(["SID", "TIME"]).any()
    ):
        raise ValueError("Storm-time keys must be unique")
    result = events.merge(
        cell_totals,
        on=["SID", "TIME"],
        how="outer",
        validate="one_to_one",
        indicator=True,
    )
    if not result._merge.eq("both").all():
        raise ValueError("Event and extreme-cell catalogues do not match")
    if not np.array_equal(result.cell_count, result.N_EXTREME_CELLS):
        raise ValueError("Extreme-cell counts differ from the event catalogue")
    error = np.abs(result.cell_sum / result.cell_count - result.TCEP_INTENSITY_MM_3H)
    if error.max() > tolerance:
        raise ValueError(f"Event intensity mismatch: {error.max():.6g}")
    result["land_contribution"] = result.land_sum / result.cell_count
    result["ocean_contribution"] = (
        result.cell_sum - result.land_sum
    ) / result.cell_count
    result["land_cell_share"] = result.land_count / result.cell_count
    return result.drop(columns="_merge"), float(error.max())


def aggregate_surface_events(events):
    """Return event-weighted hemisphere and year-band surface totals."""
    frame = events.copy()
    frame["band_idx"] = -1
    for h, bands in LATITUDE_BANDS.items():
        mask = frame.HEMISPHERE.eq(h)
        frame.loc[mask, "band_idx"] = np.searchsorted(
            [b[0] for b in bands[1:]], frame.loc[mask, "TC_LAT"].abs(), side="right"
        )
    annual = frame.groupby(["HEMISPHERE", "YEAR"], as_index=False).agg(
        n_events=("SID", "size"),
        event_mean=("TCEP_INTENSITY_MM_3H", "mean"),
        land_contribution=("land_contribution", "mean"),
        ocean_contribution=("ocean_contribution", "mean"),
        land_cell_share=("land_cell_share", "mean"),
    )
    band = frame.groupby(["HEMISPHERE", "YEAR", "band_idx"]).agg(
        n_events=("SID", "size"),
        land_sum=("land_contribution", "sum"),
        ocean_sum=("ocean_contribution", "sum"),
        full_sum=("TCEP_INTENSITY_MM_3H", "sum"),
    )
    index = pd.MultiIndex.from_product(
        [["NH", "SH"], sorted(frame.YEAR.unique()), range(4)], names=band.index.names
    )
    band = band.reindex(index, fill_value=0).reset_index()
    rename = {"HEMISPHERE": "hemisphere", "YEAR": "year"}
    return annual.rename(columns=rename), band.rename(columns=rename)


def surface_products(band_source, repetitions=1000, seed=42, block_length=4):
    """Build Figure S5 and Table S3 from sums of per-event surface contributions."""
    annuals, band_rows, summaries, series = [], [], [], []
    for h in ("NH", "SH"):
        group = band_source.loc[band_source.hemisphere.eq(h)].sort_values(
            ["year", "band_idx"]
        )
        expected = pd.MultiIndex.from_product([YEARS, range(4)])
        actual = pd.MultiIndex.from_frame(group[["year", "band_idx"]])
        if not actual.equals(expected):
            raise ValueError(
                f"{h} requires one row for every 1980–2023 year and Original band"
            )
        n = group.n_events.to_numpy(float).reshape(len(YEARS), 4)
        for surface in ("ocean", "land"):
            v = group[f"{surface}_sum"].to_numpy(float).reshape(n.shape)
            mu = np.divide(v, n, out=np.full_like(v, np.nan), where=n > 0)
            alpha = n / n.sum(axis=1, keepdims=True)
            annual = pd.DataFrame(
                dict(
                    YEAR=group.year,
                    BAND=group.band_idx,
                    HEMISPHERE=h,
                    N_EVENTS=group.n_events,
                    MEAN_INTENSITY_MM_3H=mu.ravel(),
                    RELATIVE_FREQUENCY=alpha.ravel(),
                )
            )
            components, trends = decompose_hemisphere(annual)
            total = components.ANNUAL_MEAN_MM_3H.to_numpy()
            fit, residual = sen_line(total)
            rng = np.random.default_rng(seed)
            draws = np.asarray(
                [
                    sen_line(
                        fit
                        + residual[moving_block_indices(len(YEARS), block_length, rng)]
                    )[0]
                    for _ in range(repetitions)
                ]
            )
            slope = theil_sen_per_decade(total, YEARS)
            p = mann_kendall_pvalue(total)
            annuals.append(
                pd.DataFrame(
                    dict(
                        domain=h,
                        surface=surface,
                        year=YEARS,
                        N_t=n.sum(axis=1),
                        TCP_mean=total,
                        fit=fit,
                        fit_lower=np.quantile(draws, 0.025, axis=0),
                        fit_upper=np.quantile(draws, 0.975, axis=0),
                        trend_per_decade=slope,
                        p_value=p,
                    )
                )
            )
            points = stats_from(n, v)
            for k, (lo, hi) in enumerate(LATITUDE_BANDS[h]):
                band_rows.append(
                    dict(
                        domain=h,
                        surface=surface,
                        band_idx=k,
                        band_label=f"{lo:g}-{min(hi, 90):g}",
                        migration=points["mig"][k],
                        intensity=points["inten"][k],
                        residual=points["resid"][k],
                        total=points["total"][k],
                    )
                )
            values = trends.set_index("COMPONENT").THEIL_SEN_MM_3H_PER_DECADE
            summaries.append(
                dict(
                    hemisphere=h,
                    surface=surface,
                    total=slope,
                    mk_p=p,
                    redistribution=values.REDISTRIBUTION,
                    within_band=values.WITHIN_BAND,
                    interaction=values.INTERACTION,
                )
            )
            components["surface"] = surface
            series.append(components)
    return (
        pd.concat(annuals, ignore_index=True),
        pd.DataFrame(band_rows),
        pd.DataFrame(summaries),
        pd.concat(series, ignore_index=True),
    )
