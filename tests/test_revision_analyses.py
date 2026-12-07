"""Check weighting, band boundaries and statistical distinctions used in the revision."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from tcep.sensitivity import CONFIGURATIONS, aggregate_events
from tcep.decomposition import decompose_hemisphere
from tcep.surface import event_surface_contributions, aggregate_surface_events

ROOT = Path(__file__).resolve().parents[1]


def test_surface_partition_uses_the_full_event_denominator():
    events = pd.DataFrame(
        dict(
            SID=["A", "B"],
            TIME=[1, 1],
            YEAR=[2000, 2000],
            HEMISPHERE=["NH", "NH"],
            TC_LAT=[5, 5],
            N_EXTREME_CELLS=[100, 1],
            TCEP_INTENSITY_MM_3H=[10.0, 30.0],
        )
    )
    totals = pd.DataFrame(
        dict(
            SID=["A", "B"],
            TIME=[1, 1],
            cell_count=[100, 1],
            cell_sum=[1000.0, 30.0],
            land_sum=[0.0, 30.0],
            land_count=[0, 1],
        )
    )
    contributions, error = event_surface_contributions(events, totals)
    annual, _ = aggregate_surface_events(contributions)
    assert error == 0
    assert annual.event_mean.iloc[0] == 20
    assert annual.land_contribution.iloc[0] == 15
    assert annual.ocean_contribution.iloc[0] == 5
    assert not np.isclose(annual.land_contribution.iloc[0], 30 / 101)
    with pytest.raises(ValueError, match="catalogues do not match"):
        event_surface_contributions(events, totals.iloc[:1])


def test_alternative_bands_preserve_polar_events_and_total_annual_means():
    events = pd.DataFrame(
        [
            dict(YEAR=y, HEMISPHERE="NH", TC_LAT=lat, TCEP_INTENSITY_MM_3H=p)
            for y in range(1980, 1985)
            for lat, p in [(0.0, 10.0), (5.0, 20.0), (90.0, 30.0)]
        ]
    )
    totals = []
    for definitions in CONFIGURATIONS.values():
        annual = aggregate_events(
            events, "NH", definitions["NH"], np.arange(1980, 1985)
        )
        assert annual.N_EVENTS.sum() == len(events)
        active = annual.groupby("BAND").N_EVENTS.sum().loc[lambda x: x > 0].index
        components, _ = decompose_hemisphere(annual.loc[annual.BAND.isin(active)])
        assert components.CLOSURE_ERROR_MM_3H.abs().max() < 1e-10
        totals.append(components.ANNUAL_MEAN_MM_3H.to_numpy())
    np.testing.assert_allclose(totals, 20)


def test_archived_sensitivity_counts_and_reference_invariance():
    annual = pd.read_csv(
        ROOT / "metadata/revision_inputs/annual_band_sensitivity.csv",
        keep_default_na=False,
    )
    counts = (
        annual.loc[annual.domain.isin(["NH", "SH"])]
        .groupby(["percentile", "configuration"])
        .N_EVENTS.sum()
    )
    assert counts.loc[99].eq(255771).all()
    assert counts.loc[95].eq(273979).all()
    net = pd.read_csv(
        ROOT / "metadata/revision_results/net_component_trends.csv",
        keep_default_na=False,
    )
    for h in ["NH", "SH"]:
        p99 = net.loc[
            net.percentile.eq(99) & net.domain.eq(h) & net.COMPONENT.eq("TOTAL"),
            "slope",
        ]
        assert p99.max() - p99.min() < 1e-10
    redistribution = net.loc[
        net.percentile.eq(99) & net.domain.eq("NH") & net.COMPONENT.eq("REDISTRIBUTION")
    ]
    assert redistribution.slope.gt(0).all()
    assert redistribution.CI_low.gt(0).all()


def test_surface_annual_means_reconstruct_main_event_means():
    annual = pd.read_csv(ROOT / "metadata/revision_inputs/annual_event_surface.csv")
    np.testing.assert_allclose(
        annual.land_contribution + annual.ocean_contribution,
        annual.event_mean,
        atol=1e-10,
    )


def test_north_atlantic_code_is_not_missing():
    annual = pd.read_csv(
        ROOT / "metadata/revision_inputs/annual_band_sensitivity.csv",
        keep_default_na=False,
    )
    assert annual.domain.eq("NA").any()
    assert (
        annual.loc[
            annual.domain.eq("NA") & annual.configuration.eq("Original bands"),
            "N_EVENTS",
        ].sum()
        > 0
    )


def test_p95_and_p99_use_distinct_nearest_ranks(tmp_path, monkeypatch):
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "threshold_cli", ROOT / "scripts/03_compute_pot99_thresholds.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for name, value in {
        "TOTAL_CELLS": 2,
        "ROWS_PER_BLOCK": 2,
        "N_BLOCKS": 1,
        "N_BINS": 2,
        "NLON": 2,
        "BIN_CENTRES": np.array([1.0, 5.0], dtype=np.float32),
    }.items():
        monkeypatch.setattr(module, name, value)
    (tmp_path / "cumulative_blocks").mkdir()
    for filename, values in [
        ("hist_000.bin", np.array([[95, 5], [99, 1]], dtype=np.uint32)),
        ("overflow_000.bin", np.zeros(2, dtype=np.uint32)),
    ]:
        with (tmp_path / "cumulative_blocks" / filename).open("wb") as stream:
            stream.write(np.array([1980], dtype=np.int32).tobytes())
            stream.write(values.tobytes())
    for quantile, expected in [(0.95, [1.0, 1.0]), (0.99, [5.0, 1.0])]:
        output = tmp_path / f"p{quantile}.parquet"
        module.derive_thresholds(tmp_path, None, tmp_path, output, 1980, 1980, quantile)
        table = pd.read_parquet(output)
        np.testing.assert_array_equal(table[f"POT{quantile * 100:g}_MM_3H"], expected)


def test_p95_selection_preserves_its_threshold_name_and_recalculates_event_mean():
    from tcep.events import build_events, select_extreme_cells

    cells = pd.DataFrame(
        dict(
            SID=["A", "A"],
            TIME=pd.to_datetime(["2000-01-01", "2000-01-01"], utc=True),
            BASIN=["WP", "WP"],
            TC_LAT=[10.0, 10.0],
            GRID_LAT=[10.0, 10.0],
            GRID_LON=[150.0, 150.1],
            PRECIP_3H_MM=[10.0, 20.0],
            ROW=[0, 1],
        )
    )
    p95 = np.array([5.0, 5.0])
    p99 = np.array([15.0, 15.0])
    selected = select_extreme_cells(cells, p95, "POT95_MM_3H")
    assert "POT95_MM_3H" in selected and "POT99_MM_3H" not in selected
    assert build_events(cells, p95, "POT95_MM_3H").TCEP_INTENSITY_MM_3H.iloc[0] == 15.0
    assert build_events(cells, p99).TCEP_INTENSITY_MM_3H.iloc[0] == 20.0


def test_basin_multiple_testing_matches_the_six_test_family():
    from tcep.statistics import benjamini_hochberg

    data = pd.read_csv(
        ROOT
        / "figures/Fig03_basin_intensity_trends/data/Fig03_annual_basin_series.csv",
        keep_default_na=False,
    )
    p = data.groupby("domain").p_value.first()
    q = pd.Series(benjamini_hochberg(p), index=p.index)
    assert q.loc[q < 0.05].index.tolist() == ["SI"]
    np.testing.assert_allclose(q.loc[["NI", "WP"]], [0.0841] * 2, atol=5e-5)
