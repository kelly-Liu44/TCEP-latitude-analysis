"""Verify revision calculations from the included annual sufficient statistics."""

from argparse import ArgumentParser
from pathlib import Path
import importlib.util
import sys
import tempfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from tcep.decomposition import decompose_hemisphere
from tcep.surface import surface_products


def verify(bootstrap=False):
    annual = pd.read_csv(
        ROOT / "metadata/revision_inputs/annual_band_sensitivity.csv",
        keep_default_na=False,
        na_values=[""],
    )
    expected = pd.read_csv(
        ROOT / "metadata/revision_results/net_component_trends.csv",
        keep_default_na=False,
    )
    for (percentile, configuration, domain), group in annual.groupby(
        ["percentile", "configuration", "domain"], sort=False
    ):
        active = group.groupby("BAND").N_EVENTS.sum().loc[lambda x: x > 0].index
        components, trends = decompose_hemisphere(group.loc[group.BAND.isin(active)])
        if components.CLOSURE_ERROR_MM_3H.abs().max() > 1e-10:
            raise AssertionError(
                f"Annual closure: {percentile}/{configuration}/{domain}"
            )
        saved = expected.loc[
            expected.percentile.eq(percentile)
            & expected.configuration.eq(configuration)
            & expected.domain.eq(domain)
        ].set_index("COMPONENT")
        for r in trends.itertuples():
            np.testing.assert_allclose(
                [r.THEIL_SEN_MM_3H_PER_DECADE, r.MANN_KENDALL_P],
                saved.loc[r.COMPONENT, ["slope", "MK_p"]].to_numpy(float),
                rtol=1e-10,
                atol=1e-10,
            )
    source = pd.read_csv(
        ROOT / "metadata/revision_inputs/annual_event_surface_band.csv"
    )
    surface, _, summary, _ = surface_products(source, repetitions=1)
    saved = pd.read_csv(
        ROOT / "tables/TableS03_land_ocean/data/TableS03A_surface_components.csv"
    )
    key = ["hemisphere", "surface"]
    np.testing.assert_allclose(
        summary.sort_values(key).select_dtypes("number"),
        saved.sort_values(key).select_dtypes("number"),
        rtol=1e-10,
        atol=1e-10,
    )
    for h in ["NH", "SH"]:
        q = surface.loc[surface.domain.eq(h)].pivot(
            index="year", columns="surface", values="TCP_mean"
        )
        main = pd.read_csv(
            ROOT / "figures/Fig01_global_trends/data/Fig01_annual_series.csv"
        )
        values = main.loc[main.domain.eq(h)].sort_values("year").TCP_mean
        np.testing.assert_allclose(q.sum(axis=1), values, rtol=0, atol=1e-7)
    if bootstrap:
        spec = importlib.util.spec_from_file_location(
            "sensitivity_cli", ROOT / "scripts/07_analyze_sensitivity.py"
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as directory:
            products = module.run(annual, Path(directory))
        key = ["percentile", "configuration", "domain", "COMPONENT"]
        actual = products["net_component_trends.csv"].sort_values(key)
        saved = expected.sort_values(key)
        np.testing.assert_allclose(
            actual[["slope", "MK_p", "CI_low", "CI_high"]],
            saved[["slope", "MK_p", "CI_low", "CI_high"]],
            rtol=1e-10,
            atol=1e-10,
        )
        band_key = ["percentile", "configuration", "domain", "band_index"]
        actual_band = products["bandwise_contributions.csv"].sort_values(band_key)
        saved_band = pd.read_csv(
            ROOT / "metadata/revision_results/bandwise_contributions.csv",
            keep_default_na=False,
            na_values=[""],
        ).sort_values(band_key)
        numeric = [c for c in actual_band if c.endswith(("_ci_low", "_ci_high"))] + [
            "redistribution",
            "within_band",
            "residual",
            "total",
        ]
        np.testing.assert_allclose(
            actual_band[numeric],
            saved_band[numeric],
            rtol=1e-10,
            atol=1e-10,
            equal_nan=True,
        )
    print(
        f"Revision verified: 26 domain/configuration cases, 4 surface cases; bootstrap repeated: {bootstrap}"
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", action="store_true")
    verify(parser.parse_args().bootstrap)
