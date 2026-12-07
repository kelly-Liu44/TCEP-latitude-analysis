"""Reproduce event-weighted land/ocean contributions from annual sums or extreme cells."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from tcep.surface import (
    aggregate_surface_events,
    event_surface_contributions,
    surface_products,
)


def stream_surface_catalogue(event_dir, cell_dir, suffix, output_dir):
    """Classify cell locations, using float64 precipitation sums and bounded batches."""
    import pyarrow.parquet as pq
    from global_land_mask import globe

    annuals, bands, checks = [], [], []
    for year in range(1980, 2024):
        events = pd.read_parquet(event_dir / f"tcep_events_{year}_{suffix}.parquet")
        pieces = []
        path = cell_dir / f"tcep_extreme_cells_{year}_{suffix}.parquet"
        for batch in pq.ParquetFile(path).iter_batches(
            batch_size=350000,
            columns=["SID", "TIME", "GRID_LAT", "GRID_LON", "PRECIP_3H_MM"],
        ):
            cells = batch.to_pandas()
            land = globe.is_land(
                cells.GRID_LAT.to_numpy(float),
                (cells.GRID_LON.to_numpy(float) + 180) % 360 - 180,
            )
            cells["cell_sum"] = cells.PRECIP_3H_MM.astype(float)
            cells["cell_count"] = 1
            cells["land_sum"] = cells.cell_sum * land
            cells["land_count"] = land.astype(int)
            pieces.append(
                cells.groupby(["SID", "TIME"])[
                    ["cell_sum", "cell_count", "land_sum", "land_count"]
                ].sum()
            )
        totals = pd.concat(pieces).groupby(level=[0, 1]).sum().reset_index()
        joined, error = event_surface_contributions(events, totals)
        annual, band = aggregate_surface_events(joined)
        annuals.append(annual)
        bands.append(band)
        checks.append(
            dict(
                year=year,
                events=len(joined),
                cells=int(joined.cell_count.sum()),
                max_event_intensity_error=error,
            )
        )
        print(
            f"{year}: {len(joined):,} events, intensity error {error:.3g}", flush=True
        )
    annual = pd.concat(annuals, ignore_index=True)
    band = pd.concat(bands, ignore_index=True)
    annual.to_csv(
        output_dir / "annual_event_surface.csv", index=False, float_format="%.17g"
    )
    band.to_csv(
        output_dir / "annual_event_surface_band.csv", index=False, float_format="%.17g"
    )
    pd.DataFrame(checks).to_csv(output_dir / "catalogue_validation.csv", index=False)
    if (
        np.max(
            np.abs(
                annual.land_contribution + annual.ocean_contribution - annual.event_mean
            )
        )
        > 1e-5
    ):
        raise AssertionError(
            "Surface contributions do not reconstruct annual event means"
        )
    return band


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--annual-input",
        type=Path,
        default=ROOT / "metadata/revision_inputs/annual_event_surface_band.csv",
    )
    parser.add_argument("--events-dir", type=Path)
    parser.add_argument("--cells-dir", type=Path)
    parser.add_argument("--suffix", default="pot99")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/land_ocean")
    parser.add_argument("--repetitions", type=int, default=1000)
    parser.add_argument("--block-years", type=int, default=4)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if bool(args.events_dir) != bool(args.cells_dir):
        parser.error("Supply both event and extreme-cell directories")
    bands = (
        stream_surface_catalogue(
            args.events_dir, args.cells_dir, args.suffix, args.output_dir
        )
        if args.events_dir
        else pd.read_csv(args.annual_input)
    )
    annual, contributions, table, components = surface_products(
        bands, args.repetitions, args.seed, args.block_years
    )
    for name, frame in [
        ("FigS05_annual_land_ocean.csv", annual),
        ("FigS05_land_ocean_decomposition.csv", contributions),
        ("TableS03A_surface_components.csv", table),
        ("TableS03_annual_component_series.csv", components),
    ]:
        frame.to_csv(args.output_dir / name, index=False, float_format="%.17g")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
