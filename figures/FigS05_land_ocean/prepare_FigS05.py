"""Rebuild Figure S5 inputs from event-weighted annual surface-band sums."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from tcep.surface import surface_products


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=ROOT / "metadata/revision_inputs/annual_event_surface_band.csv",
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path(__file__).resolve().parent / "data"
    )
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    annual, bands, summary, components = surface_products(pd.read_csv(args.input))
    for name, frame in [
        ("FigS05_annual_land_ocean.csv", annual),
        ("FigS05_land_ocean_decomposition.csv", bands),
        ("TableS03A_surface_components.csv", summary),
        ("TableS03_annual_component_series.csv", components),
    ]:
        frame.to_csv(args.output_dir / name, index=False, float_format="%.17g")


if __name__ == "__main__":
    main()
