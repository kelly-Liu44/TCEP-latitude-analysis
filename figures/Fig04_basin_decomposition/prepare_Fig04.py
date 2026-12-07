"""Recompute Figure 4 band slopes and intervals from the included annual event sums."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from tcep.figure_inputs import bootstrap_decomp
from tcep.sensitivity import DOMAINS


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--annual-input",
        type=Path,
        default=ROOT / "metadata/revision_inputs/annual_band_sensitivity.csv",
    )
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/figure4")
    args = parser.parse_args()
    data = pd.read_csv(args.annual_input, keep_default_na=False, na_values=[""])
    rows, annuals = [], []
    for domain, hemisphere in DOMAINS[2:]:
        q = data.loc[
            data.percentile.eq(99)
            & data.configuration.eq("Original bands")
            & data.domain.eq(domain)
        ]
        q = q.rename(
            columns={
                "BAND": "band_idx",
                "N_EVENTS": "n_j",
                "INTENSITY_SUM_MM_3H": "vol_j",
            }
        )
        points, series = bootstrap_decomp(q, hemisphere, domain)
        rows.append(points)
        annuals.append(series)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(rows).to_csv(
        args.output_dir / "Fig04_decomposition_by_basin_and_band.csv",
        index=False,
        float_format="%.17g",
    )
    pd.concat(annuals).to_csv(
        args.output_dir / "Fig04_annual_basin_series.csv",
        index=False,
        float_format="%.17g",
    )


if __name__ == "__main__":
    main()
