"""Build threshold-comparison Tables S4–S6 from full-precision sensitivity results."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from importlib import import_module

table_format = import_module("06_build_supplementary_tables")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir", type=Path, default=ROOT / "metadata/revision_results"
    )
    parser.add_argument("--output-dir", type=Path, default=ROOT / "tables")
    args = parser.parse_args()
    bands = pd.read_csv(
        args.input_dir / "bandwise_contributions.csv",
        keep_default_na=False,
        na_values=[""],
    )
    net = pd.read_csv(
        args.input_dir / "net_component_trends.csv",
        keep_default_na=False,
        na_values=[""],
    )
    latitude = bands.loc[
        bands.percentile.eq(99) & bands.domain.isin(["NH", "SH"])
    ].copy()
    latitude_folder = args.output_dir / "latitude_band_sensitivity"
    (latitude_folder / "data").mkdir(parents=True, exist_ok=True)
    latitude.to_csv(
        latitude_folder / "data/latitude_band_contributions.csv",
        index=False,
        float_format="%.17g",
    )
    text = ["# Latitude-band contributions under three band definitions", ""]
    for config in ["Original bands", "Uniform 5° bands", "Uniform 10° bands"]:
        subset = latitude.loc[latitude.configuration.eq(config)]
        north = subset.loc[subset.domain.eq("NH")].sort_values("band_index")
        south = subset.loc[subset.domain.eq("SH")].sort_values("band_index")
        columns = [
            "Hemisphere",
            *[
                f"{a.lower_abs_lat:g}–{a.upper_abs_lat:g}°N ({b.lower_abs_lat:g}–{b.upper_abs_lat:g}°S)"
                for a, b in zip(north.itertuples(), south.itertuples())
            ],
        ]
        rows = []
        for h in ["NH", "SH"]:
            cells = []
            for row in (
                subset.loc[subset.domain.eq(h)].sort_values("band_index").itertuples()
            ):
                if row.n_events == 0:
                    cells.append("—")
                else:
                    cells.append(
                        " / ".join(
                            table_format.number(getattr(row, component))
                            if pd.notna(getattr(row, component))
                            else "NE"
                            for component in [
                                "redistribution",
                                "within_band",
                                "residual",
                            ]
                        )
                    )
            rows.append([h, *cells])
        text += [f"## {config}", "", table_format.mdtable(columns, rows), ""]
    text.append(
        "Units: mm (3 h)⁻¹ decade⁻¹. Cells list redistribution / within-band intensity / residual. These are point estimates without significance marks. A dash denotes no events; NE denotes an unavailable estimate from fewer than three observed years. Full-precision CSVs retain counts and sampling status."
    )
    (latitude_folder / "latitude_band_sensitivity.md").write_text(
        "\n".join(text) + "\n", encoding="utf-8"
    )
    select = bands.configuration.eq("Original bands") & bands.domain.isin(["NH", "SH"])
    bands = bands.loc[select].copy()
    net = net.loc[
        net.configuration.eq("Original bands") & net.domain.isin(["NH", "SH"])
    ].copy()
    targets = [
        args.output_dir / name
        for name in [
            "TableS04_threshold_climatology",
            "TableS05_threshold_hemisphere",
            "TableS06_threshold_bands",
        ]
    ]
    for folder in targets:
        (folder / "data").mkdir(parents=True, exist_ok=True)
    rows4, rows5, rows6 = [], [], []
    for h in ["NH", "SH"]:
        for percentile in [99, 95]:
            b = bands.loc[
                bands.domain.eq(h) & bands.percentile.eq(percentile)
            ].sort_values("band_index")
            n = net.loc[net.domain.eq(h) & net.percentile.eq(percentile)].set_index(
                "COMPONENT"
            )
            rows4.append(
                [h, f"P{percentile}", *[f"{v:.2f}" for v in b.climatological_mean]]
            )
            rows5.append(
                [
                    h,
                    f"P{percentile}",
                    f"{n.loc['TOTAL', 'slope']:.3f} ({n.loc['TOTAL', 'MK_p']:.3f})",
                    f"{n.loc['REDISTRIBUTION', 'slope']:.3f}",
                    f"{n.loc['WITHIN_BAND', 'slope']:.3f}",
                ]
            )
            cells = []
            for row in b.itertuples():
                cell = []
                for component in ["redistribution", "within_band", "residual"]:
                    low, high = (
                        getattr(row, component + "_ci_low", np.nan),
                        getattr(row, component + "_ci_high", np.nan),
                    )
                    star = r"\*" if low > 0 or high < 0 else ""
                    cell.append(table_format.number(getattr(row, component)) + star)
                cells.append(" / ".join(cell))
            rows6.append([h, f"P{percentile}", *cells])
    units = "Units: mm (3 h)⁻¹"
    captions = [
        f"{units}. Values are means of annual latitude-band event-mean intensities during 1980–2023. Both thresholds use all wet three-hour periods, the Original bands and equal event weights. Events are reselected and event intensities recalculated for each threshold.",
        f"{units} decade⁻¹. Total trends are fitted directly to annual hemispheric event means; component slopes are fitted after summing annual band components. Parentheses give unadjusted two-sided Mann–Kendall p values for total trends. Full-precision CSVs also report 95% bootstrap intervals (1,000 replicates; four-year blocks; seed 42); MK and interval exclusion of zero are distinct criteria.",
        f"{units} decade⁻¹. Each cell gives redistribution / within-band intensity / residual. Asterisks indicate 95% bootstrap intervals excluding zero. The residual is total band slope minus redistribution and within-band slopes. Bands outside/inside parentheses refer to NH/SH. Values are rounded to two decimals; CSVs retain full precision.",
    ]
    titles = [
        "Climatological TCEP intensity across the Original bands under different local percentile thresholds",
        "Sensitivity of hemispheric TCEP intensity trends and decomposition contributions to the local percentile threshold",
        "Latitude-band contributions to TCEP intensity trends under P99 and P95",
    ]
    for number, folder, rows, caption, title in zip(
        [4, 5, 6], targets, [rows4, rows5, rows6], captions, titles
    ):
        columns = [
            "Hemisphere",
            "Threshold",
            *(
                ["Total (MK p)", "Redistribution", "Within-band intensity"]
                if number == 5
                else table_format.BAND_COLUMNS
            ),
        ]
        text = (
            f"# Table S{number}. {title}\n\n"
            + table_format.mdtable(columns, rows)
            + "\n\n"
            + caption
            + "\n"
        )
        (folder / f"TableS{number:02d}.md").write_text(text, encoding="utf-8")
        (net if number == 5 else bands).to_csv(
            folder / "data" / f"TableS{number:02d}_full_precision.csv",
            index=False,
            float_format="%.17g",
        )


if __name__ == "__main__":
    main()
