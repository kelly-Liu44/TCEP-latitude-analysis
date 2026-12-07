"""Reproduce latitude-band and P95/P99 comparisons from annual sufficient statistics."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from tcep.sensitivity import CONFIGURATIONS, DOMAINS, aggregate_events, summarize_annual
from tcep import figure_inputs


def read_events(directory, percentile):
    """Load one percentile's 44 annual event files and retain North Atlantic's code."""
    files = [
        directory / f"tcep_events_{y}_pot{percentile}.parquet"
        for y in range(1980, 2024)
    ]
    columns = [
        "SID",
        "TIME",
        "YEAR",
        "HEMISPHERE",
        "TC_LAT",
        "BASIN",
        "TCEP_INTENSITY_MM_3H",
    ]
    frame = pd.concat(
        [pd.read_parquet(p, columns=columns) for p in files], ignore_index=True
    )
    if frame.duplicated(["SID", "TIME"]).any():
        raise ValueError("Duplicate storm-time events")
    frame["BASIN"] = frame.BASIN.replace({"NATL": "NA"})
    return frame


def prepare_annual(events99, events95):
    """Aggregate the same P99 events under three band definitions; P95 uses Original bands."""
    annuals = []
    for percentile, events in [(99, events99), (95, events95)]:
        configs = (
            CONFIGURATIONS
            if percentile == 99
            else {"Original bands": CONFIGURATIONS["Original bands"]}
        )
        for name, definitions in configs.items():
            domains = DOMAINS if percentile == 99 else DOMAINS[:2]
            for domain, h in domains:
                selected = (
                    events
                    if domain in {"NH", "SH"}
                    else events.loc[events.BASIN.eq(domain)]
                )
                table = aggregate_events(selected, h, definitions[h])
                table["domain"], table["configuration"], table["percentile"] = (
                    domain,
                    name,
                    percentile,
                )
                annuals.append(table)
    return pd.concat(annuals, ignore_index=True)


def run(annual, output_dir, repetitions=1000):
    """Recompute aggregate intervals and bandwise point estimates without rounding."""
    output_dir.mkdir(parents=True, exist_ok=True)
    all_net, all_bands, all_series = [], [], []
    for (percentile, configuration, domain), group in annual.groupby(
        ["percentile", "configuration", "domain"], sort=False
    ):
        series, net, bands = summarize_annual(group, repetitions=repetitions)
        if configuration == "Original bands" and domain in {"NH", "SH"}:
            counts = group.rename(
                columns={
                    "BAND": "band_idx",
                    "N_EVENTS": "n_j",
                    "INTENSITY_SUM_MM_3H": "vol_j",
                }
            )
            figure_inputs.B = repetitions
            intervals, _ = figure_inputs.bootstrap_decomp(counts, domain, domain)
            for label, key in [
                ("redistribution", "mig"),
                ("within_band", "int"),
                ("residual", "resid"),
                ("total", "tot"),
            ]:
                for bound in ("low", "high"):
                    bands[f"{label}_ci_{bound}"] = intervals[
                        f"{key}_ci_{bound}"
                    ].to_numpy(float)
        for table in (net, bands, series):
            table["percentile"], table["configuration"], table["domain"] = (
                percentile,
                configuration,
                domain,
            )
        all_net.append(net)
        all_bands.append(bands)
        all_series.append(series)
        print(f"P{percentile}: {configuration}, {domain}", flush=True)
    products = {
        "net_component_trends.csv": pd.concat(all_net, ignore_index=True),
        "bandwise_contributions.csv": pd.concat(all_bands, ignore_index=True),
        "annual_component_series.csv": pd.concat(all_series, ignore_index=True),
    }
    for name, table in products.items():
        table.to_csv(output_dir / name, index=False, float_format="%.17g")
    return products


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--annual-input",
        type=Path,
        default=ROOT / "metadata/revision_inputs/annual_band_sensitivity.csv",
    )
    parser.add_argument("--events99-dir", type=Path)
    parser.add_argument("--events95-dir", type=Path)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/sensitivity")
    parser.add_argument("--repetitions", type=int, default=1000)
    args = parser.parse_args()
    if bool(args.events99_dir) != bool(args.events95_dir):
        parser.error("Supply both event directories, or use the included annual input")
    if args.events99_dir:
        annual = prepare_annual(
            read_events(args.events99_dir, 99), read_events(args.events95_dir, 95)
        )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        annual.to_csv(
            args.output_dir / "annual_band_sensitivity.csv",
            index=False,
            float_format="%.17g",
        )
    else:
        annual = pd.read_csv(args.annual_input, keep_default_na=False, na_values=[""])
    run(annual, args.output_dir, args.repetitions)


if __name__ == "__main__":
    main()
