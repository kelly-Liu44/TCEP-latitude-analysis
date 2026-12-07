"""Plot the three latitude-band comparisons from full-precision source tables."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from publication_style import setup, heading, box, save

CONFIGS = ["Original bands", "Uniform 5° bands", "Uniform 10° bands"]
COMPONENTS = ["REDISTRIBUTION", "WITHIN_BAND", "INTERACTION"]
COLORS = ["#C86A56", "#839FB6", "#858585"]
MARKERS = ["o", "s", "D"]
NAMES = ["Redistribution", "Within-band intensity", "Interaction"]


def net_figure(net, basins=False):
    """Show hemisphere points or basin points with archived bootstrap endpoints."""
    setup(font_size=8)
    domains = ["WP", "EP", "NA", "NI", "SI", "SP"] if basins else ["NH", "SH"]
    titles = (
        [
            "Western Pacific",
            "Eastern Pacific",
            "North Atlantic",
            "North Indian Ocean",
            "South Indian Ocean",
            "South Pacific",
        ]
        if basins
        else ["Northern Hemisphere", "Southern Hemisphere"]
    )
    fig = plt.figure(figsize=(173.57 / 25.4, (145 if basins else 95) / 25.4))
    grid = fig.add_gridspec(
        2 if basins else 1,
        3 if basins else 2,
        left=0.11 if basins else 0.21,
        right=0.985,
        bottom=0.18 if basins else 0.20,
        top=0.93,
        wspace=0.25,
        hspace=0.40,
    )
    selected = net.loc[net.domain.isin(domains)]
    bounds = (
        selected[["CI_low", "CI_high"]].to_numpy(float)
        if basins
        else selected[["slope"]].to_numpy(float)
    )
    low, high = np.nanmin(bounds), np.nanmax(bounds)
    padding = max((high - low) * 0.09, 0.02)
    handles = [
        Line2D([0], [0], color=c, marker=m, lw=0, ms=4, label=n)
        for c, m, n in zip(COLORS, MARKERS, NAMES)
    ]
    for i, (domain, title) in enumerate(zip(domains, titles)):
        ax = fig.add_subplot(grid[i // 3, i % 3] if basins else grid[0, i])
        q = net.loc[net.domain.eq(domain)].set_index(["configuration", "COMPONENT"])
        for component, color, marker, offset in zip(
            COMPONENTS, COLORS, MARKERS, [-0.20, 0, 0.20]
        ):
            rows = q.loc[[(config, component) for config in CONFIGS]]
            y = np.arange(3) + offset
            if basins:
                ax.hlines(y, rows.CI_low, rows.CI_high, color=color, lw=0.85)
                ax.vlines(rows.CI_low, y - 0.055, y + 0.055, color=color, lw=0.85)
                ax.vlines(rows.CI_high, y - 0.055, y + 0.055, color=color, lw=0.85)
            ax.scatter(rows.slope, y, color=color, marker=marker, s=21, zorder=3)
        ax.set_xlim(min(low - padding, -0.01), high + padding)
        ax.set_ylim(2.5, -1.6)
        ax.set_yticks(
            range(3),
            (["Original", "5°", "10°"] if basins else CONFIGS)
            if i % (3 if basins else 2) == 0
            else [],
        )
        ax.axvline(0, color="#707781", lw=0.8, ls=(0, (4, 3)))
        heading(ax, chr(97 + i), title, y=1.015)
        box(ax)
        ax.tick_params(labelsize=7)
        if i == len(domains) - 1:
            ax.legend(
                handles=handles,
                loc="upper right",
                fontsize=6.6,
                borderaxespad=0.3,
                labelspacing=0.3,
            )
    fig.text(
        0.56,
        0.09,
        "Trend contribution to TCEP intensity",
        ha="center",
        fontsize=9,
        fontweight="bold",
    )
    fig.text(0.56, 0.035, "mm (3 h)⁻¹ decade⁻¹", ha="center", fontsize=8)
    return fig


def band_figure(bands):
    """Preserve actual latitude widths and show empty or sparsely sampled bands."""
    setup(font_size=8)
    fig = plt.figure(figsize=(173.57 / 25.4, 205 / 25.4))
    grid = fig.add_gridspec(
        1, 3, left=0.19, right=0.98, bottom=0.13, top=0.955, wspace=0.14
    )
    domains = ["NH", "SH", "WP", "EP", "NA", "NI", "SI", "SP"]
    cmap = LinearSegmentedColormap.from_list(
        "contributions", ["#426C8A", "#839FB6", "#FFFFFF", "#C86A56", "#934B3E"]
    )
    norm = TwoSlopeNorm(vmin=-0.55, vcenter=0, vmax=0.55)
    for i, (key, title) in enumerate(
        zip(["redistribution", "within_band", "residual"], NAMES[:2] + ["Residual"])
    ):
        ax = fig.add_subplot(grid[0, i])
        positions, labels = [], []
        for d, domain in enumerate(domains):
            top = d * 3.55
            for j, config in enumerate(CONFIGS):
                y = top + j
                positions.append(y + 0.5)
                labels.append(["Original", "5°", "10°"][j] if i == 0 else "")
                q = bands.loc[bands.domain.eq(domain) & bands.configuration.eq(config)]
                for row in q.itertuples():
                    value = getattr(row, key)
                    color = (
                        "#E0E0E0"
                        if row.n_events == 0
                        else ("white" if not np.isfinite(value) else cmap(norm(value)))
                    )
                    hatch = "////" if 0 < row.years_observed < 3 else None
                    ax.add_patch(
                        Rectangle(
                            (row.lower_abs_lat, y),
                            row.upper_abs_lat - row.lower_abs_lat,
                            1,
                            facecolor=color,
                            edgecolor="#B2B2B2" if hatch else "white",
                            linewidth=0.25,
                            hatch=hatch,
                        )
                    )
            if i == 0:
                ax.text(
                    -0.53,
                    top + 1.5,
                    "WNP" if domain == "WP" else domain,
                    transform=ax.get_yaxis_transform(),
                    ha="center",
                    va="center",
                    fontweight="bold",
                    fontsize=8,
                )
            if d < 7:
                ax.axhline(top + 3.275, color="#A9ADB2", lw=0.45)
        ax.set_xlim(0, 90)
        ax.set_ylim(7 * 3.55 + 3, 0)
        ax.set_xticks([0, 15, 30, 45, 60, 75, 90])
        ax.set_yticks(positions, labels)
        ax.tick_params(axis="y", length=0, labelsize=7)
        ax.tick_params(axis="x", labelsize=7)
        heading(ax, chr(97 + i), title, y=1.012)
        box(ax)
        ax.set_xlabel("Absolute latitude (°)", fontsize=8)
    cb = fig.colorbar(
        plt.cm.ScalarMappable(norm=norm, cmap=cmap),
        cax=fig.add_axes([0.30, 0.063, 0.50, 0.014]),
        orientation="horizontal",
    )
    cb.ax.tick_params(labelsize=7)
    cb.set_label("Trend contribution [mm (3 h)⁻¹ decade⁻¹]", fontsize=8)
    fig.legend(
        handles=[
            Patch(facecolor="#E0E0E0", label="No events"),
            Patch(
                facecolor="white",
                edgecolor="#B2B2B2",
                hatch="////",
                label="<3 years with events",
            ),
        ],
        loc="lower center",
        bbox_to_anchor=(0.55, 0),
        ncol=2,
        frameon=False,
        fontsize=7,
    )
    return fig


def render(script, kind):
    from publication_style import figure_paths

    data_dir, output_dir = figure_paths(script)
    if kind == "bands":
        bands = pd.read_csv(
            data_dir / "bandwise_contributions.csv",
            keep_default_na=False,
            na_values=[""],
        )
        fig = band_figure(bands.loc[bands.percentile.eq(99)])
    else:
        net = pd.read_csv(
            data_dir / "net_component_trends.csv", keep_default_na=False, na_values=[""]
        )
        fig = net_figure(net.loc[net.percentile.eq(99)], basins=kind == "basins")
    save(fig, output_dir / Path(script).parent.name)
    plt.close(fig)
