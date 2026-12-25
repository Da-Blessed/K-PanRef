#!/usr/bin/env python3
"""Rebuild Figure 1 with exact, order-independent Panacus growth in panel B."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
import numpy as np
import pandas as pd


FIG_W_PT = 1182.639688
FIG_H_PT = 895.506925


def axes_from_svg(fig, left: float, top: float, right: float, bottom: float):
    """Create an axis at the coordinates used by the published Figure 1 SVG."""
    return fig.add_axes(
        [
            left / FIG_W_PT,
            (FIG_H_PT - bottom) / FIG_H_PT,
            (right - left) / FIG_W_PT,
            (bottom - top) / FIG_H_PT,
        ]
    )


def style_axis(ax, tick_size: float = 14.0) -> None:
    ax.tick_params(axis="both", labelsize=tick_size)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_graph_summary(fig, graph_stats: pd.DataFrame) -> None:
    order = ["KPanRef", "CPC", "HPRC"]
    graph_stats = graph_stats.set_index("Graph").loc[order].reset_index()

    positions = [
        (59.439688, 40.956250, 274.055072, 248.208586),
        (359.901226, 40.956250, 574.516611, 248.208586),
        (660.362764, 40.956250, 874.978149, 248.208586),
        (960.824303, 40.956250, 1175.439687, 248.208586),
    ]
    specifications = [
        ("Sample Size", 1.0, "Count", (0, 64), np.arange(0, 61, 10), "{:.0f}"),
        ("Node", 1e6, "Count (M)", (0, 98), np.arange(0, 81, 20), "{:.1f}"),
        ("Edge", 1e6, "Count (M)", (0, 135), np.arange(0, 121, 20), "{:.1f}"),
        ("Length", 1e9, "Count (G)", (3.16, 3.36), np.arange(3.20, 3.351, 0.05), "{:.2f}"),
    ]

    colors = ["#0047A0", "#CD2E3A", "#000000"]
    facecolors = [to_rgba(color, 0.60) for color in colors]
    x = np.arange(len(order))

    for position, (metric, scale, ylabel, ylim, yticks, value_fmt) in zip(
        positions, specifications
    ):
        ax = axes_from_svg(fig, *position)
        values = graph_stats[metric].to_numpy(dtype=float) / scale
        bars = ax.bar(
            x,
            values,
            width=0.50,
            color=facecolors,
            edgecolor=colors,
            linewidth=1.2,
        )
        ax.set_xticks(x, order)
        for tick_label in ax.get_xticklabels():
            tick_label.set_fontweight("bold")
        ax.set_ylim(*ylim)
        ax.set_yticks(yticks)
        ax.set_ylabel(ylabel, fontsize=15, fontweight="bold")
        ax.set_title(metric, fontsize=18, fontweight="bold", pad=11)
        style_axis(ax)

        y_offset = (ylim[1] - ylim[0]) * 0.018
        for bar, value in zip(bars, values):
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                value + y_offset,
                value_fmt.format(value),
                ha="center",
                va="bottom",
                fontsize=13,
                fontweight="bold",
                clip_on=False,
            )


def plot_exact_growth(fig, growth: pd.DataFrame) -> None:
    required = {
        "haplotypes",
        "pan_bp",
        "core_ge95_bp",
        "common_10_to_lt95_bp",
        "rare_lt10_bp",
    }
    missing = required.difference(growth.columns)
    if missing:
        raise ValueError(f"growth table lacks columns: {sorted(missing)}")

    growth = growth.sort_values("haplotypes").reset_index(drop=True)
    if growth["haplotypes"].tolist() != list(range(1, 27)):
        raise ValueError("expected exact growth points for haplotypes 1 through 26")

    ax = axes_from_svg(fig, 59.439688, 341.472138, 1175.439687, 849.240362)
    x = growth["haplotypes"].to_numpy()
    core = growth["core_ge95_bp"].to_numpy(dtype=float) / 1e6
    common = growth["common_10_to_lt95_bp"].to_numpy(dtype=float) / 1e6
    rare = growth["rare_lt10_bp"].to_numpy(dtype=float) / 1e6

    core_color = "#08306B"
    common_color = "#0047A0"
    rare_color = "#4292C6"
    width = 0.70

    core_bars = ax.bar(
        x,
        core,
        width=width,
        color=to_rgba(core_color, 0.85),
        edgecolor="none",
        linewidth=0,
        label="Core (≥95%)",
    )
    common_bars = ax.bar(
        x,
        common,
        width=width,
        bottom=core,
        color=to_rgba(common_color, 0.60),
        edgecolor="none",
        linewidth=0,
        label="Common (10–<95%)",
    )
    rare_bars = ax.bar(
        x,
        rare,
        width=width,
        bottom=core + common,
        color=to_rgba(rare_color, 0.60),
        edgecolor="none",
        linewidth=0,
        label="Rare (<10%)",
    )

    ax.set_xlim(0.5, 26.5)
    ax.set_ylim(0, 90)
    ax.set_xticks(x)
    ax.set_yticks(np.arange(0, 81, 20))
    ax.set_xlabel("Number of Haplotypes", fontsize=15, fontweight="bold")
    ax.set_ylabel("Added Sequence (Mb)", fontsize=15, fontweight="bold")
    ax.set_title("Pangenome Growth", fontsize=18, fontweight="bold", pad=11)
    style_axis(ax)

    ax.legend(
        [rare_bars, common_bars, core_bars],
        ["Rare (<10%)", "Common (10–<95%)", "Core (≥95%)"],
        loc="upper left",
        fontsize=14,
        frameon=True,
        framealpha=0.80,
        handlelength=1.6,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--graph-stats", required=True, type=Path)
    parser.add_argument("--growth-summary", required=True, type=Path)
    parser.add_argument("--output-prefix", required=True, type=Path)
    args = parser.parse_args()

    graph_stats = pd.read_csv(args.graph_stats, sep="\t")
    growth = pd.read_csv(args.growth_summary, sep="\t")
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "svg.fonttype": "path",
            "pdf.fonttype": 42,
            "axes.linewidth": 0.8,
        }
    )
    fig = plt.figure(
        figsize=(FIG_W_PT / 72.0, FIG_H_PT / 72.0),
        facecolor="white",
    )
    plot_graph_summary(fig, graph_stats)
    plot_exact_growth(fig, growth)

    fig.text(
        30.639688 / FIG_W_PT,
        1 - (22.396875 / FIG_H_PT),
        "A",
        fontsize=20,
        fontweight="bold",
        va="top",
        ha="left",
    )
    fig.text(
        30.639688 / FIG_W_PT,
        1 - (322.912763 / FIG_H_PT),
        "B",
        fontsize=20,
        fontweight="bold",
        va="top",
        ha="left",
    )

    for suffix, options in (
        ("svg", {}),
        ("pdf", {}),
        ("png", {"dpi": 300}),
    ):
        fig.savefig(
            Path(f"{args.output_prefix}.{suffix}"),
            facecolor="white",
            **options,
        )
    plt.close(fig)


if __name__ == "__main__":
    main()
