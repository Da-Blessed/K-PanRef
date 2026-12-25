#!/usr/bin/env python3

"""Plot Supplementary Figure 1: sequencing read QC summaries."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import FuncFormatter


ROWS = [
    (
        "PacBio HiFi",
        "#000000",
        [
            ("HiFi_Total_Reads", 1e6, "Total Reads", "Count (M)", 0),
            ("HiFi_Total_Bases", 1e9, "Total Bases", "Gb", 0),
            ("HiFi_Read_N50", 1e3, "Read N50", "kb", 0),
            ("HiFi_QV", 1, "QV", "Value", 0),
        ],
    ),
    (
        "ONT-UL",
        "#CD2E3A",
        [
            ("ONT_Total_Reads", 1e6, "Total Reads", "Count (M)", 0),
            ("ONT_Total_Bases", 1e9, "Total Bases", "Gb", 0),
            ("ONT_Read_N50", 1e3, "Read N50", "kb", 0),
            ("ONT_QV", 1, "QV", "Value", 0),
        ],
    ),
    (
        "Hi-C",
        "#0047A0",
        [
            ("Hi-C_total_reads", 1e9, "Total Reads", "Count (G)", 1),
            ("Hi-C_total_bases", 1e9, "Total Bases", "Gb", 0),
            ("Hi-C_q30_rate", 0.01, "Q30 Rate", "%", 1),
            ("Hi-C_gc_content", 0.01, "GC Content", "%", 1),
        ],
    ),
]


def format_ticks(ax, decimals):
    ax.yaxis.set_major_formatter(
        FuncFormatter(lambda value, _position: f"{value:.{decimals}f}")
    )


def draw_boxplot(ax, values, color, title, unit, decimals):
    ax.boxplot(
        values,
        widths=0.5,
        patch_artist=True,
        boxprops={
            "facecolor": color,
            "edgecolor": color,
            "alpha": 0.6,
            "linewidth": 1.5,
        },
        whiskerprops={"color": color, "linewidth": 1.5},
        capprops={"color": color, "linewidth": 1.5},
        medianprops={"color": color, "linewidth": 1.5},
        flierprops={
            "marker": "o",
            "markersize": 4,
            "markerfacecolor": color,
            "markeredgecolor": color,
            "alpha": 0.5,
        },
    )
    ax.set_xticks([])
    ax.set_ylabel(unit, fontsize=13, fontweight="bold")
    ax.set_title(title, fontsize=14, fontweight="bold", pad=15)
    ax.tick_params(axis="y", labelsize=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    format_ticks(ax, decimals)


def plot_read_qc(input_path, output_path):
    input_path = Path(input_path)
    output_path = Path(output_path)
    data = pd.read_csv(input_path, sep="\t")

    required = [metric[0] for row in ROWS for metric in row[2]]
    missing = [column for column in required if column not in data.columns]
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(missing)}")

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "svg.fonttype": "path",
        }
    )
    fig, axes = plt.subplots(3, 4, figsize=(16, 12))
    fig.subplots_adjust(
        left=0.065,
        right=0.985,
        bottom=0.055,
        top=0.93,
        wspace=0.40,
        hspace=0.70,
    )

    for row_index, (_row_title, color, metrics) in enumerate(ROWS):
        for column_index, (column, divisor, title, unit, decimals) in enumerate(metrics):
            values = pd.to_numeric(data[column], errors="coerce").dropna() / divisor
            if values.empty:
                raise ValueError(f"No numeric values available for {column}")
            draw_boxplot(
                axes[row_index, column_index],
                values,
                color,
                title,
                unit,
                decimals,
            )

    fig.canvas.draw()
    center_x = (
        axes[0, 0].get_position().x0 + axes[0, -1].get_position().x1
    ) / 2
    for row_index, (row_title, _color, _metrics) in enumerate(ROWS):
        label_y = axes[row_index, 0].get_position().y1 + 0.058
        fig.text(
            center_x,
            label_y,
            row_title,
            ha="center",
            va="bottom",
            fontsize=16,
            fontweight="bold",
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_format = output_path.suffix.lstrip(".").lower() or "svg"
    temporary_output = output_path.with_name(f".{output_path.name}.tmp")
    fig.savefig(
        temporary_output,
        format=output_format,
        bbox_inches="tight",
        pad_inches=0.1,
    )
    plt.close(fig)
    temporary_output.replace(output_path)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Plot the read-QC boxplots used in Supplementary Figure 1."
    )
    parser.add_argument("--input", required=True, help="Read-statistics TSV file")
    parser.add_argument("--output", required=True, help="Output SVG, PDF, or PNG")
    return parser.parse_args()


def main():
    args = parse_args()
    plot_read_qc(args.input, args.output)


if __name__ == "__main__":
    main()
