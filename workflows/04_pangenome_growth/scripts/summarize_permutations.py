#!/usr/bin/env python3
"""Compare 100 ordered Panacus curves with the exact growth expectation."""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from pathlib import Path


METRICS = ("pan_q0", "common_q0.1", "core_q0.95")


def percentile(values: list[float], probability: float) -> float:
    ordered = sorted(values)
    position = (len(ordered) - 1) * probability
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]
    fraction = position - lower
    return ordered[lower] * (1 - fraction) + ordered[upper] * fraction


def read_ordered(path: Path) -> list[tuple[int, str, float, float, float]]:
    rows = []
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            # A valid ordered-growth observation is labelled by a haplotype.
            # Requiring the path suffix also excludes Panacus's numeric
            # coverage/quorum metadata rows.
            if len(fields) != 4 or not fields[0].endswith(("#1", "#2")):
                continue
            try:
                values = tuple(float(value) for value in fields[1:])
            except ValueError:
                continue
            rows.append((len(rows) + 1, fields[0], *values))
    if len(rows) != 26:
        raise ValueError(f"{path}: expected 26 rows, observed {len(rows)}")
    return rows


def read_exact(path: Path) -> list[tuple[int, float, float, float]]:
    rows = []
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 4 or not fields[0].isdigit() or fields[0] == "0":
                continue
            rows.append((int(fields[0]), *(float(value) for value in fields[1:])))
    if len(rows) != 26:
        raise ValueError(f"{path}: expected 26 rows, observed {len(rows)}")
    return rows


def describe(values: list[float]) -> tuple[float, float, float, float, float, float, float]:
    return (
        statistics.mean(values),
        statistics.stdev(values),
        percentile(values, 0.025),
        statistics.median(values),
        percentile(values, 0.975),
        min(values),
        max(values),
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ordered-dir", required=True, type=Path)
    parser.add_argument("--exact", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    files = sorted(args.ordered_dir.glob("permutation_*.bp.ordered-growth.tsv"))
    if len(files) != 100:
        raise SystemExit(f"expected 100 permutation files, observed {len(files)}")
    curves = [read_ordered(path) for path in files]
    exact = read_exact(args.exact)
    args.outdir.mkdir(parents=True, exist_ok=True)

    raw_path = args.outdir / "permutation_curves.tsv"
    with raw_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["permutation", "k", "added_haplotype", *METRICS])
        for permutation, rows in enumerate(curves, start=1):
            for row in rows:
                writer.writerow([f"{permutation:03d}", *row])

    summary_path = args.outdir / "permutation_growth_summary.tsv"
    errors: dict[str, list[float]] = {metric: [] for metric in METRICS}
    with summary_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "k", "metric", "exact_bp", "permutation_mean_bp",
            "permutation_sd_bp", "q2.5_bp", "median_bp", "q97.5_bp",
            "min_bp", "max_bp", "mean_minus_exact_bp", "relative_error_ppm",
        ])
        for k in range(1, 27):
            for metric_index, metric in enumerate(METRICS, start=1):
                values = [curve[k - 1][metric_index + 1] for curve in curves]
                mean, sd, q025, median, q975, minimum, maximum = describe(values)
                exact_value = exact[k - 1][metric_index]
                difference = mean - exact_value
                errors[metric].append(difference)
                writer.writerow([
                    k, metric, f"{exact_value:.0f}", f"{mean:.3f}",
                    f"{sd:.3f}", f"{q025:.3f}", f"{median:.3f}",
                    f"{q975:.3f}", f"{minimum:.0f}", f"{maximum:.0f}",
                    f"{difference:.3f}", f"{difference / exact_value * 1e6:.3f}",
                ])

    validation_path = args.outdir / "exact_agreement.tsv"
    with validation_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "metric", "rmse_mean_vs_exact_bp", "max_abs_mean_vs_exact_bp",
            "final_exact_bp", "all_permutation_finals_match_exact",
        ])
        for metric_index, metric in enumerate(METRICS, start=1):
            metric_errors = errors[metric]
            exact_final = exact[-1][metric_index]
            final_values = [curve[-1][metric_index + 1] for curve in curves]
            writer.writerow([
                metric,
                f"{math.sqrt(statistics.mean([value * value for value in metric_errors])):.3f}",
                f"{max(abs(value) for value in metric_errors):.3f}",
                f"{exact_final:.0f}",
                str(all(value == exact_final for value in final_values)).lower(),
            ])

    plateau_path = args.outdir / "permutation_plateau_metrics.tsv"
    with plateau_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "metric", "statistic", "exact_value", "mean", "sd", "q2.5",
            "median", "q97.5", "min", "max",
        ])
        for metric_index, metric in enumerate(METRICS, start=1):
            statistic_values = {
                "second_half_gain_bp": [
                    curve[25][metric_index + 1] - curve[12][metric_index + 1]
                    for curve in curves
                ],
                "last_haplotype_increment_bp": [
                    curve[25][metric_index + 1] - curve[24][metric_index + 1]
                    for curve in curves
                ],
                "mean_last5_increment_bp": [
                    statistics.mean(
                        curve[index][metric_index + 1] - curve[index - 1][metric_index + 1]
                        for index in range(21, 26)
                    )
                    for curve in curves
                ],
            }
            exact_values = {
                "second_half_gain_bp": exact[25][metric_index] - exact[12][metric_index],
                "last_haplotype_increment_bp": exact[25][metric_index] - exact[24][metric_index],
                "mean_last5_increment_bp": statistics.mean(
                    exact[index][metric_index] - exact[index - 1][metric_index]
                    for index in range(21, 26)
                ),
            }
            for statistic_name, values in statistic_values.items():
                summary = describe(values)
                writer.writerow([
                    metric, statistic_name, f"{exact_values[statistic_name]:.3f}",
                    *(f"{value:.3f}" for value in summary),
                ])


if __name__ == "__main__":
    main()
