#!/usr/bin/env python3

import csv
import subprocess
import tempfile
import unittest
from pathlib import Path


PACKAGE = Path(__file__).resolve().parents[1]


def numeric_growth_rows(path):
    rows = []
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 4 and fields[0].isdigit() and fields[0] != "0":
                rows.append((int(fields[0]), *(float(value) for value in fields[1:])))
    return rows


class PanacusAnalysisTests(unittest.TestCase):
    def test_cohort_excludes_only_trio_offspring(self):
        paths = (PACKAGE / "config/haplotypes_no_trio_child.txt").read_text().splitlines()
        self.assertEqual(len(paths), 26)
        self.assertEqual(len(set(paths)), 26)
        self.assertNotIn("KPanRef-076#1", paths)
        self.assertNotIn("KPanRef-076#2", paths)
        for retained in (
            "KPanRef-076-M#1",
            "KPanRef-076-M#2",
            "KPanRef-076-P#1",
            "KPanRef-076-P#2",
            "KOREF1-G-TTAGGA#1",
            "KOREF1-G-TTAGGA#2",
            "KOREF2-G#1",
            "KOREF2-G#2",
        ):
            self.assertIn(retained, paths)

    def test_exact_growth_and_stacked_strata(self):
        result_dir = PACKAGE / "results/exact_chm13_nonreference"
        growth = numeric_growth_rows(result_dir / "growth.tsv")
        self.assertEqual([row[0] for row in growth], list(range(1, 27)))
        for _k, pan, common_or_higher, core in growth:
            self.assertGreaterEqual(pan, common_or_higher)
            self.assertGreaterEqual(common_or_higher, core)

        with (result_dir / "stacked_growth.summary.tsv").open() as handle:
            summary = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(summary), 26)
        for raw_growth, row in zip(growth, summary):
            k, pan, common_or_higher, core = raw_growth
            self.assertEqual(int(row["haplotypes"]), k)
            self.assertAlmostEqual(float(row["pan_bp"]), pan, delta=0.5)
            self.assertAlmostEqual(float(row["core_ge95_bp"]), core, delta=0.5)
            self.assertAlmostEqual(
                float(row["common_10_to_lt95_bp"]),
                common_or_higher - core,
                delta=0.5,
            )
            self.assertAlmostEqual(
                float(row["rare_lt10_bp"]),
                pan - common_or_higher,
                delta=0.5,
            )

        final = summary[-1]
        self.assertEqual(int(final["pan_bp"]), 84_807_240)
        self.assertEqual(int(final["core_ge95_bp"]), 1_492_681)
        self.assertEqual(int(final["common_10_to_lt95_bp"]), 44_201_474)
        self.assertEqual(int(final["rare_lt10_bp"]), 39_113_085)

    def test_permutation_summary_and_rounding_diagnostic(self):
        result_dir = PACKAGE / "results/permutation_validation"
        with (result_dir / "permutation_curves.tsv").open() as handle:
            curves = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(curves), 100 * 26)
        self.assertEqual(len({row["permutation"] for row in curves}), 100)

        with (result_dir / "permutation_growth_summary.tsv").open() as handle:
            summary = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(summary), 26 * 3)
        self.assertEqual(
            {row["metric"] for row in summary},
            {"pan_q0", "common_q0.1", "core_q0.95"},
        )

        with (result_dir / "exact_agreement.tsv").open() as handle:
            agreement = {
                row["metric"]: row
                for row in csv.DictReader(handle, delimiter="\t")
            }
        self.assertEqual(
            agreement["pan_q0"]["all_permutation_finals_match_exact"],
            "true",
        )
        self.assertEqual(
            agreement["common_q0.1"]["all_permutation_finals_match_exact"],
            "false",
        )
        self.assertEqual(
            agreement["core_q0.95"]["all_permutation_finals_match_exact"],
            "false",
        )

    def test_seeded_order_generation(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            outdir = Path(temporary_directory) / "orders"
            subprocess.run(
                [
                    "python3",
                    str(PACKAGE / "scripts/generate_permutation_orders.py"),
                    "--paths",
                    str(PACKAGE / "config/haplotypes_no_trio_child.txt"),
                    "--outdir",
                    str(outdir),
                    "--permutations",
                    "100",
                    "--seed",
                    "20261023",
                ],
                check=True,
            )
            orders = sorted(outdir.glob("order_*.txt"))
            self.assertEqual(len(orders), 100)
            self.assertEqual(len({path.read_text() for path in orders}), 100)
            first = orders[0].read_text().splitlines()
            self.assertEqual(first[0], "KPanRef-075#2")
            self.assertEqual(first[-1], "KPanRef-074#1")


if __name__ == "__main__":
    unittest.main()
