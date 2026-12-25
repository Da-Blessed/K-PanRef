#!/usr/bin/env python3

import subprocess
import tempfile
import unittest
from pathlib import Path


REPRO_ROOT = Path(__file__).resolve().parents[1]
MAKE_SEQFILE = REPRO_ROOT / "scripts" / "make_seqfile.py"


EXPECTED = {
    "KPanRef": 30,
    "KPanRef_no_KOREF1_G_TTAGGA": 28,
    "KPanRef_no_KOREF2_G": 28,
    "KPanRef_CHM13_GRCh38_KOREF1_G_TTAGGA": 4,
    "KPanRef_CHM13_GRCh38_KOREF2_G": 4,
}


class ManifestTests(unittest.TestCase):
    def make(self, graph: str) -> list[str]:
        with tempfile.TemporaryDirectory() as temporary_directory:
            output = Path(temporary_directory) / "seqfile.tsv"
            subprocess.run(
                [
                    str(MAKE_SEQFILE),
                    "--graph",
                    graph,
                    "--assembly-root",
                    "/input",
                    "--output",
                    str(output),
                    "--skip-file-check",
                ],
                check=True,
            )
            return output.read_text(encoding="utf-8").splitlines()

    def test_entry_counts_and_reference_order(self):
        for graph, expected_count in EXPECTED.items():
            with self.subTest(graph=graph):
                lines = self.make(graph)
                self.assertEqual(len(lines), expected_count)
                self.assertTrue(lines[0].startswith("CHM13\t"))
                self.assertTrue(lines[1].startswith("GRCh38\t"))

    def test_leave_one_out_membership(self):
        no_koref1 = "\n".join(self.make("KPanRef_no_KOREF1_G_TTAGGA"))
        no_koref2 = "\n".join(self.make("KPanRef_no_KOREF2_G"))
        self.assertNotIn("KOREF1-G-TTAGGA", no_koref1)
        self.assertNotIn("KOREF2-G", no_koref2)

    def test_sample_specific_membership(self):
        koref1_ids = [
            line.split("\t", 1)[0]
            for line in self.make("KPanRef_CHM13_GRCh38_KOREF1_G_TTAGGA")
        ]
        koref2_ids = [
            line.split("\t", 1)[0]
            for line in self.make("KPanRef_CHM13_GRCh38_KOREF2_G")
        ]
        self.assertEqual(
            koref1_ids,
            ["CHM13", "GRCh38", "KOREF1-G-TTAGGA.1", "KOREF1-G-TTAGGA.2"],
        )
        self.assertEqual(
            koref2_ids,
            ["CHM13", "GRCh38", "KOREF2-G.1", "KOREF2-G.2"],
        )


if __name__ == "__main__":
    unittest.main()
