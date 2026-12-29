import importlib.util
import io
import unittest
from pathlib import Path


script = Path(__file__).resolve().parents[1] / "scripts" / "merge_panscan_genotypes.py"
spec = importlib.util.spec_from_file_location("merge_panscan_genotypes", script)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class PanScanMergeTest(unittest.TestCase):
    def test_renames_header_and_merges_adjacent_genotypes(self):
        vcf = io.StringIO(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=CHM13v2.chr1,length=1000>\n"
            "##contig=<ID=CHM13v2.chr2,length=1000>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfirst\tsecond\n"
            "CHM13v2.chr1\t1\t.\tA\tC\t.\tPASS\t.\tGT:DP\t0:3\t0|1:3\n"
            "CHM13v2.chr1\t1\t.\tA\tC\t.\tPASS\t.\tGT:DP\t1:3\t1|0:3\n"
            "CHM13v2.chr1\t2\t.\tA\tG\t.\tPASS\t.\tGT\t.\t./.\n"
        )
        output = io.StringIO()
        module.merge_vcf(vcf, output, "CHM13v2.chr1", "chr1")
        lines = output.getvalue().splitlines()
        self.assertEqual(lines[1], "##contig=<ID=chr1,length=1000>")
        self.assertEqual(lines[2].split("\t")[0], "#CHROM")
        self.assertEqual(len(lines), 5)
        self.assertEqual(lines[3].split("\t")[8:], ["GT", "1", "1|1"])
        self.assertEqual(lines[4].split("\t")[8:], ["GT", "0", "0|0"])


if __name__ == "__main__":
    unittest.main()
