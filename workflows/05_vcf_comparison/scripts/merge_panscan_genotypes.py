#!/usr/bin/env python3
"""Apply the study's PanScan genotype merge to a decomposed chromosome VCF."""

import re
import sys
from functools import lru_cache


@lru_cache(maxsize=32)
def diploid_gt(gt):
    if gt in ("", ".", "./.", ".|."):
        return "0|0"
    if "/" in gt:
        return gt.replace("/", "|").replace(".", "0")
    return gt


@lru_cache(maxsize=64)
def combine_gt(left, right):
    left_haps = (left + "|0").split("|")
    right_haps = (right + "|0").split("|")
    return "|".join(
        "1" if a == "1" or b == "1" else "0"
        for a, b in zip(left_haps[:2], right_haps[:2])
    )


def merge_vcf(lines, output, source_contig, target_contig):
    pending_key = None
    rename_header = re.compile(r"^##contig=<ID=" + re.escape(source_contig) + r"(?=[,>])")
    for line in lines:
        if line.startswith("##contig="):
            header, matched = rename_header.subn(f"##contig=<ID={target_contig}", line)
            if matched:
                output.write(header)
            continue
        if line.startswith("#"):
            output.write(line)
            continue
        if not line.strip():
            continue

        fields = line.rstrip("\n").split("\t")
        if fields[0] != source_contig:
            raise ValueError(f"expected chromosome {source_contig}, got {fields[0]}")
        fields[0] = target_contig
        gt_index = fields[8].split(":").index("GT")
        genotypes = [sample.split(":")[gt_index] if sample != "." else "." for sample in fields[9:]]
        first_gt = "1" if genotypes[0].partition("|")[0].partition("/")[0] == "1" else "0"
        alleles = [first_gt, *(diploid_gt(gt) for gt in genotypes[1:])]
        fields[8] = "GT"
        key = (fields[1], fields[3], fields[4])
        if key == pending_key:
            alleles = [max(pending[9], first_gt), *(
                combine_gt(left, right) for left, right in zip(pending[10:], alleles[1:])
            )]
        elif pending_key is not None:
            print(*pending, sep="\t", file=output)
        pending_key = key
        pending = fields[:9] + alleles

    if pending_key is not None:
        print(*pending, sep="\t", file=output)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: merge_panscan_genotypes.py SOURCE_CONTIG TARGET_CONTIG")
    merge_vcf(sys.stdin, sys.stdout, *sys.argv[1:])
