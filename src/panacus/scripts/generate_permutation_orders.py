#!/usr/bin/env python3
"""Generate deterministic, unique haplotype orders for Panacus validation."""

from __future__ import annotations

import argparse
import random
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--paths", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--permutations", type=int, default=100)
    parser.add_argument("--seed", type=int, default=20261023)
    args = parser.parse_args()

    paths = [line.strip() for line in args.paths.read_text().splitlines()
             if line.strip()]
    if len(paths) != 26 or len(set(paths)) != 26:
        raise SystemExit(
            f"expected 26 unique haplotypes after removing the trio child, got {len(paths)}"
        )
    if any(path in {"KPanRef-076#1", "KPanRef-076#2"} for path in paths):
        raise SystemExit("trio child KPanRef-076 is still present")
    for required in ("KPanRef-076-M#1", "KPanRef-076-P#1",
                     "KOREF1-G-TTAGGA#1", "KOREF2-G#1"):
        if required not in paths:
            raise SystemExit(f"required retained haplotype is absent: {required}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    seen: set[tuple[str, ...]] = set()
    manifest = ["permutation\tseed\torder_file\tfirst_haplotype\tlast_haplotype"]
    for index in range(1, args.permutations + 1):
        while True:
            order = paths.copy()
            rng.shuffle(order)
            key = tuple(order)
            if key not in seen:
                seen.add(key)
                break
        tag = f"{index:03d}"
        order_file = args.outdir / f"order_{tag}.txt"
        order_file.write_text("\n".join(order) + "\n")
        manifest.append(
            f"{tag}\t{args.seed}\t{order_file.name}\t{order[0]}\t{order[-1]}"
        )

    (args.outdir / "permutation_manifest.tsv").write_text(
        "\n".join(manifest) + "\n"
    )


if __name__ == "__main__":
    main()
