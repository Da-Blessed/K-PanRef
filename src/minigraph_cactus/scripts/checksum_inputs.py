#!/usr/bin/env python3
"""Calculate sizes and SHA-256 checksums for all FASTAs in assemblies.tsv."""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
from pathlib import Path


REPRO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = REPRO_ROOT / "config" / "assemblies.tsv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly-root", required=True, type=Path)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    with args.manifest.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    output_rows: list[dict[str, str | int]] = []
    for row in rows:
        path = Path(os.path.abspath(args.assembly_root / row["relative_path"]))
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty FASTA: {path}")
        output_rows.append(
            {
                "assembly_id": row["assembly_id"],
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
                "relative_path": row["relative_path"],
            }
        )
        print(f"checksummed {row['assembly_id']}", flush=True)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name(f".{args.output.name}.tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["assembly_id", "bytes", "sha256", "relative_path"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(output_rows)
    temporary.replace(args.output)


if __name__ == "__main__":
    main()
