#!/usr/bin/env python3
"""Create a minigraph-cactus sequence file from the published manifests."""

from __future__ import annotations

import argparse
import csv
import os
import sys
from pathlib import Path


REPRO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ASSEMBLIES = REPRO_ROOT / "config" / "assemblies.tsv"
DEFAULT_GRAPHS = REPRO_ROOT / "config" / "graphs.tsv"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"Manifest is empty: {path}")
    return rows


def split_samples(value: str) -> set[str]:
    if value in {"", "."}:
        return set()
    return {item.strip() for item in value.split(",") if item.strip()}


def select_assemblies(
    assemblies: list[dict[str, str]], graph: dict[str, str]
) -> list[dict[str, str]]:
    known_samples = {row["sample"] for row in assemblies}
    include_value = graph["include_samples"]
    include = known_samples if include_value == "ALL" else split_samples(include_value)
    exclude = split_samples(graph["exclude_samples"])

    unknown = (include | exclude) - known_samples
    if unknown:
        raise ValueError(f"Unknown samples in graph manifest: {', '.join(sorted(unknown))}")

    selected = [
        row for row in assemblies if row["sample"] in include and row["sample"] not in exclude
    ]
    if not selected:
        raise ValueError(f"No assemblies selected for graph {graph['graph_name']}")
    return selected


def build_lines(
    selected: list[dict[str, str]], assembly_root: Path, check_files: bool
) -> list[str]:
    seen_ids: set[str] = set()
    lines: list[str] = []
    for row in selected:
        assembly_id = row["assembly_id"]
        if assembly_id in seen_ids:
            raise ValueError(f"Duplicate assembly_id: {assembly_id}")
        seen_ids.add(assembly_id)

        fasta = Path(os.path.abspath(assembly_root / row["relative_path"]))
        if check_files and (not fasta.is_file() or fasta.stat().st_size == 0):
            raise FileNotFoundError(f"Missing or empty FASTA for {assembly_id}: {fasta}")
        lines.append(f"{assembly_id}\t{fasta}")
    return lines


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graph", help="Graph name from config/graphs.tsv")
    parser.add_argument("--assembly-root", type=Path, help="Root of the FASTA hierarchy")
    parser.add_argument("--output", type=Path, help="Output minigraph-cactus seqfile")
    parser.add_argument("--assemblies", type=Path, default=DEFAULT_ASSEMBLIES)
    parser.add_argument("--graphs", type=Path, default=DEFAULT_GRAPHS)
    parser.add_argument("--skip-file-check", action="store_true")
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument("--list-graphs", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    graphs = read_tsv(args.graphs)
    graph_by_name = {row["graph_name"]: row for row in graphs}

    if args.list_graphs:
        for name in graph_by_name:
            print(name)
        return 0

    if not args.graph or not args.assembly_root:
        raise ValueError("--graph and --assembly-root are required")
    if not args.validate_only and not args.output:
        raise ValueError("--output is required unless --validate-only is used")
    if args.graph not in graph_by_name:
        choices = ", ".join(graph_by_name)
        raise ValueError(f"Unknown graph '{args.graph}'. Choose one of: {choices}")

    assemblies = read_tsv(args.assemblies)
    selected = select_assemblies(assemblies, graph_by_name[args.graph])
    lines = build_lines(selected, args.assembly_root, not args.skip_file_check)
    if args.validate_only:
        print(f"Validated {args.graph}: {len(lines)} assembly entries", file=sys.stderr)
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name(f".{args.output.name}.tmp")
    temporary.write_text("\n".join(lines) + "\n", encoding="utf-8")
    temporary.replace(args.output)
    print(f"Wrote {len(lines)} entries to {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, FileNotFoundError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(2)
