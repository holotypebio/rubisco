#!/usr/bin/env python3
"""
Append sidecar columns to the core marker metadata, giving the published metadata.tsv.

Sidecars (e.g. results/traits/pathway.tsv) are keyed by candidate_id and must list exactly the
core's candidate_ids in the same order. Core lines are copied through unchanged and a sidecar
may not repeat a core column, so annotations never alter the columns the tree was built from.

Usage:
    python merge_metadata.py --metadata results/processed/marker-metadata.tsv \
        --sidecars results/traits/pathway.tsv \
        --output results/markers/rbcL/metadata.tsv
"""

import argparse
import os
import sys
from pathlib import Path

ID = "candidate_id"


def read_lines(path: str) -> list:
    with open(path) as handle:
        return [line.rstrip("\n").split("\t") for line in handle]


def merge(metadata: str, sidecars: list, output: str):
    core = read_lines(metadata)
    header, rows = core[0], core[1:]
    if header[0] != ID:
        sys.exit(f"Error: {metadata} must start with {ID}, not {header[0]!r}")
    ids = [row[0] for row in rows]
    columns = list(header)
    extra = [[] for _ in rows]
    for path in sidecars:
        side = read_lines(path)
        side_header, side_rows = side[0], side[1:]
        if side_header[0] != ID:
            sys.exit(f"Error: {path} must start with {ID}, not {side_header[0]!r}")
        clash = sorted(set(side_header[1:]) & set(columns))
        if clash:
            sys.exit(f"Error: {path} repeats columns already present: {clash}")
        side_ids = [row[0] for row in side_rows]
        if side_ids != ids:
            missing = len(set(ids) - set(side_ids))
            unknown = len(set(side_ids) - set(ids))
            sys.exit(f"Error: {path} ids differ from {metadata} ({missing} missing, {unknown} "
                     f"unknown, {len(side_ids)} vs {len(ids)} rows; order must match)")
        for i, row in enumerate(side_rows):
            if len(row) != len(side_header):
                sys.exit(f"Error: {path} row {i + 2} has {len(row)} fields, "
                         f"expected {len(side_header)}")
            extra[i].extend(row[1:])
        columns.extend(side_header[1:])

    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    with open(tmp, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row, more in zip(rows, extra):
            handle.write("\t".join(row + more) + "\n")
    os.replace(tmp, out)
    print(f"Wrote {len(rows):,} rows, {len(header)} core + {len(columns) - len(header)} "
          f"sidecar columns to {output}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description="Append sidecar columns to marker metadata")
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--sidecars", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    merge(args.metadata, args.sidecars, args.output)


if __name__ == "__main__":
    main()
