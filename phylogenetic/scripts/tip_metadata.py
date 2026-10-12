#!/usr/bin/env python3
"""
Tip metadata for trait reconstruction and export: the tree's tips, in input/metadata.tsv
order, with every column of the current ingest metadata.

select reads the ingest metadata as ancient(), so curating an annotation (ingest's trait
sidecars, e.g. pathway) never reruns alignment or the tree. This is where the current
annotations reach the tree, and where drift is caught: augur filter copies rows byte for
byte, so every non-annotation column of input/metadata.tsv must still equal the current
ingest value for every tip. If not, select is stale; rerun it (snakemake -R select).

Blank values in --traits columns become '?': augur traits treats only '?' as missing, and an
empty value or 'unknown' would become a state of its own.

Usage:
    python tip_metadata.py --tree-metadata results/rbcL/input/metadata.tsv \
        --ingest-metadata ../ingest/results/markers/rbcL/metadata.tsv \
        --annotations pathway pathway_basis pathway_taxon pathway_lineage pathway_source \
            pathway_detail \
        --traits pathway --output results/rbcL/tip_metadata.tsv
"""

import argparse
import os
import sys
from pathlib import Path

ID = "candidate_id"


def read_table(path: str):
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in handle]
    if header[0] != ID:
        sys.exit(f"Error: {path} must start with {ID}, not {header[0]!r}")
    for i, row in enumerate(rows):
        if len(row) != len(header):
            sys.exit(f"Error: {path} row {i + 2} has {len(row)} fields, expected {len(header)}")
    return header, rows


def build(tree_metadata: str, ingest_metadata: str, annotations: list, traits: list,
          output: str):
    tree_header, tree_rows = read_table(tree_metadata)
    header, rows = read_table(ingest_metadata)
    missing_columns = sorted(set(annotations + traits) - set(header))
    if missing_columns:
        sys.exit(f"Error: {ingest_metadata} lacks annotation columns {missing_columns}; "
                 f"rerun ingest")
    lost = sorted(set(tree_header) - set(header) - set(annotations))
    if lost:
        sys.exit(f"Error: core columns {lost} are no longer in {ingest_metadata}; rerun select")
    current = {row[0]: row for row in rows}
    absent = [row[0] for row in tree_rows if row[0] not in current]
    if absent:
        sys.exit(f"Error: {len(absent)} tree tips are not in {ingest_metadata}, e.g. "
                 f"{absent[:3]}; rerun select")

    checked = [(i, header.index(c)) for i, c in enumerate(tree_header)
               if c in header and c not in annotations]
    drift = {}
    for row in tree_rows:
        now = current[row[0]]
        for i, j in checked:
            if row[i] != now[j]:
                drift.setdefault(tree_header[i], []).append(row[0])
    if drift:
        listing = "; ".join(f"{c}: {len(ids)} tips, e.g. {ids[0]}" for c, ids in drift.items())
        sys.exit(f"Error: input metadata has drifted from {ingest_metadata} ({listing}). "
                 f"select is stale; rerun it with snakemake -R select")

    trait_index = [header.index(t) for t in traits]
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    missing = {t: 0 for t in traits}
    with open(tmp, "w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in tree_rows:
            values = list(current[row[0]])
            for trait, j in zip(traits, trait_index):
                if not values[j]:
                    values[j] = "?"
                    missing[trait] += 1
            handle.write("\t".join(values) + "\n")
    os.replace(tmp, out)
    print(f"Wrote {len(tree_rows):,} tips x {len(header)} columns to {output}; "
          f"missing (?) {missing}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description="Current ingest metadata for the tree's tips")
    parser.add_argument("--tree-metadata", required=True)
    parser.add_argument("--ingest-metadata", required=True)
    parser.add_argument("--annotations", nargs="+", required=True,
                        help="ingest sidecar columns, refreshed without rebuilding the tree")
    parser.add_argument("--traits", nargs="+", default=[],
                        help="columns reconstructed by augur traits; blanks become '?'")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    build(args.tree_metadata, args.ingest_metadata, args.annotations, args.traits, args.output)


if __name__ == "__main__":
    main()
