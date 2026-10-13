#!/usr/bin/env python3
"""
Topological constraints for IQ-TREE (-g) from literature backbone splits.

rbcL alone resolves some well-known backbones poorly. In Panicoideae it nested C3 Paniceae
inside the C4 MPC clade, and the pathway reconstruction then needed a C4 backbone with large
C4->C3 reversals that the literature rules out. defaults/constraints.tsv lists splits from
published plastid phylogenies, defined by NCBI taxa, each with its source.

For each split (one column of the constraint alignment), a tip inside `scope` is:
  1  if its NCBI lineage includes a `members` taxon and no `-`-prefixed one (`Arundinelleae;
     -Jansenella`: a genus the literature has moved out of its NCBI tribe);
  -  (unconstrained) if it sits under a member's parent taxon but has no taxon of the member's
     rank (a Paniceae genus without a subtribe), or if it, or its genus, is in the free list;
  0  otherwise.
A genus named in any row (as a member, or with `-`) is placed by the table: its tips are never
left free for lacking a rank. This is how genera NCBI files as incertae sedis are constrained
(Reynaudia, sister to the subtribes of Paspaleae; Chandrasekharania, with Jansenella).
Tips outside `scope` are unconstrained for that split, and tips outside every scope are left out
of the alignment. A split with fewer than 2 tips on either side in this tip set (a pilot
subsample) is dropped.

--tree writes the splits as a multifurcating Newick for IQ-TREE -g, which holds every tip in it
to every split; it is empty when no split is usable. Tips with a '-' inside some split's scope (partial) are therefore left out of it,
free like the out-of-scope tips. The 0/1/- alignment (--output, FastTree's -constraints format)
records each tip's status for review. VeryFastTree 4.0.5 accepts that format but ignores it.

Usage:
    python3 scripts/build_constraints.py --metadata results/rbcL/input/metadata.tsv \
        --taxdump ../ingest/data/taxonomy/new_taxdump.tar.gz \
        --constraints defaults/constraints.tsv --free defaults/constraint-free.txt \
        --output results/rbcL/constraints.fasta --tree results/rbcL/constraints.nwk \
        --summary results/rbcL/qc/constraints.json
"""

import argparse
import csv
import json
import os
import sys

COLUMNS = ["split", "scope", "members", "source", "note"]


def load_taxonomy(path):
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "..", "ingest", "scripts"))
    from assign_pathway import Taxonomy
    return Taxonomy.from_taxdump(path)


def read_rows(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader((line for line in handle if not line.startswith("#")),
                                delimiter="\t")
        if reader.fieldnames != COLUMNS:
            raise SystemExit(f"{path}: columns must be {COLUMNS}")
        return list(reader)


def read_free(path):
    free = set()
    if path:
        for line in open(path):
            entry = line.split("#")[0].strip()
            if entry:
                free.add(entry)
    return free


def unmatched_free(free, tips):
    """Free-list entries naming no tip or genus: a stale id (a CDS renumbered) frees nothing."""
    return sorted(free - set(tips) - {genus for _, genus in tips.values()})


def resolve(tax, name):
    hits = [taxid for taxid, _ in tax.lookup(name, ["scientific name"])]
    if len(hits) != 1:
        raise SystemExit(f"constraint taxon {name!r} matches {len(hits)} NCBI taxa")
    return hits[0]


def build(rows, tips, tax, free):
    """tips: {candidate_id: (taxid, genus)} -> ({candidate_id: '01-...'}, per-split counts)."""
    splits, placed = [], set()
    for row in rows:
        names = [m.strip() for m in row["members"].split(";")]
        members = [resolve(tax, m) for m in names if not m.startswith("-")]
        excluded = {resolve(tax, m[1:].strip()) for m in names if m.startswith("-")}
        placed |= {t for t in members + list(excluded) if tax.rank.get(t) == "genus"}
        splits.append((row["split"], resolve(tax, row["scope"]),
                       [(m, tax.rank.get(m), tax.parent.get(m)) for m in members], excluded))
    lineages = {}
    for tip, (taxid, genus) in tips.items():
        resolved = tax.resolve_id(taxid)
        lineages[tip] = (set(tax.lineage(resolved)) if resolved else set(), genus)
    columns, counts, partial, clades = {tip: [] for tip in lineages}, {}, set(), []
    for name, scope, members, excluded in splits:
        count, values = {"1": 0, "0": 0, "-": 0}, {}
        for tip, (lineage, genus) in lineages.items():
            if scope not in lineage:
                values[tip] = "-"
                continue
            if tip in free or genus in free:
                value = "-"
            elif any(m in lineage for m, _, _ in members) and not excluded & lineage:
                value = "1"
            elif not placed & lineage and any(
                    parent in lineage and not any(tax.rank.get(t) == rank for t in lineage)
                    for _, rank, parent in members):
                value = "-"
            else:
                value = "0"
            values[tip] = value
            count[value] += 1
        count["used"] = count["1"] >= 2 and count["0"] >= 2
        counts[name] = count
        if count["used"]:             # a pilot subsample can leave a split with nothing to split
            for tip, value in values.items():
                columns[tip].append(value)
                if value == "-" and scope in lineages[tip][0]:
                    partial.add(tip)
            clades.append({tip for tip, value in values.items() if value == "1"})
    alignment = {tip: "".join(values) for tip, values in columns.items()
                 if any(v != "-" for v in values)}
    return alignment, counts, constraint_tree(alignment, clades, partial)


def constraint_tree(alignment, clades, partial):
    """Multifurcating Newick of the splits, for IQ-TREE -g.

    A constraint tree has no partial splits: every tip in it is held to every clade. Tips left
    free inside some split's scope (free list, no subtribe) are therefore left out entirely.
    Out-of-scope tips stay in, outside the clades: a Paspaleae tip is not in any Paniceae subtribe.
    """
    taxa = sorted(set(alignment) - partial)
    keep = set(taxa)
    groups = sorted({frozenset(c & keep) for c in clades if len(c & keep) >= 2},
                    key=lambda g: -len(g))
    if not groups:
        return ""                                # nothing to constrain (a pilot subsample)
    children = {frozenset(taxa): []}             # clade -> child clades, largest first
    for group in groups:
        if group in children:
            continue
        parent = min((c for c in children if group < c), key=len)
        children[group] = [c for c in children[parent] if c <= group]
        children[parent] = [c for c in children[parent] if not c <= group] + [group]

    def newick(clade):
        inner = set().union(*children[clade]) if children[clade] else set()
        parts = [newick(c) for c in children[clade]] + sorted(clade - inner)
        return "(" + ",".join(parts) + ")"
    return newick(frozenset(taxa)) + ";"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--id-column", default="candidate_id")
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--constraints", required=True)
    parser.add_argument("--free", help="candidate ids or genera left unconstrained")
    parser.add_argument("--output", required=True, help="0/1/- status per tip and split")
    parser.add_argument("--tree", required=True, help="multifurcating Newick for IQ-TREE -g")
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()

    tips = {}
    with open(args.metadata, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tips[row[args.id_column]] = (row["taxid"], row["genus"])
    rows = read_rows(args.constraints)
    alignment, counts, tree = build(rows, tips, load_taxonomy(args.taxdump), read_free(args.free))
    with open(args.tree, "w") as handle:
        handle.write(tree + "\n" if tree else "")      # empty: the tree rule omits -g
    with open(args.output, "w") as handle:
        for tip, values in alignment.items():
            handle.write(f">{tip}\n{values}\n")
    used = sum(c["used"] for c in counts.values())
    unmatched = unmatched_free(read_free(args.free), tips)
    for entry in unmatched:
        print(f"warning: free-list entry {entry!r} matches no tip or genus", file=sys.stderr)
    summary = {"splits": len(rows), "splits_used": used, "constrained_tips": len(alignment),
               "constraint_tree_tips": tree.count(",") + 1 if tree else 0,
               "free_unmatched": unmatched, "per_split": counts}
    with open(args.summary, "w") as handle:
        json.dump(summary, handle, indent=2)
    print(f"{used} of {len(rows)} splits used, over {len(alignment)} tips", file=sys.stderr)


if __name__ == "__main__":
    main()
