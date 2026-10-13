#!/usr/bin/env python3
"""Flag tips whose pathway label the sequence does not support, for blanking in ingest.

A review step run on a finished build, like flag_tips.py; not a Snakefile rule, because its
output becomes 'suspect' accession rules in ingest/defaults/pathway/rules/curated.tsv. Blanking
a label never rebuilds the tree: the tip then receives an imputed state.

Every tip in a small pathway transition (a subtree of at most --max-transition-tips whose
reconstructed state differs from its parent's) is examined against two pools:
- conflicting relatives: tips near it in the tree (the smallest enclosing clade of at least
  --neighbourhood tips) whose observed label is the parent's state;
- its own genus: every other tip of the same genus, wherever it sits.

Evidence, from the codon alignment (p-distance over sites where both are A/C/G/T) and the NCBI
taxonomy:
- misidentified_genus: within --identity of a conflicting relative, yet at least
  --genus-gap away (and 3x farther) from each of at least --min-congeners congeners. The
  sequence belongs with another genus (e.g. a 'Phragmites' sample 2 nt from Neyraudia and
  40 nt from every Phragmites).
- misidentified_lineage: within --identity of a conflicting relative whose lowest shared NCBI
  rank is a family or above (another subfamily, family or order). rbcL is rarely that close
  across subfamilies unless the sample is misidentified or contaminated.
- misidentified_species: within --species-identity of a conflicting relative, yet at least
  --genus-gap away (and 3x farther) from every other tip of its own species. Two specimens of
  one species that far apart cannot both be right, and the one in the transition is the odd
  one out (a 'Cyperus papyrus' plastome 3 nt from C3 C. tenuispica and 29 nt from both other
  C. papyrus). The relative may be twice as far as for the genus test because the conspecific
  gap is itself a contradiction.
- divergent_from_genus: at least --far from each of at least --min-congeners congeners: not a
  credible rbcL for its
  genus (wrong organism, pseudogene).
- corrupted_sequence: --window-diffs or more differences inside a --window-nt stretch against
  the closest related sequence, holding at least half of all differences to it: a bad read
  end, not divergence spread along the gene.

Tips with one of these get action 'blank'. Tips within --identity of a conflicting relative
but without such evidence get 'review': rbcL often cannot separate close C3 and C4 relatives
(Salsoleae, Cyperus), and their labels may well be right. Everything else is 'keep'.

Usage:
    python flag_pathway_tips.py --auspice auspice/rubisco-nt-full_rbcL.json \\
        --transitions results/rbcL/qc/pathway_transitions.tsv \\
        --tip-metadata results/rbcL/tip_metadata.tsv \\
        --alignment results/rbcL/aligned.fasta \\
        --taxdump ../ingest/data/taxonomy/new_taxdump.tar.gz \\
        --output results/rbcL/qc/pathway_flags.tsv \\
        --write-curated results/rbcL/qc/pathway_suspects.tsv
"""

import argparse
import csv
import json
import os
import sys

import numpy as np

COLUMNS = ["candidate_id", "action", "evidence", "organism", "genus", "family", "label",
           "basis", "parent_state", "transition_tips", "terminal_branch", "nearest_conflict",
           "nearest_conflict_organism", "conflict_distance", "conflict_lca", "congeners",
           "congener_distance", "conspecifics", "conspecific_distance", "window_diffs"]
LCA_ORDER = ["species", "genus", "subtribe", "tribe", "subfamily", "family", "order"]
DISTANT_LCA = {"family", "order", "higher"}
CODE = np.full(256, 4, dtype=np.uint8)
for i, base in enumerate(b"ACGT"):
    CODE[base] = i


def read_alignment(path):
    names, rows, chunks, name = [], [], [], None
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    names.append(name)
                    rows.append("".join(chunks))
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line)
    if name is not None:
        names.append(name)
        rows.append("".join(chunks))
    matrix = CODE[np.frombuffer("".join(rows).encode(), dtype=np.uint8)].reshape(len(rows), -1)
    return {n: i for i, n in enumerate(names)}, matrix


def distances(matrix, i, others):
    """p-distances from row i to rows `others`, over sites where both are A/C/G/T."""
    if not len(others):
        return np.array([])
    a, b = matrix[i], matrix[others]
    both = (a < 4) & (b < 4)
    n = both.sum(axis=1)
    diff = ((a != b) & both).sum(axis=1)
    return np.where(n > 0, diff / np.maximum(n, 1), 1.0)


def window_diffs(matrix, i, j, window):
    """(most differences in any window, all differences) between rows i and j."""
    a, b = matrix[i], matrix[j]
    diff = ((a != b) & (a < 4) & (b < 4)).astype(int)
    if len(diff) < window:
        return int(diff.sum()), int(diff.sum())
    return int(np.convolve(diff, np.ones(window, dtype=int), mode="valid").max()), int(diff.sum())


def lca_rank(tax, taxid_a, taxid_b):
    if tax is None or not taxid_a or not taxid_b:
        return ""
    a, b = tax.lineage(taxid_a), set(tax.lineage(taxid_b))
    common = next((t for t in a if t in b), None)
    if common is None:
        return "higher"
    for t in tax.lineage(common):
        rank = tax.rank.get(t)
        if rank in LCA_ORDER:
            return rank
    return "higher"


def load_taxonomy(path):
    if not path:
        return None
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "..", "ingest", "scripts"))
    from assign_pathway import Taxonomy
    return Taxonomy.from_taxdump(path)


def tree_index(dataset):
    parent, nodes = {}, {}
    stack = [dataset["tree"]]
    while stack:
        node = stack.pop()
        nodes[node["name"]] = node
        for child in node.get("children", []):
            parent[child["name"]] = node["name"]
            stack.append(child)
    return parent, nodes


def tips_below(node):
    out, stack = [], [node]
    while stack:
        x = stack.pop()
        if x.get("children"):
            stack.extend(x["children"])
        else:
            out.append(x["name"])
    return out


def flag(dataset, transitions, meta, index, matrix, tax, max_transition_tips=5,
         neighbourhood=200, identity=0.003, genus_gap=0.01, min_congeners=3, far=0.05,
         window=30, min_window_diffs=6, species_identity=0.006):
    parent, nodes = tree_index(dataset)
    by_genus, by_species = {}, {}
    for cid, row in meta.items():
        if cid in index:
            by_genus.setdefault((row["family"], row["genus"]), []).append(cid)
            if row.get("species"):
                by_species.setdefault(row["species"], []).append(cid)
    rows = []
    for t in transitions:
        if int(t["n_tips"]) > max_transition_tips:
            continue
        subtree = set(tips_below(nodes[t["node"]]))
        up = t["node"]
        while up in parent and len(tips_below(nodes[up])) - len(subtree) < neighbourhood:
            up = parent[up]
        near = [x for x in tips_below(nodes[up]) if x not in subtree]
        conflict = [x for x in near if meta[x]["pathway"] == t["from"] and x in index]
        for cid in sorted(subtree):
            m = meta[cid]
            if m["pathway"] in ("", "?") or m["pathway"] == t["from"] or cid not in index:
                continue
            i = index[cid]
            d_conf = distances(matrix, i, [index[x] for x in conflict])
            k = int(np.argmin(d_conf)) if len(d_conf) else None
            congeners = [x for x in by_genus.get((m["family"], m["genus"]), [])
                         if x not in subtree and m["genus"]]
            d_cong = distances(matrix, i, [index[x] for x in congeners])
            conspecifics = [x for x in by_species.get(m.get("species"), []) if x not in subtree]
            d_spec = distances(matrix, i, [index[x] for x in conspecifics])
            conf_d = float(d_conf[k]) if k is not None else None
            cong_d = float(d_cong.min()) if len(d_cong) else None
            spec_d = float(d_spec.min()) if len(d_spec) else None
            closest = None
            if cong_d is not None and (conf_d is None or cong_d <= conf_d):
                closest = index[congeners[int(np.argmin(d_cong))]]
            elif k is not None:
                closest = index[conflict[k]]
            wdiff, total = window_diffs(matrix, i, closest, window) if closest is not None else (0, 0)
            other = conflict[k] if k is not None else ""
            lca = lca_rank(tax, tax.resolve_id(m["taxid"]) if tax else "",
                           tax.resolve_id(meta[other]["taxid"]) if tax and other else "")
            evidence = []
            if conf_d is not None and conf_d <= identity:
                if len(congeners) >= min_congeners and cong_d >= max(genus_gap, 3 * conf_d):
                    evidence.append("misidentified_genus")
                if lca in DISTANT_LCA:
                    evidence.append("misidentified_lineage")
            if (conf_d is not None and conf_d <= species_identity and spec_d is not None
                    and spec_d >= max(genus_gap, 3 * conf_d)):
                evidence.append("misidentified_species")
            if len(congeners) >= min_congeners and cong_d >= far:
                evidence.append("divergent_from_genus")
            if wdiff >= min_window_diffs and 2 * wdiff >= total:
                evidence.append("corrupted_sequence")
            if evidence:
                action = "blank"
            elif conf_d is not None and conf_d <= identity:
                action = "review"
            else:
                action = "keep"
            terminal = nodes[cid]["node_attrs"]["div"] - nodes[parent[cid]]["node_attrs"]["div"]
            rows.append({
                "candidate_id": cid, "action": action, "evidence": ";".join(evidence),
                "organism": m["organism"], "genus": m["genus"], "family": m["family"],
                "label": m["pathway"], "basis": m["pathway_basis"], "parent_state": t["from"],
                "transition_tips": t["n_tips"], "terminal_branch": round(terminal, 4),
                "nearest_conflict": other,
                "nearest_conflict_organism": meta[other]["organism"] if other else "",
                "conflict_distance": "" if conf_d is None else round(conf_d, 4),
                "conflict_lca": lca, "congeners": len(congeners),
                "congener_distance": "" if cong_d is None else round(cong_d, 4),
                "conspecifics": len(conspecifics),
                "conspecific_distance": "" if spec_d is None else round(spec_d, 4),
                "window_diffs": wdiff,
            })
    order = {"blank": 0, "review": 1, "keep": 2}
    return sorted(rows, key=lambda r: (order[r["action"]], r["family"], r["organism"]))


def suspect_rule(row):
    """A curated.tsv accession rule withholding this tip's label."""
    accession = row["candidate_id"].rsplit("_cds", 1)[0]
    reason = {"misidentified_genus": "sequence sits with another genus",
              "misidentified_lineage": "sequence nearly identical to another subfamily or family",
              "misidentified_species": "sequence far from every other specimen of its species",
              "divergent_from_genus": "sequence far from every congener",
              "corrupted_sequence": "clustered errors misplace it"}
    because = "; ".join(reason[e] for e in row["evidence"].split(";"))
    detail = (f"{row['organism']} labelled {row['label']}: {because}; "
              f"p={row['conflict_distance']} to {row['parent_state']} "
              f"{row['nearest_conflict_organism']}, p={row['congener_distance'] or 'n/a'} to own genus, "
              f"p={row.get('conspecific_distance') or 'n/a'} to own species, "
              f"{row['window_diffs']} diffs in 30 nt")
    return [accession, "accession", "", "suspect", "", "flagpathway", detail]


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--auspice", required=True)
    p.add_argument("--transitions", required=True)
    p.add_argument("--tip-metadata", required=True)
    p.add_argument("--alignment", required=True)
    p.add_argument("--taxdump", help="NCBI new_taxdump.tar.gz, for the subfamily test")
    p.add_argument("--max-transition-tips", type=int, default=5)
    p.add_argument("--neighbourhood", type=int, default=200)
    p.add_argument("--identity", type=float, default=0.003)
    p.add_argument("--genus-gap", type=float, default=0.01)
    p.add_argument("--min-congeners", type=int, default=3)
    p.add_argument("--far", type=float, default=0.05)
    p.add_argument("--window-nt", type=int, default=30)
    p.add_argument("--window-diffs", type=int, default=6)
    p.add_argument("--species-identity", type=float, default=0.006)
    p.add_argument("--output", required=True)
    p.add_argument("--write-curated", help="also write curated.tsv rows for the 'blank' tips")
    args = p.parse_args()

    with open(args.auspice) as handle:
        dataset = json.load(handle)
    with open(args.transitions) as handle:
        transitions = list(csv.DictReader(handle, delimiter="\t"))
    with open(args.tip_metadata) as handle:
        meta = {r["candidate_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    index, matrix = read_alignment(args.alignment)
    rows = flag(dataset, transitions, meta, index, matrix, load_taxonomy(args.taxdump),
                args.max_transition_tips, args.neighbourhood, args.identity, args.genus_gap,
                args.min_congeners, args.far, args.window_nt, args.window_diffs,
                args.species_identity)
    with open(args.output, "w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
    if args.write_curated:
        with open(args.write_curated, "w") as handle:
            for row in rows:
                if row["action"] == "blank":
                    handle.write("\t".join(suspect_rule(row)) + "\n")
    counts = {a: sum(r["action"] == a for r in rows) for a in ("blank", "review", "keep")}
    print(f"Examined {len(rows)} tips in transitions of <= {args.max_transition_tips} tips: "
          f"{counts}", file=sys.stderr)


if __name__ == "__main__":
    main()
