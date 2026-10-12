#!/usr/bin/env python3
"""
Report the photosynthetic pathway transitions in the validated Auspice JSON.

Every branch whose reconstructed pathway differs from its parent's is listed, with the
child's confidence, its tips, and the observed labels below it. An origin of C4 is a branch
into C4 from any other state; each observed C4 tip belongs to its nearest such branch.

The summary compares origins with the independent lineages the labels name
(pathway_lineage, from Sage 2016). One sampled lineage should ideally give one origin, so
a lineage split across several origins (or an origin merging lineages) points at tree error,
label error or a real reversal. Lineage- and default-level labels follow NCBI clades and so
partly build that agreement in; origins are therefore also counted by how their tips were
labelled ('direct' when any tip has an accession, species or genus label).

Usage:
    python pathway_transitions.py --auspice auspice/rubisco-nt-full_rbcL.json \
        --tip-metadata results/rbcL/tip_metadata.tsv --trait pathway \
        --transitions results/rbcL/qc/pathway_transitions.tsv \
        --summary results/rbcL/qc/pathway_summary.json
"""

import argparse
import json
import os
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

DIRECT = {"accession", "species", "genus"}
COLUMNS = ["parent", "node", "from", "to", "confidence", "n_tips", "n_observed_c4",
           "n_observed_c3", "family", "lineages", "bases"]


def read_tips(path: str, trait: str) -> dict:
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle]
    return {row["candidate_id"]: {
        "observed": "" if row[trait] == "?" else row[trait],
        "basis": row.get(f"{trait}_basis", ""),
        "lineage": row.get(f"{trait}_lineage", ""),
        "family": row.get("family", ""),
    } for row in rows}


def walk(root):
    """(node, parent) pairs, parents first."""
    stack = [(root, None)]
    while stack:
        node, parent = stack.pop()
        yield node, parent
        stack.extend((child, node) for child in node.get("children", []))


def tip_names(node) -> list:
    return [n["name"] for n, _ in walk(node) if not n.get("children")]


def state(node, trait):
    attr = node.get("node_attrs", {}).get(trait, {})
    return attr.get("value", ""), max(attr.get("confidence", {}).values(), default=None)


def summarize(dataset: dict, tips: dict, trait: str):
    root = dataset["tree"]
    order = list(walk(root))
    parent_of = {id(node): parent for node, parent in order}

    transitions, entries_into_c4 = [], set()
    for node, parent in order:
        if parent is None:
            continue
        child_state, confidence = state(node, trait)
        parent_state, _ = state(parent, trait)
        if child_state == parent_state:
            continue
        names = tip_names(node)
        observed = [tips[n] for n in names if n in tips and tips[n]["observed"]]
        c4 = [t for t in observed if t["observed"] == "C4"]
        families = Counter(tips[n]["family"] for n in names if n in tips)
        transitions.append({
            "parent": parent["name"], "node": node["name"], "from": parent_state,
            "to": child_state, "confidence": "" if confidence is None else round(confidence, 3),
            "n_tips": len(names), "n_observed_c4": len(c4),
            "n_observed_c3": sum(t["observed"] == "C3" for t in observed),
            "family": families.most_common(1)[0][0] if families else "",
            "lineages": ";".join(f"{k}:{v}" for k, v in Counter(
                t["lineage"] for t in c4 if t["lineage"]).most_common()),
            "bases": ";".join(f"{k}:{v}" for k, v in Counter(t["basis"] for t in c4).most_common()),
        })
        if child_state == "C4":
            entries_into_c4.add(id(node))

    # each observed C4 tip belongs to its nearest branch into C4
    origin_tips = defaultdict(list)
    unattached = 0
    names = {id(node): node["name"] for node, _ in order}
    for node, _ in order:
        if node.get("children") or tips.get(node["name"], {}).get("observed") != "C4":
            continue
        current = node
        while current is not None and id(current) not in entries_into_c4:
            current = parent_of[id(current)]
        if current is None:
            unattached += 1
        else:
            origin_tips[names[id(current)]].append(tips[node["name"]])

    lineage_origins = defaultdict(set)
    origin_lineages = {}
    origin_class = Counter()
    for origin, members in origin_tips.items():
        lineages = {t["lineage"] for t in members if t["lineage"]}
        origin_lineages[origin] = sorted(lineages)
        for lineage in lineages:
            lineage_origins[lineage].add(origin)
        origin_class["direct" if any(t["basis"] in DIRECT for t in members) else "lineage"] += 1

    matrix = defaultdict(Counter)
    for t in transitions:
        matrix[t["from"]][t["to"]] += 1
    internal_states = Counter(state(node, trait)[0] for node, _ in order if node.get("children"))
    confidences = [t["confidence"] for t in transitions if t["confidence"] != ""]
    summary = {
        "trait": trait,
        "tips": sum(1 for node, _ in order if not node.get("children")),
        "internal_node_states": dict(internal_states.most_common()),
        "observed_tip_states": dict(Counter(t["observed"] or "missing"
                                            for t in tips.values()).most_common()),
        "transitions": {k: dict(v) for k, v in sorted(matrix.items())},
        "n_transitions": len(transitions),
        "transition_confidence_median": round(statistics.median(confidences), 3)
        if confidences else None,
        "c4_origins": len(entries_into_c4),
        "c4_origins_with_observed_c4_tips": len(origin_tips),
        "c4_origins_by_basis": dict(origin_class),
        "observed_c4_tips_without_origin": unattached,
        "lineages_sampled": len({t["lineage"] for t in tips.values()
                                 if t["observed"] == "C4" and t["lineage"]}),
        "lineages_split": {lineage: len(origins) for lineage, origins
                           in sorted(lineage_origins.items()) if len(origins) > 1},
        "origins_merging_lineages": {origin: lineages for origin, lineages
                                     in sorted(origin_lineages.items()) if len(lineages) > 1},
        "origins_per_lineage": {lineage: len(origins) for lineage, origins
                                in sorted(lineage_origins.items())},
    }
    return transitions, summary


def main():
    parser = argparse.ArgumentParser(description="Pathway transitions in the Auspice JSON")
    parser.add_argument("--auspice", required=True)
    parser.add_argument("--tip-metadata", required=True)
    parser.add_argument("--trait", default="pathway")
    parser.add_argument("--transitions", required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()

    with open(args.auspice) as handle:
        dataset = json.load(handle)
    transitions, summary = summarize(dataset, read_tips(args.tip_metadata, args.trait),
                                     args.trait)
    Path(args.transitions).parent.mkdir(parents=True, exist_ok=True)
    tmp = f"{args.transitions}.tmp"
    with open(tmp, "w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in sorted(transitions, key=lambda r: (r["from"], r["to"], -r["n_tips"])):
            handle.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
    os.replace(tmp, args.transitions)
    Path(f"{args.summary}.tmp").write_text(json.dumps(summary, indent=2) + "\n")
    os.replace(f"{args.summary}.tmp", args.summary)
    print(json.dumps({k: summary[k] for k in ("transitions", "c4_origins", "c4_origins_by_basis",
                                              "lineages_sampled")}), file=sys.stderr)


if __name__ == "__main__":
    main()
