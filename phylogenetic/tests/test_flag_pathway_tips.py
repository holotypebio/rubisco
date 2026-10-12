"""
Tests for flag_pathway_tips.py, the review that proposes 'suspect' pathway labels.

Guards against: blanking a correct label only because rbcL cannot separate close relatives,
missing a sequence that sits with another genus, mistaking divergence spread along the gene for
a corrupted read, and missing a clustered bad read end.
"""

import numpy as np

import flag_pathway_tips as fpt

L = 120
BASE = "ACGT" * (L // 4)


def mutate(seq, positions):
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    s = list(seq)
    for p in positions:
        s[p] = swap[s[p]]
    return "".join(s)


def tip(name, value):
    return {"name": name, "node_attrs": {"div": 0.1, "pathway": {"value": value}}}


def inner(name, value, children):
    return {"name": name, "children": children, "node_attrs": {"div": 0.0, "pathway": {"value": value}}}


def run(seqs, meta, transitions, tree, **kw):
    names = list(seqs)
    index = {n: i for i, n in enumerate(names)}
    matrix = fpt.CODE[np.frombuffer("".join(seqs[n] for n in names).encode(), dtype=np.uint8)
                      ].reshape(len(names), -1)
    rows = fpt.flag({"tree": tree}, transitions, meta, index, matrix, None,
                    neighbourhood=2, identity=0.02, genus_gap=0.05, min_congeners=2,
                    window=10, min_window_diffs=4, **kw)
    return {r["candidate_id"]: r for r in rows}


def row(genus, pathway, basis="genus", family="Poaceae"):
    return {"organism": f"{genus} x", "genus": genus, "family": family, "pathway": pathway,
            "pathway_basis": basis, "taxid": ""}


def test_misidentified_corrupted_and_unresolvable_tips():
    c4 = BASE
    seqs = {
        "c4a": c4, "c4b": mutate(c4, [5]),
        "mis": mutate(c4, [7]),                                  # 1 diff from C4 relatives
        "p1": mutate(c4, range(0, 120, 6)), "p2": mutate(c4, range(1, 120, 6)),   # its genus: far
        "bad": mutate(c4, [100, 101, 102, 103, 104, 105]),       # clustered tail
        "b1": c4, "b2": mutate(c4, [3]),
        "ok": mutate(c4, [9]),                                   # close C3 relative, own genus close
        "o1": mutate(c4, [9, 11]), "o2": mutate(c4, [9, 13]),
    }
    meta = {"c4a": row("Zea", "C4"), "c4b": row("Zea", "C4"), "mis": row("Phragmites", "C3"),
            "p1": row("Phragmites", "C3"), "p2": row("Phragmites", "C3"),
            "bad": row("Oplismenus", "C3"), "b1": row("Oplismenus", "C3"),
            "b2": row("Oplismenus", "C3"), "ok": row("Cyperus", "C3"),
            "o1": row("Cyperus", "C3"), "o2": row("Cyperus", "C3")}
    tree = inner("root", "C4", [tip("c4a", "C4"), tip("c4b", "C4"), tip("mis", "C3"),
                                tip("bad", "C3"), tip("ok", "C3"),
                                inner("P", "C3", [tip("p1", "C3"), tip("p2", "C3")]),
                                inner("B", "C3", [tip("b1", "C3"), tip("b2", "C3")]),
                                inner("O", "C3", [tip("o1", "C3"), tip("o2", "C3")])])
    transitions = [{"node": n, "from": "C4", "to": "C3", "n_tips": "1"} for n in ("mis", "bad", "ok")]
    out = run(seqs, meta, transitions, tree)
    assert out["mis"]["action"] == "blank" and "misidentified_genus" in out["mis"]["evidence"]
    assert out["bad"]["action"] == "blank" and "corrupted_sequence" in out["bad"]["evidence"]
    assert out["ok"]["action"] == "review" and out["ok"]["evidence"] == ""


def test_spread_divergence_is_not_a_corrupted_read():
    assert fpt.window_diffs(fpt.CODE[np.frombuffer((BASE + mutate(BASE, range(0, 120, 10))).encode(),
                                                   dtype=np.uint8)].reshape(2, -1), 1, 0, 10) == (1, 12)


def test_suspect_rule_is_a_curated_accession_row():
    r = {"candidate_id": "AJ746274.1_cds2", "organism": "Phragmites sp.", "label": "C3",
         "evidence": "misidentified_genus", "conflict_distance": 0.0014, "parent_state": "C4",
         "nearest_conflict_organism": "Neyraudia reynaudiana", "congener_distance": 0.0288,
         "window_diffs": 2}
    rule = fpt.suspect_rule(r)
    assert rule[:4] == ["AJ746274.1", "accession", "", "suspect"]
    assert "Neyraudia reynaudiana" in rule[6] and "\t" not in rule[6] and '"' not in rule[6]
