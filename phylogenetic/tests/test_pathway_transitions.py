"""
Tests for pathway_transitions.py on a toy tree with known origins.

Guards against: miscounting origins of C4 (a branch into C4 from any other state), losing a
reversal, attributing C4 tips to the wrong origin, and conflating origins that rest on
species- or genus-level labels with those that only follow NCBI lineages.
"""

import pathway_transitions


def tip(name, value):
    return {"name": name, "node_attrs": {"pathway": {"value": value, "confidence": {value: 1.0}}}}


def inner(name, value, children, confidence=0.9):
    return {"name": name, "children": children,
            "node_attrs": {"pathway": {"value": value, "confidence": {value: confidence}}}}


# root C3; N1 is an origin of C4 holding a reversal (N2 -> C3) and two C4 tips of one
# lineage; N3 is a second origin; t6 is a C4 tip whose own branch is the origin
TREE = inner("root", "C3", [
    inner("N1", "C4", [tip("t1", "C4"), tip("t2", "C4"),
                       inner("N2", "C3", [tip("t3", "C3"), tip("t4", "C3")])]),
    inner("N3", "C4", [tip("t5", "C4"), tip("t7", "C4")]),
    tip("t6", "C4"),
    tip("t8", "CAM"),
])
TIPS = {
    "t1": {"observed": "C4", "basis": "genus", "lineage": "Andropogoneae", "family": "Poaceae"},
    "t2": {"observed": "C4", "basis": "lineage", "lineage": "Andropogoneae", "family": "Poaceae"},
    "t3": {"observed": "C3", "basis": "default", "lineage": "", "family": "Poaceae"},
    "t4": {"observed": "", "basis": "unresolved", "lineage": "", "family": "Poaceae"},
    "t5": {"observed": "C4", "basis": "lineage", "lineage": "Chloridoideae", "family": "Poaceae"},
    "t7": {"observed": "C4", "basis": "lineage", "lineage": "Andropogoneae", "family": "Poaceae"},
    "t6": {"observed": "C4", "basis": "species", "lineage": "Flaveria", "family": "Asteraceae"},
    "t8": {"observed": "CAM", "basis": "genus", "lineage": "", "family": "Crassulaceae"},
}


def test_origins_reversals_and_lineages():
    transitions, summary = pathway_transitions.summarize({"tree": TREE}, TIPS, "pathway")
    assert summary["transitions"] == {"C3": {"C4": 3, "CAM": 1}, "C4": {"C3": 1}}
    assert summary["c4_origins"] == 3
    assert summary["c4_origins_by_basis"] == {"direct": 2, "lineage": 1}
    assert summary["lineages_sampled"] == 3
    assert summary["lineages_split"] == {"Andropogoneae": 2}
    assert summary["origins_merging_lineages"] == {"N3": ["Andropogoneae", "Chloridoideae"]}
    assert summary["observed_c4_tips_without_origin"] == 0
    n1 = next(t for t in transitions if t["node"] == "N1")
    assert n1["n_tips"] == 4 and n1["n_observed_c4"] == 2 and n1["n_observed_c3"] == 1
    assert n1["lineages"] == "Andropogoneae:2"
    assert n1["family"] == "Poaceae"
    assert summary["internal_node_states"] == {"C3": 2, "C4": 2}
