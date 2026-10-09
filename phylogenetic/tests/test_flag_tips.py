"""
Tests for the exclusion rules applied between builds.

Guards against: excluding fast-evolving algae for being algae (their long branches are
mostly biology), letting a slow-evolving land plant with an implausibly long branch stay,
and missing a tip the rooting step placed on the wrong side of the root.
"""

from flag_tips import flag, terminal_branches


def tree():
    return {"tree": {"name": "root", "node_attrs": {"div": 0.0}, "children": [
        {"name": "land_long", "node_attrs": {"div": 0.7}},
        {"name": "inner", "node_attrs": {"div": 0.1}, "children": [
            {"name": "alga_long", "node_attrs": {"div": 1.3}},
            {"name": "land_short", "node_attrs": {"div": 0.2}},
            {"name": "wrong_side", "node_attrs": {"div": 0.15}},
        ]},
    ]}}


METADATA = {"land_long": {"clade": "angiosperms"}, "alga_long": {"clade": "chlorophytes"},
            "land_short": {"clade": "mosses"}, "wrong_side": {"clade": "chlorophytes"}}


def test_terminal_branches_are_div_differences():
    tips = {name: round(t, 6) for name, t, _ in terminal_branches(tree())}
    assert tips == {"land_long": 0.7, "alga_long": 1.2, "land_short": 0.1, "wrong_side": 0.05}


def test_rules():
    rows = flag(terminal_branches(tree()), {"wrong_side"}, METADATA, 0.5, 1.0)
    decisions = {r["candidate_id"]: (r["action"], r["reason"]) for r in rows}
    assert decisions == {
        "land_long": ("exclude", "land_plant_long_terminal_branch"),
        "wrong_side": ("exclude", "misplaced_across_root"),
        "alga_long": ("keep", "algal_long_terminal_branch"),
    }
