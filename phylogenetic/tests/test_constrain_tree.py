"""
Tests for the IQ-TREE -g start tree and split check.

Guards against: a start tree that misses a split or is not bifurcating (IQ-TREE refuses both),
edits to a tree that already satisfies the constraints, losing tips, a split present only on
the complement side (the tree rooted inside a clade) being reported missing, nondeterministic
resolution, and constraint tips absent from the tree.
"""

import json
import os
import subprocess
import sys

from Bio import Phylo

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts",
                      "constrain_tree.py")


def run(tmp_path, tree, constraints, *extra):
    (tmp_path / "in.nwk").write_text(tree)
    (tmp_path / "cons.nwk").write_text(constraints)
    args = [sys.executable, SCRIPT, "--tree", str(tmp_path / "in.nwk"),
            "--constraint-tree", str(tmp_path / "cons.nwk"),
            "--report", str(tmp_path / "report.json"), *extra]
    if "--check" not in extra:
        args += ["--output", str(tmp_path / "out.nwk")]
    result = subprocess.run(args, capture_output=True, text=True)
    report = json.loads((tmp_path / "report.json").read_text()) \
        if (tmp_path / "report.json").exists() else None
    return result, report


def clades(path):
    tree = Phylo.read(str(path), "newick")
    return tree, [frozenset(t.name for t in c.get_terminals()) for c in tree.find_clades()]


def test_conflicting_tree_becomes_a_bifurcating_start_with_every_split(tmp_path):
    # B sits with free X and A with D: both conflict with (A,B) and with (C,D)
    tree = "(((A:1,D:1):1,(B:1,X:1):1):1,(C:1,E:1):1,F:1);"
    result, report = run(tmp_path, tree, "((A,B),(C,D),E,F);")
    assert result.returncode == 0, result.stderr
    assert report["splits_missing"] == 0 and report["inserted_clades"] >= 1
    out, cl = clades(tmp_path / "out.nwk")
    assert {t.name for t in out.get_terminals()} == set("ABCDEFX")
    assert all(len(c.clades) == 2 for c in out.get_nonterminals())
    restricted = {c - {"X"} for c in cl}
    assert frozenset("AB") in restricted and frozenset("CD") in restricted
    check, _ = run(tmp_path, (tmp_path / "out.nwk").read_text(), "((A,B),(C,D),E,F);", "--check")
    assert check.returncode == 0


def test_compatible_tree_is_left_alone(tmp_path):
    tree = "(((A:1,B:1):1,X:1):1,((C:1,D:1):1,E:1):1,F:1);"
    result, report = run(tmp_path, tree, "((A,B),(C,D),E,F);")
    assert result.returncode == 0, result.stderr
    assert report["contracted_edges"] == 0 and report["inserted_clades"] == 0
    assert report["polytomy_resolutions"] == 0


def test_check_fails_on_a_missing_split_and_accepts_the_complement_side(tmp_path):
    result, report = run(tmp_path, "((A,C),(B,D),E,F);", "((A,B),(C,D),E,F);", "--check")
    assert result.returncode != 0 and report["splits_missing"] == 2
    # rooted inside the (A,B,C) clade: the split shows as the clade (D,E) on the other side
    result, report = run(tmp_path, "((A,(D,E)),(B,C));", "((A,B,C),D,E);", "--check")
    assert result.returncode == 0 and report["splits_missing"] == 0


def test_resolution_is_seeded(tmp_path):
    tree = "((A:1,C:1,B:1,D:1,G:1,H:1):1,E:1,F:1);"
    outs = []
    for _ in range(2):
        result, _ = run(tmp_path, tree, "((A,B),(C,D),E,F);", "--seed", "7")
        assert result.returncode == 0, result.stderr
        outs.append((tmp_path / "out.nwk").read_text())
    assert outs[0] == outs[1]


def test_constraint_tip_missing_from_tree_fails(tmp_path):
    result, _ = run(tmp_path, "((A,B),C,D);", "((A,B),(C,Z),D);")
    assert result.returncode != 0 and "not in" in result.stderr


def test_empty_constraint_tree_only_resolves_polytomies(tmp_path):
    result, report = run(tmp_path, "((A:1,B:1,C:1):1,D:1,E:1);", "")
    assert result.returncode == 0, result.stderr
    assert report["splits"] == 0 and report["polytomy_resolutions"] == 2
    out, _ = clades(tmp_path / "out.nwk")
    assert all(len(c.clades) == 2 for c in out.get_nonterminals())
