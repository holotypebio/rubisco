"""
Tests for rooting between Chlorophyta and Streptophyta.

Guards against: choosing an edge that splits the wrong groups, the Bio.Phylo
root_with_outgroup bug (an outgroup that is a direct child of the old root gets the wrong
edge length), neutral tips steering the root, nondeterministic ties, recursion on deep
trees, and silently rooting a tree whose labels disagree badly with its topology.
"""

import json
import os
import subprocess
import sys

import pytest

import root_tree
from Bio import Phylo
from io import StringIO

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts", "root_tree.py")


def parse(newick):
    return root_tree.from_biopython(Phylo.read(StringIO(newick), "newick"))


def leaf_distances(tree):
    """Pairwise tip-to-tip path lengths (an unrooted invariant)."""
    depth = {tree.root: 0.0}
    for v in tree.preorder()[1:]:
        depth[v] = depth[tree.parent[v]] + tree.bl[v]
    tips = [v for v in tree.preorder() if tree.is_tip(v)]

    def ancestors(v):
        out = []
        while v is not None:
            out.append(v)
            v = tree.parent[v]
        return out

    dist = {}
    for i, a in enumerate(tips):
        anc_a = ancestors(a)
        set_a = set(anc_a)
        for b in tips[i + 1:]:
            lca = next(x for x in ancestors(b) if x in set_a)
            dist[frozenset((tree.name[a], tree.name[b]))] = round(depth[a] + depth[b] - 2 * depth[lca], 9)
    return dist


def run(tmp_path, newick, groups, extra=()):
    (tmp_path / "tree.nwk").write_text(newick)
    (tmp_path / "meta.tsv").write_text(
        "candidate_id\tphylum\tclade\n" + "".join(f"{k}\t{v}\tx\n" for k, v in groups.items()))
    out = tmp_path / "rooted.nwk"
    result = subprocess.run(
        [sys.executable, SCRIPT, "--tree", str(tmp_path / "tree.nwk"),
         "--metadata", str(tmp_path / "meta.tsv"), "--output", str(out),
         "--report", str(tmp_path / "report.json"), "--misplaced", str(tmp_path / "mis.tsv"),
         *extra],
        capture_output=True, text=True)
    report = json.loads((tmp_path / "report.json").read_text()) if (tmp_path / "report.json").exists() else None
    return result, out, report


def root_split(newick_path):
    tree = Phylo.read(str(newick_path), "newick")
    return [sorted(t.name for t in clade.get_terminals()) for clade in tree.root.clades]


GROUPS = {"c1": "Chlorophyta", "c2": "Chlorophyta", "s1": "Streptophyta", "s2": "Streptophyta",
          "s3": "Streptophyta"}


def test_roots_on_the_separating_edge(tmp_path):
    newick = "((c1:0.1,c2:0.1):0.2,s1:0.3,(s2:0.1,s3:0.1):0.2);"
    result, out, report = run(tmp_path, newick, GROUPS)
    assert result.returncode == 0, result.stderr
    assert sorted(root_split(out)) == [["c1", "c2"], ["s1", "s2", "s3"]]
    assert report["misplaced_tips"] == 0


def test_outgroup_child_of_old_root_keeps_path_lengths(tmp_path):
    """The case Bio.Phylo gets wrong: the outgroup hangs directly off the old root."""
    newick = "((c1:0.1,c2:0.1):0.4,s1:0.3,(s2:0.1,s3:0.1):0.2);"
    before = leaf_distances(parse(newick))
    result, out, _ = run(tmp_path, newick, GROUPS)
    assert result.returncode == 0, result.stderr
    after = leaf_distances(parse(out.read_text()))
    assert after == before
    rooted = Phylo.read(str(out), "newick")
    assert sorted(c.branch_length for c in rooted.root.clades) == [0.2, 0.2]   # split 0.4 in half


def test_reroot_deep_in_tree_preserves_path_lengths(tmp_path):
    newick = "(s1:0.1,(s2:0.2,(s3:0.1,(c1:0.05,c2:0.07):0.3):0.15):0.25);"
    before = leaf_distances(parse(newick))
    result, out, _ = run(tmp_path, newick, GROUPS)
    assert result.returncode == 0, result.stderr
    assert leaf_distances(parse(out.read_text())) == before
    assert sorted(root_split(out)) == [["c1", "c2"], ["s1", "s2", "s3"]]


def test_neutral_tips_do_not_steer_the_root(tmp_path):
    groups = dict(GROUPS, p1="Prasinodermophyta", u1="")
    newick = "(((c1:0.1,c2:0.1):0.1,p1:0.2):0.2,s1:0.3,(s2:0.1,(s3:0.1,u1:0.1):0.1):0.2);"
    result, out, report = run(tmp_path, newick, groups)
    assert result.returncode == 0, result.stderr
    assert report["misplaced_tips"] == 0
    assert report["neutral_tip_placement"]["Prasinodermophyta"] == {"outgroup": 1, "ingroup": 0}
    assert report["neutral_tip_placement"]["(empty)"] == {"outgroup": 0, "ingroup": 1}


def test_misplaced_tips_are_reported_and_can_fail(tmp_path):
    groups = dict(GROUPS, c3="Chlorophyta")
    newick = "((c1:0.1,c2:0.1):0.2,s1:0.3,(s2:0.1,(s3:0.1,c3:0.1):0.1):0.2);"
    result, out, report = run(tmp_path, newick, groups, extra=["--max-misplaced-frac", "0.5"])
    assert result.returncode == 0, result.stderr
    assert report["misplaced_tips"] == 1
    assert "c3\tChlorophyta\tingroup" in (tmp_path / "mis.tsv").read_text()
    out.unlink()
    result, out, report = run(tmp_path, newick, groups, extra=["--max-misplaced-frac", "0.1"])
    assert result.returncode != 0 and not out.exists()


def test_short_internal_branches_collapse_to_polytomies():
    tree = parse("((a:0.1,(b:0.1,c:0.1):0.0000001):0.2,d:0.3);")
    assert root_tree.collapse_short_branches(tree, 1e-6) == 1
    (abc,) = [v for v in tree.children[tree.root] if not tree.is_tip(v)]
    assert sorted(tree.name[c] for c in tree.children[abc]) == ["a", "b", "c"]
    b = next(v for v in tree.preorder() if tree.name[v] == "b")
    assert tree.bl[b] == pytest.approx(0.1000001)


def test_branches_at_the_floor_collapse_unless_they_carry_a_constraint_split(tmp_path):
    # IQ-TREE writes unresolved branches at exactly 1e-6; (a,b) is a constraint split
    tree = parse("(((a:0.1,b:0.1):0.000001,(c:0.1,d:0.1):0.000001):0.2,e:0.3);")
    (tmp_path / "cons.nwk").write_text("((a,b),c,d,e);")
    keep = root_tree.constraint_edges(tree, str(tmp_path / "cons.nwk"))
    assert [sorted(tree.name[t] for t in root_tree.subtree_tips(tree, v)) for v in keep] \
        == [["a", "b"]]
    assert root_tree.collapse_short_branches(tree, 1e-6, keep) == 1
    (abcd,) = [v for v in tree.children[tree.root] if not tree.is_tip(v)]
    assert sorted(len(root_tree.subtree_tips(tree, c)) for c in tree.children[abcd]) == [1, 1, 2]


def test_ties_are_deterministic(tmp_path):
    newick = "((c1:0.1,c2:0.1):0.2,(s1:0.1,s2:0.1):0.2,s3:0.3);"
    outputs = []
    for _ in range(3):
        result, out, _ = run(tmp_path, newick, GROUPS)
        assert result.returncode == 0
        outputs.append(out.read_text())
        out.unlink()
    assert len(set(outputs)) == 1


def test_deep_caterpillar_does_not_recurse():
    n = 20000
    newick = "c0:0.1"
    for i in range(1, n):
        newick = f"({newick},s{i}:0.1):0.01"
    tree = parse(f"({newick},c_out:0.1);")
    groups = {"c0": "Chlorophyta", "c_out": "Chlorophyta"}
    groups.update({f"s{i}": "Streptophyta" for i in range(1, n)})
    out_count, in_count = root_tree.label_counts(tree, groups, {"Chlorophyta"}, {"Streptophyta"})
    v, _, misplaced = root_tree.best_edge(tree, out_count, in_count)
    root_tree.reroot_on_edge(tree, v)
    assert root_tree.to_newick(tree).endswith(";\n")
    assert misplaced == 1
