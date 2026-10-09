"""
Tests for codon-harmonised node data built from reconstructed sequences.

Guards against: a partly-gapped codon surviving at an internal node (the pilot root had
GG- and TT- codons from TreeTime's per-column gap state), a base being invented to fill
one, tips that do not rebuild to their aligned rows (overhang gaps included), and
ambiguity codes at tips turning into mutation tokens.
"""

import json
import os
import subprocess
import sys

import sequences_to_node_data as s2n

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts",
                      "sequences_to_node_data.py")


def test_partly_gapped_codons_become_whole_gaps():
    seq, changed = s2n.harmonise_codon_gaps("ATGGG-TT----AAA")
    assert seq == "ATG---------AAA"
    assert changed == 2


def test_diff_skips_ambiguous_child_positions():
    assert s2n.diff("ATGGCA", "ATGNCT") == ["A6T"]
    assert s2n.diff("ATGGCA", "---GCA") == ["A1-", "T2-", "G3-"]


def run(tmp_path, ancestral, alignment, newick):
    (tmp_path / "tree.nwk").write_text(newick)
    (tmp_path / "anc.fasta").write_text("".join(f">{k}\n{v}\n" for k, v in ancestral.items()))
    (tmp_path / "aln.fasta").write_text("".join(f">{k}\n{v}\n" for k, v in alignment.items()))
    result = subprocess.run(
        [sys.executable, SCRIPT, "--tree", str(tmp_path / "tree.nwk"),
         "--ancestral", str(tmp_path / "anc.fasta"), "--alignment", str(tmp_path / "aln.fasta"),
         "--output", str(tmp_path / "out.json"), "--harmonised", str(tmp_path / "harm.fasta"),
         "--stats", str(tmp_path / "stats.json")],
        capture_output=True, text=True)
    return result


def test_end_to_end_tree(tmp_path):
    newick = "((A:0.1,B:0.1)NODE_0000001:0.1,C:0.1)NODE_0000000;"
    ancestral = {"NODE_0000000": "ATGGC-AAA", "NODE_0000001": "ATGACAAAA",
                 "A": "IGNORED", "B": "IGNORED", "C": "IGNORED"}
    alignment = {"A": "ATGACAAAG", "B": "---ACAAAA", "C": "ATGGCAAAN"}
    result = run(tmp_path, ancestral, alignment, newick)
    assert result.returncode == 0, result.stderr
    out = json.loads((tmp_path / "out.json").read_text())
    assert out["reference"]["nuc"] == "ATG---AAA"                  # GC- harmonised to ---
    nodes = out["nodes"]
    assert nodes["NODE_0000001"]["muts"] == ["-4A", "-5C", "-6A"]
    assert nodes["A"]["muts"] == ["A9G"]
    assert nodes["B"]["muts"] == ["A1-", "T2-", "G3-"]             # overhang rebuilt as gaps
    assert nodes["C"]["muts"] == ["-4G", "-5C", "-6A"]             # N at 9 gives no token
    stats = json.loads((tmp_path / "stats.json").read_text())
    assert stats["root_codons_changed"] == 1


def test_missing_tip_or_node_fails(tmp_path):
    newick = "((A:0.1,B:0.1)NODE_0000001:0.1,C:0.1)NODE_0000000;"
    ancestral = {"NODE_0000000": "ATGGCAAAA", "NODE_0000001": "ATGACAAAA"}
    result = run(tmp_path, ancestral, {"A": "ATGACAAAG", "B": "ATGACAAAA"}, newick)
    assert result.returncode != 0 and "tips missing" in result.stderr
    result = run(tmp_path, {"NODE_0000000": "ATGGCAAAA"},
                 {"A": "ATGACAAAG", "B": "ATGACAAAA", "C": "ATGGCAAAA"}, newick)
    assert result.returncode != 0 and "internal nodes missing" in result.stderr
