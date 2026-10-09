"""
Tests for completeness-aware overhang masking.

Guards against the two failure modes measured on rbcL: treating a complete CDS's absent
tail or upstream-start extension as unobserved (imputed into ancestors, where it produced
chimeric stop codons), and treating a partial CDS's unobserved end as a real gap (internal
nodes lose those codons).
"""

import os
import subprocess
import sys

from mask_overhangs import mask

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts", "mask_overhangs.py")


def test_partial_ends_become_missing_and_complete_ends_stay_gaps():
    seq = "---ATGGCA---"
    assert mask(seq, True, True)[0] == "NNNATGGCANNN"
    assert mask(seq, False, False)[0] == seq
    assert mask(seq, True, False)[0] == "NNNATGGCA---"
    assert mask(seq, False, True)[0] == "---ATGGCANNN"


def test_interior_gaps_are_untouched():
    assert mask("ATG---GCA", True, True)[0] == "ATG---GCA"
    assert mask("---ATG---GCA---", True, True)[0] == "NNNATG---GCANNN"


def test_counts():
    _, lead, trail, n_lead, n_trail = mask("---ATGGCA------", True, False)
    assert (lead, trail, n_lead, n_trail) == (3, 6, 3, 0)


def test_missing_completeness_fails(tmp_path):
    (tmp_path / "aln.fasta").write_text(">a\n---ATG\n>b\nATGGCA\n")
    (tmp_path / "meta.tsv").write_text("candidate_id\tfive_prime_complete\tthree_prime_complete\n"
                                       "a\tfalse\ttrue\n")
    result = subprocess.run([sys.executable, SCRIPT, "--alignment", str(tmp_path / "aln.fasta"),
                             "--metadata", str(tmp_path / "meta.tsv"),
                             "--output", str(tmp_path / "out.fasta"),
                             "--stats", str(tmp_path / "stats.json")], capture_output=True, text=True)
    assert result.returncode != 0 and "no completeness" in result.stderr
