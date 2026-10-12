"""
Tests for the end-to-end validator and the reference column map.

The validator is the last gate before downstream tools treat every branch mutation as an
observed substitution, so each failure mode it claims to catch is pinned here: a ref base
that disagrees with the parent, an internal node that is not TreeTime's reconstruction,
a tip that does not round-trip to the alignment, a malformed token, a CDS span that
Auspice would drop, an internal node the substitutions pipeline could not score, and a
reconstructed trait that is missing, outside the observed states, or overwrites an observed
tip label.
"""

import copy
import json

import pytest

import column_map
import validate_auspice


def node(name, div, muts=None, children=None, clade="angiosperms"):
    out = {"name": name, "node_attrs": {"div": div, "clade": {"value": clade}}}
    if muts:
        out["branch_attrs"] = {"mutations": {"nuc": muts}}
    if children:
        out["children"] = children
    return out


def dataset(root_seq="ATGGCAAAA"):
    tree = node("NODE_0000000", 0.0, children=[
        node("NODE_0000001", 0.01, ["G4A"], children=[
            node("A", 0.02, ["A9G"]),
            node("B", 0.02, ["A1-", "T2-", "G3-"]),
        ]),
        node("C", 0.01),
    ])
    return {
        "meta": {"genome_annotations": {
            "nuc": {"start": 1, "end": len(root_seq), "strand": "+", "type": "source"},
            "rbcL": {"start": 1, "end": len(root_seq), "strand": "+", "type": "CDS"}}},
        "root_sequence": {"nuc": root_seq},
        "tree": tree,
    }


ANCESTRAL = {"NODE_0000000": "ATGGCAAAA", "NODE_0000001": "ATGACAAAA"}
ALIGNMENT = {"A": "ATGACAAAG", "B": "---ACAAAA", "C": "ATGGCAAAN"}


def check(data=None, ancestral=None, alignment=None, max_frac=0.5):
    data = data if data is not None else dataset()
    raw = json.dumps(data).encode()
    return validate_auspice.validate(data, raw, ancestral or ANCESTRAL, alignment or ALIGNMENT,
                                     "rbcL", max_frac)


def test_a_consistent_dataset_passes():
    errors, stats = check()
    assert errors == []
    assert stats["tips"] == 3 and stats["internal_nodes"] == 2
    assert stats["tip_positions_skipped_ambiguous"] == 1         # C's N at position 9
    assert stats["unscoreable_internal_nodes"] == 0
    assert stats["bytes_gzipped_nextstrain_cli"] > 0


def find(tree, name):
    stack = [tree]
    while stack:
        n = stack.pop()
        if n["name"] == name:
            return n
        stack.extend(n.get("children", []))


@pytest.mark.parametrize("mutate, message", [
    (lambda d: find(d["tree"], "A")["branch_attrs"]["mutations"].update(nuc=["C9G"]), "ref base"),
    (lambda d: find(d["tree"], "A")["branch_attrs"]["mutations"].update(nuc=["A9N"]), "malformed"),
    (lambda d: find(d["tree"], "A")["node_attrs"].pop("div"), "numeric div"),
    (lambda d: find(d["tree"], "C").update(name="A"), "duplicate"),
    (lambda d: d["meta"]["genome_annotations"].pop("rbcL"), "CDS spanning"),
])
def test_dataset_defects_are_caught(mutate, message):
    data = copy.deepcopy(dataset())
    mutate(data)
    errors, _ = check(data)
    assert any(message in e for e in errors), errors


def test_internal_node_must_match_treetime():
    errors, _ = check(ancestral=dict(ANCESTRAL, NODE_0000001="ATGACAAAC"))
    assert any("differ from TreeTime" in e for e in errors)


def test_tip_must_round_trip_except_at_ambiguous_positions():
    errors, _ = check(alignment=dict(ALIGNMENT, A="ATGACAAAT"))
    assert any("round-trip" in e for e in errors)
    errors, _ = check(alignment=dict(ALIGNMENT, A="ATGACAAAR"))  # ambiguity: skipped
    assert errors == []


def test_root_length_must_be_a_multiple_of_three():
    data = dataset(root_seq="ATGGCAAA")
    errors, _ = check(data, ancestral={"NODE_0000000": "ATGGCAAA", "NODE_0000001": "ATGACAAA"},
                      alignment={"A": "ATGACAAG", "B": "---ACAAA", "C": "ATGGCAAA"})
    assert any("multiple of 3" in e for e in errors)


def test_internal_stop_makes_a_node_unscoreable():
    data = dataset()
    # NODE_0000001 becomes ATG TAA AAA: an internal stop
    find(data["tree"], "NODE_0000001")["branch_attrs"]["mutations"]["nuc"] = ["G4T", "C5A"]
    ancestral = dict(ANCESTRAL, NODE_0000001="ATGTAAAAA")
    alignment = {"A": "ATGTAAAAG", "B": "---TAAAAA", "C": "ATGGCAAAN"}
    errors, stats = check(data, ancestral, alignment, max_frac=0.1)
    assert stats["unscoreable_internal_nodes"] == 1
    assert any("unscoreable" in e for e in errors)


def test_partly_gapped_root_codon_fails():
    data = dataset(root_seq="ATG-CAAAA")
    find(data["tree"], "NODE_0000001")["branch_attrs"]["mutations"]["nuc"] = ["-4A"]
    errors, _ = check(data, {"NODE_0000000": "ATG-CAAAA", "NODE_0000001": "ATGACAAAA"})
    assert any("partly-gapped" in e for e in errors)


def test_scoreable_mirrors_the_substitutions_pipeline():
    assert validate_auspice.scoreable(b"ATGGCATAA")          # terminal stop is stripped
    assert not validate_auspice.scoreable(b"ATGTAAGCA")      # internal stop
    assert validate_auspice.scoreable(b"ATG---GCA")          # gap codon simply skipped
    assert not validate_auspice.scoreable(b"---NNN---")      # nothing scoreable


# --- column map -----------------------------------------------------------------------

def test_column_map_numbers_reference_residues():
    rows = {"ref": "M-SPQ", "other": "MASPQ"}
    kept = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]
    out, lost = column_map.build_map(rows, kept, "ref", "MSPQ")
    assert [r["reference_residue"] for r in out] == [1, "", 2, 3, 4]
    assert out[1]["occupancy"] == 0.5
    assert lost == []


def test_column_map_reports_reference_residues_lost_to_the_floor():
    rows = {"ref": "MASPQ", "other": "M-SPQ"}
    kept = [1, 2, 3, 7, 8, 9, 10, 11, 12, 13, 14, 15]       # second codon column dropped
    out, lost = column_map.build_map(rows, kept, "ref", "MASPQ")
    assert [r["reference_residue"] for r in out] == [1, 3, 4, 5]
    assert lost == [2]


def test_column_map_rejects_a_wrong_reference_or_partial_codon():
    with pytest.raises(ValueError, match="does not translate"):
        column_map.build_map({"ref": "MSPQ"}, list(range(1, 13)), "ref", "MSPK")
    with pytest.raises(ValueError, match="partly kept"):
        column_map.build_map({"ref": "MS"}, [1, 2, 3, 4, 5], "ref", "MS")


# --- reconstructed traits --------------------------------------------------------------

def with_pathway(data, values):
    for name, value in values.items():
        find(data["tree"], name)["node_attrs"]["pathway"] = {"value": value}
    return data


PATHWAY = {"NODE_0000000": "C3", "NODE_0000001": "C4", "A": "C4", "B": "C4", "C": "C3"}
TIPS = {"A": {"pathway": "C4"}, "B": {"pathway": "?"}, "C": {"pathway": "C3"}}


def test_reconstructed_trait_passes_and_counts_imputed_tips():
    errors, stats = validate_auspice.validate_traits(with_pathway(dataset(), PATHWAY), TIPS,
                                                     ["pathway"])
    assert errors == []
    assert stats["pathway"]["tips_imputed"] == 1
    assert stats["pathway"]["internal"] == {"C3": 1, "C4": 1}


@pytest.mark.parametrize("change, message", [
    ({"C": "C4"}, "observed tips changed"),               # an observed label was overwritten
    ({"NODE_0000001": "unknown"}, "never observed"),      # a state no tip carries
])
def test_reconstructed_trait_defects_are_caught(change, message):
    errors, _ = validate_auspice.validate_traits(
        with_pathway(dataset(), {**PATHWAY, **change}), TIPS, ["pathway"])
    assert any(message in e for e in errors), errors


def test_node_without_the_trait_fails():
    data = with_pathway(dataset(), PATHWAY)
    find(data["tree"], "B")["node_attrs"].pop("pathway")
    errors, _ = validate_auspice.validate_traits(data, TIPS, ["pathway"])
    assert any("lack pathway" in e for e in errors)
