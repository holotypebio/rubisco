"""Tests for the derived auspice annotations added by `rule annotate`.

Ported from odb phylogenetic/tests/test_annotate_auspice.py (odb commit ccde49c); the
prepare_selection_masks.py tests were left behind with that script, which rbcL does not use.

Two things have to survive a pipeline regeneration, because both were applied
as post-hoc patches over published data and a patch is dropped, silently, by the
next re-export:

  1. amino-acid mutations derived from each dataset's OWN nucleotides, plus the
     CDS and root protein that let Auspice render them;
  2. the mlm_* MLM selection labels on leaves.

The tests that matter most here are the fail-closed ones. A regenerated tree
with a different leaf set invalidates the published selection masks, and a
mask applied to the wrong leaves is undetectable downstream -- so it must raise,
never produce output.
"""

import gzip
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

from annotate_auspice import (  # noqa: E402
    MASKS,
    MaskInvalidated,
    Translator,
    annotate,
    apply_selection_labels,
    derive_aa_mutations,
    iter_nodes,
    read_mask,
    root_of,
)


# --------------------------------------------------------------- fixtures
def make_dataset(root_nuc, tree, colorings=None):
    """Minimal auspice v2 dataset. `tree` is a nested dict of
    {name, nuc: [muts], children: [...]}"""

    def build(spec):
        node = {"name": spec["name"]}
        muts = spec.get("nuc")
        if muts is not None:
            node["branch_attrs"] = {"mutations": {"nuc": list(muts)}}
        if spec.get("children"):
            node["children"] = [build(c) for c in spec["children"]]
        return node

    return {
        "version": "v2",
        "meta": {
            "colorings": list(colorings or [{"key": "genome_id", "type": "categorical"}]),
            "genome_annotations": {"nuc": {"start": 1, "end": len(root_nuc),
                                           "strand": "+", "type": "source"}},
        },
        "root_sequence": {"nuc": root_nuc},
        "tree": build(tree),
    }


# root protein: ATG AAA TGG = M K W
SIMPLE = dict(
    root_nuc="ATGAAATGG",
    tree={
        "name": "NODE_0",
        "children": [
            # AAA -> GAA  => K2E
            {"name": "NODE_1", "nuc": ["A4G"], "children": [
                {"name": "leaf_a", "nuc": ["A5C"]},          # GAA->GCA => E2A
                {"name": "leaf_b", "nuc": ["G9A"]},          # TGG->TGA => W3*
            ]},
            {"name": "leaf_c", "nuc": ["A6G"]},              # AAA->AAG, synonymous
        ],
    },
)


def nodes_by_name(dataset):
    return {n["name"]: n for n in iter_nodes(root_of(dataset))}


def write_mask(path, rows):
    """rows: [(leaf_name, species, eps01, eps03)]"""
    with gzip.open(path, "wt") as handle:
        handle.write("leaf_name\tspecies\teps0.1\teps0.3\n")
        for row in rows:
            handle.write("%s\t%d\t%d\t%d\n" % row)
    return str(path)


# -------------------------------------------------- change 1: AA mutations
def test_aa_mutations_are_derived_per_branch():
    d = make_dataset(**SIMPLE)
    stats = derive_aa_mutations(d, "MK1")
    n = nodes_by_name(d)

    assert d["root_sequence"]["MK1"] == "MKW"
    assert n["NODE_1"]["branch_attrs"]["mutations"]["MK1"] == ["K2E"]
    assert n["leaf_a"]["branch_attrs"]["mutations"]["MK1"] == ["E2A"]
    assert n["leaf_b"]["branch_attrs"]["mutations"]["MK1"] == ["W3*"]
    # synonymous change emits no AA mutation, and no empty key
    assert "MK1" not in n["leaf_c"]["branch_attrs"]["mutations"]
    assert stats["aa_branches"] == 3 and stats["aa_muts"] == 3


def test_root_emits_no_aa_mutations():
    """augur diffs the root against a separate reference translation; here
    root_sequence IS the reference, so the root branch has nothing to show."""
    d = make_dataset(root_nuc="ATGAAATGG",
                     tree={"name": "NODE_0", "nuc": ["A4G"],
                           "children": [{"name": "leaf_a", "nuc": []}]})
    derive_aa_mutations(d, "MK1")
    root = root_of(d)
    assert "MK1" not in root["branch_attrs"]["mutations"]
    # ... but the root's own nuc change IS folded into the reference protein
    assert d["root_sequence"]["MK1"] == "MEW"


def test_cds_is_declared_in_nucleotide_space():
    """Auspice computes length = end - start + 1 and SILENTLY DROPS the CDS when
    length % 3 != 0 -- the dataset loads and renders nothing. Residue-space
    coordinates (the bac120-aa-full defect) survive only by accident."""
    d = make_dataset(**SIMPLE)
    derive_aa_mutations(d, "MK1")
    cds = d["meta"]["genome_annotations"]["MK1"]
    assert cds == {"start": 1, "end": 9, "strand": "+", "type": "CDS"}
    assert (cds["end"] - cds["start"] + 1) % 3 == 0
    assert cds["end"] == 3 * len(d["root_sequence"]["MK1"])


def test_nuc_annotation_and_existing_content_are_untouched():
    d = make_dataset(**SIMPLE)
    before = json.loads(json.dumps(d))
    derive_aa_mutations(d, "MK1")
    assert d["meta"]["genome_annotations"]["nuc"] == \
        before["meta"]["genome_annotations"]["nuc"]
    assert d["root_sequence"]["nuc"] == before["root_sequence"]["nuc"]
    for name, node in nodes_by_name(d).items():
        old = nodes_by_name(before)[name]
        assert (node.get("branch_attrs") or {}).get("mutations", {}).get("nuc") == \
            (old.get("branch_attrs") or {}).get("mutations", {}).get("nuc")


def test_translation_follows_augur_safe_translate():
    """'---' -> '-', any other untranslatable codon -> 'X', and a mutation is
    emitted at EVERY changed position with no filtering on X or '-'."""
    tr = Translator()
    assert tr("---") == "-"
    assert tr("A--") == "X"
    assert tr("NNN") == "X"

    d = make_dataset(
        root_nuc="ATG---AAA",
        tree={"name": "NODE_0", "children": [
            {"name": "leaf_gap", "nuc": ["A7-", "A8-", "A9-"]},   # AAA -> --- => K3-
            {"name": "leaf_amb", "nuc": ["-4A"]},                 # --- -> A-- => -2X
        ]})
    derive_aa_mutations(d, "G")
    n = nodes_by_name(d)
    assert d["root_sequence"]["G"] == "M-K"
    assert n["leaf_gap"]["branch_attrs"]["mutations"]["G"] == ["K3-"]
    assert n["leaf_amb"]["branch_attrs"]["mutations"]["G"] == ["-2X"]


def test_derived_track_reproduces_each_node_protein():
    """Self-consistency: walking the derived AA mutations from the root protein
    must give the same protein as translating that node's own nucleotides. This
    is the property that makes deriving correct where importing the aa-full
    track (an independent ASR run over the same topology) would not be."""
    d = make_dataset(**SIMPLE)
    derive_aa_mutations(d, "MK1")
    tr = Translator()

    def walk(node, nuc, aa):
        muts = (node.get("branch_attrs") or {}).get("mutations") or {}
        for m in muts.get("nuc", []):
            nuc[int(m[1:-1]) - 1] = m[-1]
        for m in muts.get("MK1", []):
            pos = int(m[1:-1]) - 1
            assert aa[pos] == m[0], "parent residue disagrees at %s" % m
            aa[pos] = m[-1]
        direct = [tr("".join(nuc[3 * j:3 * j + 3])) for j in range(len(nuc) // 3)]
        assert aa == direct, "%s: %r != %r" % (node["name"], aa, direct)
        for child in node.get("children") or []:
            walk(child, list(nuc), list(aa))

    root_aa = list(d["root_sequence"]["MK1"])
    walk(root_of(d), list(d["root_sequence"]["nuc"]), root_aa)


@pytest.mark.parametrize("bad,msg", [
    ({"root_nuc": "ATGAA", "tree": {"name": "NODE_0"}}, "multiple of 3"),
    ({"root_nuc": "ATGAAA",
      "tree": {"name": "NODE_0", "children": [{"name": "l", "nuc": ["C1G"]}]}},
     "disagrees"),
    ({"root_nuc": "ATGAAA",
      "tree": {"name": "NODE_0", "children": [{"name": "l", "nuc": ["A99G"]}]}},
     "out of range"),
])
def test_inconsistent_input_raises(bad, msg):
    with pytest.raises(ValueError, match=msg):
        derive_aa_mutations(make_dataset(**bad), "G")


def test_refuses_an_already_annotated_dataset(tmp_path):
    d = make_dataset(**SIMPLE)
    derive_aa_mutations(d, "MK1")
    src = tmp_path / "in.json"
    src.write_text(json.dumps(d))
    with pytest.raises(ValueError, match="already"):
        annotate(str(src), str(tmp_path / "out.json"), "MK1")


# ------------------------------------------------ change 2: mlm_* selection
def test_mlm_labels_land_on_leaves_only():
    d = make_dataset(**SIMPLE)
    names = ["leaf_a", "leaf_b", "leaf_c"]
    cols = {"species": [True, False, True],
            "eps0.1": [True, False, False],
            "eps0.3": [False, False, True]}
    apply_selection_labels(d, names, cols)
    n = nodes_by_name(d)

    assert n["leaf_a"]["node_attrs"]["mlm_species"] == {"value": True}
    assert n["leaf_b"]["node_attrs"]["mlm_species"] == {"value": False}
    assert n["leaf_c"]["node_attrs"]["mlm_eps0.3"] == {"value": True}
    # an internal node is not an MLM candidate, so `false` would wrongly assert
    # that it had been considered and rejected
    for internal in ("NODE_0", "NODE_1"):
        assert not set(n[internal].get("node_attrs") or {}) & {a for a, _, _ in MASKS}


def test_colorings_are_appended_as_booleans_and_nothing_is_reordered():
    d = make_dataset(colorings=[{"key": "genome_id", "type": "categorical"},
                                {"key": "confidence", "type": "continuous"}],
                     **SIMPLE)
    before = [c["key"] for c in d["meta"]["colorings"]]
    apply_selection_labels(d, ["leaf_a"], {"species": [True], "eps0.1": [True],
                                           "eps0.3": [True]})
    after = d["meta"]["colorings"]
    assert [c["key"] for c in after[:len(before)]] == before
    added = after[len(before):]
    assert [c["key"] for c in added] == [a for a, _, _ in MASKS]
    assert all(c["type"] == "boolean" for c in added)


def test_extra_leaves_get_no_key_at_all():
    """The exported tree is a SUPERSET of the tree the mask was built on --
    bad-tip QC prunes tips after export. Extra leaves were never MLM
    candidates, so they get no mlm_* key, not `false`."""
    d = make_dataset(**SIMPLE)
    stats = apply_selection_labels(d, ["leaf_a"], {"species": [True],
                                                   "eps0.1": [False],
                                                   "eps0.3": [False]})
    n = nodes_by_name(d)
    assert n["leaf_a"]["node_attrs"]["mlm_species"] == {"value": True}
    assert "node_attrs" not in n["leaf_b"] or "mlm_species" not in n["leaf_b"]["node_attrs"]
    assert stats["n_leaves"] == 3 and stats["n_masked_leaves"] == 1
    assert stats["n_unmasked_leaves"] == 2


def test_mask_naming_an_absent_leaf_fails_closed():
    """THE case this whole design exists for: the tree was regenerated with a
    different leaf set, so the published mask no longer describes it. Emitting
    labels anyway would be silently wrong and undetectable downstream."""
    d = make_dataset(**SIMPLE)
    with pytest.raises(MaskInvalidated) as exc:
        apply_selection_labels(d, ["leaf_a", "leaf_gone"],
                               {"species": [True, True], "eps0.1": [False, False],
                                "eps0.3": [False, False]})
    assert "leaf_gone" in str(exc.value)
    assert "stale" in str(exc.value)
    # and nothing was written before it raised
    assert not any("mlm_species" in (n.get("node_attrs") or {})
                   for n in iter_nodes(root_of(d)))


def test_mask_is_keyed_by_name_so_it_cannot_frame_shift():
    """The published bitvectors are ordered by sorted(leaf_names) of the tree
    they were built on. Reversing the row order must not change which leaf gets
    which label -- if it did, a mask read against a different tree's leaf order
    would mislabel every leaf."""
    forward = make_dataset(**SIMPLE)
    reverse = make_dataset(**SIMPLE)
    apply_selection_labels(forward, ["leaf_a", "leaf_b"],
                           {"species": [True, False], "eps0.1": [True, False],
                            "eps0.3": [True, False]})
    apply_selection_labels(reverse, ["leaf_b", "leaf_a"],
                           {"species": [False, True], "eps0.1": [False, True],
                            "eps0.3": [False, True]})
    for name in ("leaf_a", "leaf_b"):
        assert nodes_by_name(forward)[name]["node_attrs"]["mlm_species"] == \
            nodes_by_name(reverse)[name]["node_attrs"]["mlm_species"]


def test_read_mask_rejects_malformed_files(tmp_path):
    good = write_mask(tmp_path / "a.mask.tsv.gz", [("x", 1, 0, 1)])
    names, cols = read_mask(good)
    assert names == ["x"] and cols["species"] == [True] and cols["eps0.1"] == [False]

    dup = tmp_path / "dup.mask.tsv.gz"
    write_mask(dup, [("x", 1, 0, 0), ("x", 0, 0, 0)])
    with pytest.raises(ValueError, match="duplicate"):
        read_mask(str(dup))

    bad = tmp_path / "bad.mask.tsv.gz"
    with gzip.open(bad, "wt") as fh:
        fh.write("leaf_name\tspecies\teps0.1\teps0.3\nx\t2\t0\t0\n")
    with pytest.raises(ValueError, match="expected 0 or 1"):
        read_mask(str(bad))

    missing = tmp_path / "missing.mask.tsv.gz"
    with gzip.open(missing, "wt") as fh:
        fh.write("leaf_name\tspecies\n x\t1\n")
    with pytest.raises(ValueError, match="missing selection columns"):
        read_mask(str(missing))


# ------------------------------------------------------------- end to end
def test_annotate_writes_both_changes_and_only_those(tmp_path):
    src = tmp_path / "in.json"
    src.write_text(json.dumps(make_dataset(**SIMPLE)))
    mask = write_mask(tmp_path / "m.mask.tsv.gz",
                      [("leaf_a", 1, 1, 0), ("leaf_b", 0, 0, 0), ("leaf_c", 1, 0, 1)])
    out = tmp_path / "out.json"
    stats = annotate(str(src), str(out), "MK1", mask_path=mask)
    assert stats["aa"] and stats["mlm"]
    assert stats["mlm_kept"] == {"mlm_species": 2, "mlm_eps0.1": 1, "mlm_eps0.3": 1}

    after = json.loads(out.read_text())
    assert set(after["meta"]["genome_annotations"]) == {"nuc", "MK1"}
    assert set(after["root_sequence"]) == {"nuc", "MK1"}
    # compact separators: the published artifacts are written this way
    assert ", " not in out.read_text()


def test_annotate_without_a_mask_still_derives_aa(tmp_path):
    src = tmp_path / "in.json"
    src.write_text(json.dumps(make_dataset(**SIMPLE)))
    out = tmp_path / "out.json"
    stats = annotate(str(src), str(out), "MK1", mask_path=None)
    assert stats["aa"] and stats["mlm"] is False
    after = json.loads(out.read_text())
    assert "MK1" in after["root_sequence"]
    assert not any(c["key"].startswith("mlm_") for c in after["meta"]["colorings"])
