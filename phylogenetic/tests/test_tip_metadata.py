"""
Tests for tip_metadata.py, the join of the current ingest annotations onto the tree's tips.

Guards against: a blank trait reaching augur traits as a real state (only '?' is missing), a
stale select going unnoticed when core metadata changed without a rebuild, a tree tip missing
from ingest, and annotations not refreshing when select's copy predates them.
"""

import pytest

import tip_metadata

INGEST = ["candidate_id\tclade\tfamily\tpathway\tpathway_basis",
          "a\tangiosperms\tPoaceae\tC4\tgenus",
          "b\tangiosperms\tPoaceae\t\tunresolved",
          "c\tferns\tPteridaceae\tC3\tdefault"]


def build(tmp_path, tree_lines, ingest_lines=INGEST):
    (tmp_path / "tree.tsv").write_text("\n".join(tree_lines) + "\n")
    (tmp_path / "ingest.tsv").write_text("\n".join(ingest_lines) + "\n")
    tip_metadata.build(str(tmp_path / "tree.tsv"), str(tmp_path / "ingest.tsv"),
                       ["pathway", "pathway_basis"], ["pathway"], str(tmp_path / "out.tsv"))
    return (tmp_path / "out.tsv").read_text().splitlines()


def test_tree_tips_get_current_annotations_and_question_marks(tmp_path):
    out = build(tmp_path, ["candidate_id\tclade\tfamily", "b\tangiosperms\tPoaceae",
                           "a\tangiosperms\tPoaceae"])
    assert out == ["candidate_id\tclade\tfamily\tpathway\tpathway_basis",
                   "b\tangiosperms\tPoaceae\t?\tunresolved",       # blank trait -> ?
                   "a\tangiosperms\tPoaceae\tC4\tgenus"]           # tree order kept


def test_stale_annotations_in_the_tree_copy_are_refreshed(tmp_path):
    out = build(tmp_path, ["candidate_id\tclade\tfamily\tpathway\tpathway_basis",
                           "a\tangiosperms\tPoaceae\tC3\tdefault"])
    assert out[1] == "a\tangiosperms\tPoaceae\tC4\tgenus"


def test_core_drift_fails(tmp_path):
    with pytest.raises(SystemExit, match="select is stale"):
        build(tmp_path, ["candidate_id\tclade\tfamily", "a\tferns\tPoaceae"])


def test_tip_missing_from_ingest_fails(tmp_path):
    with pytest.raises(SystemExit, match="not in"):
        build(tmp_path, ["candidate_id\tclade\tfamily", "z\tangiosperms\tPoaceae"])


def test_ingest_without_annotations_fails(tmp_path):
    with pytest.raises(SystemExit, match="rerun ingest"):
        build(tmp_path, ["candidate_id\tclade", "a\tangiosperms"],
              ["candidate_id\tclade", "a\tangiosperms"])
