"""
Checks on the vendored pathway rule tables in defaults/pathway/.

Guards against: a malformed or half-edited table (wrong columns, unknown states, tabs or
quotes that break pandas-based metadata readers), a citation key with no entry in
sources.tsv, the same taxon listed twice in one table, an 'absent' or accession rule outside
curated.tsv, a source missing from the top-level README listing, and a lost row in the hand
transcription of Sage (2016), whose totals the paper states (79 eudicot, 321 grass, 16 sedge
and 2 Hydrocharitaceae genera; 418 in all).
"""

import csv
import os
from collections import Counter

import pytest

import assign_pathway

PATHWAY_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "defaults",
                           "pathway")


def read(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


SOURCES = read(os.path.join(PATHWAY_DIR, "sources.tsv"))
TABLES = [row["table"] for row in SOURCES if row["table"]] + [assign_pathway.CURATED]


def test_sources_are_complete():
    assert list(SOURCES[0]) == assign_pathway.SOURCE_COLUMNS
    keys = [row["key"] for row in SOURCES]
    assert len(keys) == len(set(keys))
    for row in SOURCES:
        assert row["citation"] and row["retrieved"], row["key"]
    assert sorted(os.listdir(os.path.join(PATHWAY_DIR, "rules"))) == sorted(TABLES)


@pytest.mark.parametrize("table", TABLES)
def test_rule_table_is_well_formed(table):
    rows = read(os.path.join(PATHWAY_DIR, "rules", table))
    assert rows, table
    assert list(rows[0]) == assign_pathway.RULE_COLUMNS
    keys = {row["key"] for row in SOURCES}
    states = assign_pathway.CURATED_STATES if table == assign_pathway.CURATED \
        else assign_pathway.RULE_STATES
    seen = Counter()
    for row in rows:
        where = f"{table}: {row['taxon']}"
        assert row["pathway"] in states, where
        assert row["taxon"] and row["rank"], where
        assert all(k in keys for k in row["source"].split(";")), where
        assert not any(assign_pathway.BAD_CHARS.search(v or "") for v in row.values()), where
        if table != assign_pathway.CURATED:
            assert row["rank"] != "accession", where
        if row["rank"] in ("genus", "species", "subspecies", "varietas", "section"):
            assert row["family"], f"{where}: family guard missing"
        seen[(row["taxon"], row["rank"], row["family"])] += 1
    assert not [k for k, n in seen.items() if n > 1]


def test_sage_transcription_matches_table_3_totals():
    rows = read(os.path.join(PATHWAY_DIR, "rules", "sage2016.tsv"))
    by_group = Counter("grasses" if r["family"] == "Poaceae" else
                       "sedges" if r["family"] == "Cyperaceae" else
                       "Hydrocharitaceae" if r["family"] == "Hydrocharitaceae" else
                       "eudicots" for r in rows)
    assert by_group == {"eudicots": 79, "grasses": 321, "sedges": 16, "Hydrocharitaceae": 2}
    assert all(r["rank"] == "genus" and r["pathway"] in ("C4", "mixed") for r in rows)


def test_curated_has_the_root_default():
    rows = read(os.path.join(PATHWAY_DIR, "rules", assign_pathway.CURATED))
    root = [r for r in rows if r["taxon"] == "Viridiplantae"]
    assert len(root) == 1 and root[0]["pathway"] == "C3" and root[0]["rank"] == "kingdom"


def test_every_source_is_cited_in_the_top_level_readme():
    """The README's data-source listing is what people cite from; keep it complete."""
    with open(os.path.join(PATHWAY_DIR, "..", "..", "..", "README.md")) as handle:
        readme = handle.read()
    for row in SOURCES:
        assert f"`{row['key']}`" in readme, row["key"]
        assert row["doi"] and row["doi"] in readme, row["key"]
