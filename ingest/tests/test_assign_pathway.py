"""
Tests for photosynthetic pathway assignment (assign_pathway.py).

Guards against: a broad rule beating a specific one, a mixed genus leaking a guess to its
unlisted species, a genus-level synonym silently widening a rule ("Kali" is the whole of NCBI
Salsola), homonyms outside Viridiplantae, 'includes' names standing in for real taxa, tables
that disagree being merged silently, an unresolved C4 genus dropping its tips to the C3
default, a tip labelled from its representative alone when members disagree, a coarse taxon
inheriting a guess, a bare genus word labelling a deleted taxid, and values that break
pandas-based metadata readers.
"""

import csv
import json

import pytest

import assign_pathway
from taxdump_helpers import write_taxdump

NODES = [  # taxid, parent, rank
    ("1", "1", "no rank"), ("33090", "1", "kingdom"),
    ("10", "33090", "family"),                        # Poaceae
    ("11", "10", "clade"),                            # PACMAD clade
    ("12", "11", "tribe"), ("13", "12", "genus"), ("14", "13", "species"),
    ("15", "11", "genus"), ("16", "15", "species"), ("17", "15", "species"),
    ("18", "10", "clade"), ("19", "18", "genus"), ("20", "19", "species"),
    ("40", "11", "genus"), ("41", "40", "species"), ("42", "41", "subspecies"),
    ("60", "11", "genus"), ("61", "60", "species"),
    ("30", "33090", "family"),                        # Amaranthaceae
    ("31", "30", "genus"), ("32", "31", "species"), ("33", "31", "species"),
    ("34", "30", "genus"), ("35", "34", "species"),
    ("36", "30", "genus"), ("37", "36", "species"),
    ("900", "1", "genus"),                            # a fish named Kali
]
NAMES = [
    ("1", "root", "scientific name"), ("33090", "Viridiplantae", "scientific name"),
    ("10", "Poaceae", "scientific name"), ("11", "PACMAD clade", "scientific name"),
    ("12", "Andropogoneae", "scientific name"), ("13", "Zea", "scientific name"),
    ("14", "Zea mays", "scientific name"), ("15", "Panicum", "scientific name"),
    ("16", "Panicum virgatum", "scientific name"), ("17", "Panicum laxum", "scientific name"),
    ("18", "BOP clade", "scientific name"), ("19", "Oryza", "scientific name"),
    ("20", "Oryza sativa", "scientific name"), ("40", "Alloteropsis", "scientific name"),
    ("41", "Alloteropsis semialata", "scientific name"),
    ("42", "Alloteropsis semialata subsp. eckloniana", "scientific name"),
    ("60", "Megathyrsus", "scientific name"), ("61", "Megathyrsus maximus", "scientific name"),
    ("61", "Panicum maximum", "synonym"),
    ("30", "Amaranthaceae", "scientific name"), ("30", "Chenopodiaceae", "synonym"),
    ("31", "Salsola", "scientific name"), ("31", "Kali", "synonym"),
    ("32", "Salsola soda", "scientific name"), ("33", "Salsola kali", "scientific name"),
    ("34", "Spinacia", "scientific name"), ("35", "Spinacia oleracea", "scientific name"),
    ("36", "Atriplex", "scientific name"), ("37", "Atriplex rosea", "scientific name"),
    ("13", "Foo", "includes"), ("900", "Kali", "scientific name"),
]
HEADER = ["taxon", "rank", "family", "pathway", "lineage", "source", "detail"]
DEFAULT = ["Viridiplantae", "kingdom", "", "C3", "", "z", "default"]


@pytest.fixture(scope="module")
def tax(tmp_path_factory):
    path = tmp_path_factory.mktemp("taxdump") / "taxdump.tar.gz"
    write_taxdump(path, NODES, NAMES, deleted=["555"])
    return assign_pathway.Taxonomy.from_taxdump(str(path))


def write_rows(path, header, rows):
    path.write_text("\n".join("\t".join(r) for r in [header] + rows) + "\n")


def run(tmp_path, tax, tables, curated, members, tips=None):
    """tables: {key: [rule rows]}; members: [(candidate_id, accession, taxid, organism,
    representative_id)]; tips default to every representative, in order."""
    rules = tmp_path / "pathway" / "rules"
    rules.mkdir(parents=True, exist_ok=True)
    write_rows(tmp_path / "pathway" / "sources.tsv", assign_pathway.SOURCE_COLUMNS,
               [[key, f"{key}.tsv", "c", "", "", "", "", ""] for key in tables]
               + [["z", "", "c", "", "", "", "", ""]])
    for key, rows in tables.items():
        write_rows(rules / f"{key}.tsv", HEADER, rows)
    write_rows(rules / "curated.tsv", HEADER, [DEFAULT] + curated)
    write_rows(tmp_path / "candidates.tsv",
               ["candidate_id", "accession", "taxid", "taxid_resolved", "organism",
                "representative_id"],
               [[c, a, t, t, o, r] for c, a, t, o, r in members])
    tips = tips or [c for c, _, _, _, r in members if c == r]
    write_rows(tmp_path / "marker.tsv", ["candidate_id", "species", "genus", "family"],
               [[t, "", "", ""] for t in tips])
    labels, report, summary = assign_pathway.assign(
        None, tmp_path / "pathway", tmp_path / "marker.tsv", tmp_path / "candidates.tsv",
        tmp_path / "out.tsv", tmp_path / "rules.tsv", tmp_path / "unresolved.tsv",
        tmp_path / "summary.json", tax=tax)
    return {row["candidate_id"]: row for row in labels}, report


def tip(cid, taxid, organism="x"):
    return (cid, f"{cid}.1", taxid, organism, cid)


def test_most_specific_rule_wins_and_basis(tmp_path, tax):
    labels, _ = run(tmp_path, tax, {"a": [
        ["Andropogoneae", "tribe", "Poaceae", "C4", "Andropogoneae", "a", ""],
        ["Zea", "genus", "Poaceae", "C4", "", "a", ""],
    ]}, [], [tip("maize", "14"), tip("rice", "20"), tip("spinach", "35")])
    assert labels["maize"]["pathway"] == "C4"
    assert labels["maize"]["pathway_basis"] == "genus"
    assert labels["maize"]["pathway_taxon"] == "Zea"
    assert labels["maize"]["pathway_lineage"] == "Andropogoneae"   # found further up the walk
    assert labels["rice"]["pathway"] == "C3" and labels["rice"]["pathway_basis"] == "default"
    assert labels["spinach"]["pathway_lineage"] == ""


def test_lineage_basis_and_species_override(tmp_path, tax):
    labels, _ = run(tmp_path, tax, {"a": [
        ["Andropogoneae", "tribe", "Poaceae", "C4", "Andropogoneae", "a", ""],
        ["Zea mays", "species", "Poaceae", "C3-C4", "", "a", ""],
    ]}, [], [tip("maize", "14")])
    assert labels["maize"]["pathway"] == "C3-C4"
    assert labels["maize"]["pathway_basis"] == "species"


def test_mixed_genus_leaves_unlisted_species_missing(tmp_path, tax):
    labels, _ = run(tmp_path, tax, {"a": [
        ["Panicum", "genus", "Poaceae", "mixed", "", "a", ""],
        ["Panicum virgatum", "species", "Poaceae", "C4", "", "a", ""],
    ]}, [], [tip("switchgrass", "16"), tip("laxum", "17")])
    assert labels["switchgrass"]["pathway"] == "C4"
    assert labels["laxum"]["pathway"] == ""
    assert labels["laxum"]["pathway_basis"] == "unresolved"
    assert labels["laxum"]["cause"] == "mixed"


def test_species_synonym_resolves(tmp_path, tax):
    labels, report = run(tmp_path, tax, {"a": [
        ["Panicum maximum", "species", "Poaceae", "C4", "", "a", ""],
    ]}, [["PACMAD clade", "clade", "Poaceae", "mixed", "", "z", ""]], [tip("guinea", "61")])
    assert labels["guinea"]["pathway"] == "C4"
    assert next(e for e in report if e["taxon"] == "Panicum maximum")["status"] == "ok"


def test_synonym_above_species_is_held_and_must_be_acknowledged(tmp_path, tax):
    kali = ["Kali", "genus", "Amaranthaceae", "C4", "", "a", ""]
    with pytest.raises(SystemExit, match="synonym_held"):
        run(tmp_path, tax, {"a": [kali]}, [], [tip("soda", "32")])
    labels, report = run(tmp_path, tax, {"a": [kali]},
                         [["Kali", "genus", "Amaranthaceae", "absent", "", "z", "synonym"]],
                         [tip("soda", "32")])
    assert labels["soda"]["pathway"] == "C3"           # Kali did not widen to all of Salsola
    assert next(e for e in report if e["table"] == "a.tsv")["status"] == "absent"


def test_curated_synonym_above_species_is_trusted(tmp_path, tax):
    labels, _ = run(tmp_path, tax, {}, [["Kali", "genus", "Amaranthaceae", "C4", "", "z", ""]],
                    [tip("soda", "32")])
    assert labels["soda"]["pathway"] == "C4"


def test_rank_and_family_guards(tmp_path, tax):
    labels, report = run(tmp_path, tax, {"a": [
        ["Zea", "species", "Poaceae", "C3", "", "a", ""],
        ["Spinacia oleracea", "species", "Chenopodiaceae", "C3", "", "a", "measured"],
        ["Atriplex rosea", "species", "Poaceae", "C3", "", "a", ""],
    ]}, [], [tip("spinach", "35")])
    status = {e["taxon"]: e["status"] for e in report}
    assert status["Zea"] == "rank_mismatch"
    assert status["Spinacia oleracea"] == "ok"           # family given as a synonym
    assert status["Atriplex rosea"] == "family_mismatch"
    assert labels["spinach"]["pathway_basis"] == "species"
    assert labels["spinach"]["pathway_detail"] == "measured"


def test_homonym_outside_plants_and_includes_names_are_ignored(tmp_path, tax):
    _, report = run(tmp_path, tax, {"a": [["Foo", "genus", "Poaceae", "C3", "", "a", ""]]},
                    [], [tip("maize", "14")])
    assert next(e for e in report if e["taxon"] == "Foo")["status"] == "unresolved"
    assert tax.lookup("Kali", assign_pathway.NAME_CLASSES) == [("31", "synonym")]


def test_conflict_fails_unless_curated_settles(tmp_path, tax):
    tables = {"a": [["Atriplex", "genus", "Amaranthaceae", "C4", "Atriplex", "a", ""]],
              "b": [["Atriplex", "genus", "Amaranthaceae", "mixed", "", "b", ""]]}
    with pytest.raises(SystemExit, match="conflict at Atriplex"):
        run(tmp_path, tax, tables, [], [tip("rosea", "37")])
    labels, report = run(tmp_path, tax, tables,
                         [["Atriplex", "genus", "Amaranthaceae", "C4", "", "z", "settled"]],
                         [tip("rosea", "37")])
    assert labels["rosea"]["pathway"] == "C4"
    assert labels["rosea"]["pathway_lineage"] == "Atriplex"     # inherited from agreeing a
    assert labels["rosea"]["pathway_source"] == "z;a"
    assert next(e for e in report if e["table"] == "b.tsv")["status"] == "overridden"


def test_agreeing_tables_merge_sources(tmp_path, tax):
    labels, _ = run(tmp_path, tax, {
        "a": [["Zea", "genus", "Poaceae", "C4", "Andropogoneae", "a", ""]],
        "b": [["Zea", "genus", "Poaceae", "C4", "", "b", "from b"]],
    }, [], [tip("maize", "14")])
    assert labels["maize"]["pathway_source"] == "a;b"
    assert labels["maize"]["pathway_detail"] == "from b"


def test_unresolved_non_c3_genus_needs_mixed_or_absent(tmp_path, tax):
    row = ["Nosuchgenus", "genus", "Amaranthaceae", "C4", "", "a", ""]
    with pytest.raises(SystemExit, match="Nosuchgenus"):
        run(tmp_path, tax, {"a": [row]}, [], [tip("spinach", "35")])
    # under a mixed family the gap shows up as missing tips, so it is safe to ignore
    run(tmp_path, tax, {"a": [["Nosuchgenus", "genus", "Poaceae", "C4", "", "a", ""]]},
        [["Poaceae", "family", "", "mixed", "", "z", ""]], [tip("rice", "20")])
    # species rows strand no tips
    run(tmp_path, tax, {"a": [["Nosuch species", "species", "Amaranthaceae", "C4", "", "a", ""]]},
        [], [tip("spinach", "35")])


def test_unresolved_curated_row_fails(tmp_path, tax):
    with pytest.raises(SystemExit, match="Nosuchgenus"):
        run(tmp_path, tax, {}, [["Nosuchgenus", "genus", "", "C3", "", "z", ""]],
            [tip("spinach", "35")])


def test_non_c3_species_needs_a_guard_at_its_genus(tmp_path, tax):
    row = ["Spinacia oleracea", "species", "Amaranthaceae", "C4", "", "a", ""]
    with pytest.raises(SystemExit, match="reaches only the root default"):
        run(tmp_path, tax, {"a": [row]}, [], [tip("spinach", "35")])
    labels, _ = run(tmp_path, tax, {"a": [row]},
                    [["Spinacia", "genus", "Amaranthaceae", "mixed", "", "z", ""]],
                    [tip("spinach", "35")])
    assert labels["spinach"]["pathway"] == "C4"


def test_members_reach_consensus_and_disagreement_is_missing(tmp_path, tax):
    curated = [
        ["Alloteropsis", "genus", "Poaceae", "C4", "Alloteropsis", "z", ""],
        ["Alloteropsis semialata", "species", "Poaceae", "variable", "", "z", ""],
        ["Alloteropsis semialata subsp. eckloniana", "subspecies", "Poaceae", "C3", "", "z", ""],
        ["B1.1", "accession", "", "C4", "Alloteropsis", "z", ""],
        ["B2.1", "accession", "", "C3", "", "z", ""],
    ]
    members = [
        ("A1", "A1.1", "41", "x", "A1"), ("A2", "A2.1", "42", "x", "A1"),   # species + eckloniana
        ("B1", "B1.1", "41", "x", "B1"), ("B2", "B2.1", "41", "x", "B1"),   # accessions disagree
        ("C1", "C1.1", "41", "x", "C1"),                                    # variable alone
    ]
    labels, _ = run(tmp_path, tax, {}, curated, members)
    assert labels["A1"]["pathway"] == "C3" and labels["A1"]["pathway_basis"] == "species"
    assert labels["B1"]["pathway"] == "" and labels["B1"]["cause"] == "members disagree"
    assert labels["C1"]["pathway"] == "" and labels["C1"]["cause"] == "variable"


def test_accession_rule_basis(tmp_path, tax):
    labels, _ = run(tmp_path, tax, {}, [["B1.1", "accession", "", "C4", "Alloteropsis", "z", ""]],
                    [("B1", "B1.1", "41", "x", "B1")])
    assert labels["B1"]["pathway_basis"] == "accession"
    assert labels["B1"]["pathway_lineage"] == "Alloteropsis"


def test_coarse_taxon_is_missing(tmp_path, tax):
    labels, _ = run(tmp_path, tax, {"a": [
        ["Andropogoneae", "tribe", "Poaceae", "C4", "Andropogoneae", "a", ""]]}, [],
        [tip("grass", "10")])
    assert labels["grass"]["pathway"] == "" and labels["grass"]["cause"] == "coarse taxon"


def test_deleted_taxid_falls_back_to_name_never_bare_genus(tmp_path, tax):
    labels, _ = run(tmp_path, tax, {"a": [["Zea", "genus", "Poaceae", "C4", "", "a", ""]]}, [],
                    [tip("named", "555", "Zea mays"), tip("var", "555", "Zea mays var. x"),
                     tip("genus", "555", "Zea"), tip("sp", "555", "Zea sp. 4")])
    assert labels["named"]["pathway"] == "C4"
    assert labels["var"]["pathway"] == "C4"              # binomial fallback
    assert labels["genus"]["cause"] == "deleted taxid"
    assert labels["sp"]["cause"] == "deleted taxid"


def test_bad_values_and_states_are_rejected(tmp_path, tax):
    with pytest.raises(SystemExit, match="double quote"):
        run(tmp_path, tax, {"a": [["Zea", "genus", "Poaceae", "C4", "", "a", 'say "hi"']]}, [],
            [tip("maize", "14")])
    with pytest.raises(SystemExit, match="pathway 'C5'"):
        run(tmp_path, tax, {"a": [["Zea", "genus", "Poaceae", "C5", "", "a", ""]]}, [],
            [tip("maize", "14")])
    with pytest.raises(SystemExit, match="absent"):
        run(tmp_path, tax, {"a": [["Zea", "genus", "Poaceae", "absent", "", "a", ""]]}, [],
            [tip("maize", "14")])
    with pytest.raises(SystemExit, match="not in sources.tsv"):
        run(tmp_path, tax, {"a": [["Zea", "genus", "Poaceae", "C4", "", "nope", ""]]}, [],
            [tip("maize", "14")])


def test_outputs_are_consistent(tmp_path, tax):
    run(tmp_path, tax, {"a": [["Panicum", "genus", "Poaceae", "mixed", "", "a", ""]]}, [],
        [tip("laxum", "17"), tip("rice", "20")])
    with open(tmp_path / "out.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [r["candidate_id"] for r in rows] == ["laxum", "rice"]
    assert list(rows[0]) == assign_pathway.OUTPUT_COLUMNS
    assert all((r["pathway"] == "") == (r["pathway_basis"] == "unresolved") for r in rows)
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["pathway"] == {"missing": 1, "C3": 1}
    with open(tmp_path / "unresolved.tsv") as handle:
        assert [r["candidate_id"] for r in csv.DictReader(handle, delimiter="\t")] == ["laxum"]


def test_suspect_accession_blanks_the_whole_tip(tmp_path, tax):
    curated = [["Zea", "genus", "Poaceae", "C4", "", "z", ""],
               ["M2.1", "accession", "", "suspect", "", "z", "identical to a C3 genus"]]
    members = [("M1", "M1.1", "14", "x", "M1"), ("M2", "M2.1", "14", "x", "M1"),
               ("N1", "N1.1", "14", "x", "N1")]
    labels, _ = run(tmp_path, tax, {}, curated, members)
    assert labels["M1"]["pathway"] == "" and labels["M1"]["cause"] == "suspect"
    assert labels["M1"]["pathway_basis"] == "unresolved"
    assert "identical to a C3 genus" in labels["M1"]["pathway_detail"]
    assert labels["N1"]["pathway"] == "C4"


def test_suspect_is_for_accessions_only(tmp_path, tax):
    with pytest.raises(SystemExit, match="accessions only"):
        run(tmp_path, tax, {}, [["Zea", "genus", "Poaceae", "suspect", "", "z", ""]],
            [tip("maize", "14")])
