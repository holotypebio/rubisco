"""
Tests for assembling the published marker metadata: export_corpus.py writes the core columns,
merge_metadata.py appends trait sidecars.

Guards against: redirecting the core metadata changing its bytes (the one-off migration seeds
the new path with the old file), a sidecar whose ids or order drift from the core, a sidecar
column overwriting a core column, and short rows shifting values into the wrong columns.
"""

import json
import sys

import pytest

import export_corpus
import merge_metadata


def write(path, header, rows):
    path.write_text("\n".join("\t".join(r) for r in [header] + rows) + "\n")


# --- export_corpus --marker-metadata -------------------------------------------------------

def export_inputs(tmp_path):
    (tmp_path / "search.json").write_text(json.dumps({"count": 1, "snapshot_id": "t"}))
    write(tmp_path / "downloads.tsv", ["request_id", "uid", "status"], [["AB1.1", "1", "ok"]])
    write(tmp_path / "records.tsv", ["accession", "n_candidates", "record_length"],
          [["AB1.1", "1", "1500"]])
    write(tmp_path / "no_candidates.tsv", ["accession", "gene_values", "rbcl_gene_feature"], [])
    row = {column: "" for column in export_corpus.MARKER_COLUMNS}
    row.update({"candidate_id": "AB1.1_cds1", "accession": "AB1.1", "organism": "Zea mays",
                "tier": "core", "is_representative": "true", "analysis_length": "6",
                "reasons": "", "flags": "", "extraction": "ok", "clade": "angiosperms",
                "source_type": "gene_record", "selection_method": "gene_qualifier",
                "raw_length": "9", "seq_hash": "h", "technical_duplicate_of": "",
                "n_in_group": "1", "n_identical": "1", "species_key": "4577",
                "collapse_reason": "representative", "n_ambiguous": "0"})
    write(tmp_path / "metadata.tsv", list(row), [list(row.values())])
    (tmp_path / "analysis.fna").write_text(">AB1.1_cds1\nATGAAA\n")
    (tmp_path / "analysis.faa").write_text(">AB1.1_cds1\nMK\n")


def run_export(monkeypatch, tmp_path, out, extra=()):
    argv = ["export_corpus.py", "--search-json", str(tmp_path / "search.json"),
            "--download-manifest", str(tmp_path / "downloads.tsv"),
            "--records", str(tmp_path / "records.tsv"),
            "--no-candidates", str(tmp_path / "no_candidates.tsv"),
            "--metadata", str(tmp_path / "metadata.tsv"),
            "--analysis-fasta", str(tmp_path / "analysis.fna"),
            "--analysis-protein", str(tmp_path / "analysis.faa"),
            "--processed-dir", str(out / "processed"), "--reports-dir", str(out / "reports"),
            "--markers-dir", str(out / "markers"), *extra]
    monkeypatch.setattr(sys, "argv", argv)
    export_corpus.main()


def test_marker_metadata_path_does_not_change_bytes(monkeypatch, tmp_path):
    export_inputs(tmp_path)
    run_export(monkeypatch, tmp_path, tmp_path / "a")
    redirected = tmp_path / "b" / "processed" / "marker-metadata.tsv"
    run_export(monkeypatch, tmp_path, tmp_path / "b", ["--marker-metadata", str(redirected)])
    assert redirected.read_bytes() == (tmp_path / "a" / "markers" / "metadata.tsv").read_bytes()
    assert not (tmp_path / "b" / "markers" / "metadata.tsv").exists()
    assert (tmp_path / "b" / "markers" / "sequences.fasta").read_text() == ">AB1.1_cds1\nATGAAA\n"


# --- merge_metadata ------------------------------------------------------------------------

CORE = ["candidate_id\taccession\tclade", "a\tA.1\tangiosperms", "b\tB.1\tferns"]


def merge(tmp_path, core, *sidecars):
    (tmp_path / "core.tsv").write_text("\n".join(core) + "\n")
    paths = []
    for i, lines in enumerate(sidecars):
        path = tmp_path / f"side{i}.tsv"
        path.write_text("\n".join(lines) + "\n")
        paths.append(str(path))
    merge_metadata.merge(str(tmp_path / "core.tsv"), paths, str(tmp_path / "out.tsv"))
    return (tmp_path / "out.tsv").read_text().splitlines()


def test_sidecar_columns_append_and_core_lines_survive(tmp_path):
    out = merge(tmp_path, CORE, ["candidate_id\tpathway\tpathway_basis", "a\tC4\tgenus",
                                 "b\t\tunresolved"])
    assert out[0] == "candidate_id\taccession\tclade\tpathway\tpathway_basis"
    assert out[1] == "a\tA.1\tangiosperms\tC4\tgenus"
    assert out[2] == "b\tB.1\tferns\t\tunresolved"
    for core_line, line in zip(CORE, out):
        assert line.startswith(core_line + "\t")


def test_sidecar_ids_must_match_in_order(tmp_path):
    with pytest.raises(SystemExit, match="order must match"):
        merge(tmp_path, CORE, ["candidate_id\tpathway", "b\tC3", "a\tC4"])
    with pytest.raises(SystemExit, match="1 missing"):
        merge(tmp_path, CORE, ["candidate_id\tpathway", "a\tC4"])


def test_sidecar_cannot_repeat_a_core_column(tmp_path):
    with pytest.raises(SystemExit, match="clade"):
        merge(tmp_path, CORE, ["candidate_id\tclade", "a\tx", "b\ty"])


def test_short_sidecar_rows_fail(tmp_path):
    with pytest.raises(SystemExit, match="row 3 has 2 fields"):
        merge(tmp_path, CORE, ["candidate_id\tpathway\tpathway_basis", "a\tC4\tgenus", "b\tC3"])
