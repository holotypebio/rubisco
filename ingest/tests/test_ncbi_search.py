"""
Tests for ESummary parsing and snapshot freezing.

Guards against: losing records whose summary has missing fields, treating a per-UID
error as a real record, a manifest that silently disagrees with the search count, and
re-running a live query into an already-frozen snapshot.
"""

import sys

import pytest

import ncbi_search

ESUMMARY = b"""<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE eSummaryResult PUBLIC "-//NLM//DTD esummary nuccore 20250813//EN" "https://eutils.ncbi.nlm.nih.gov/eutils/dtd/20250813/esummary_nuccore.dtd">
<eSummaryResult>
  <ERROR>Invalid uid ZZ999999.1 at position= 11</ERROR>
<DocumentSummarySet status="OK">
<DocumentSummary uid="11497503"><Caption>NC_002202</Caption><Title>Spinacia oleracea plastid, complete genome</Title><CreateDate>2000/04/20</CreateDate><UpdateDate>2023/04/03</UpdateDate><TaxId>3562</TaxId><Slen>150725</Slen><Biomol>genomic</Biomol><MolType>dna</MolType><Topology>circular</Topology><SourceDb>refseq</SourceDb><Genome>plastid</Genome><Completeness>complete</Completeness><Organism>Spinacia oleracea</Organism><Statistics><Stat type="Length" count="150725"/><Stat type="cdregion" count="20"/><Stat type="cdregion" subtype="CDS" count="20"/></Statistics><AccessionVersion>NC_002202.1</AccessionVersion></DocumentSummary>
<DocumentSummary uid="7636084"><Caption>AJ400848</Caption><Slen>150725</Slen><SourceDb>insd</SourceDb><AccessionVersion>AJ400848.1</AccessionVersion></DocumentSummary>
<DocumentSummary uid="999"><error>cannot get document summary</error></DocumentSummary>
</DocumentSummarySet>
</eSummaryResult>
"""


def test_parse_esummary_xml():
    docs, errors = ncbi_search.parse_esummary_xml(ESUMMARY)
    assert errors == ["Invalid uid ZZ999999.1 at position= 11"]
    assert [d["uid"] for d in docs] == ["11497503", "7636084", "999"]
    spinach = docs[0]
    assert spinach["accession_version"] == "NC_002202.1"
    assert spinach["slen"] == "150725" and spinach["sourcedb"] == "refseq"
    assert spinach["cdregion_count"] == "20"
    sparse = docs[1]
    assert sparse["completeness"] == "" and sparse["accession_version"] == "AJ400848.1"
    assert docs[2]["summary_status"] == "error"


def test_read_accessions_file_tsv_and_plain(tmp_path):
    tsv = tmp_path / "a.tsv"
    tsv.write_text("accession\tcategory\n# comment\nNC_002202.1\tref\nAJ400848\tdup\n"
                   "NC_002202.1\tref\n")
    assert ncbi_search.read_accessions_file(str(tsv)) == ["NC_002202.1", "AJ400848"]
    plain = tmp_path / "a.txt"
    plain.write_text("X83639.1\n\nL13347.1 extra\n")
    assert ncbi_search.read_accessions_file(str(plain)) == ["X83639.1", "L13347.1"]


REPLAY_ESUMMARY = b"""<?xml version="1.0" encoding="UTF-8" ?>
<eSummaryResult>
  <ERROR>Invalid uid AB000002.1 at position= 2</ERROR>
<DocumentSummarySet status="OK">
<DocumentSummary uid="101"><Caption>AB000001</Caption><ReplacedBy>AB000001.2</ReplacedBy><AccessionVersion>AB000001.1</AccessionVersion></DocumentSummary>
<DocumentSummary uid="202"><Caption>AB000002</Caption><AccessionVersion>AB000002.2</AccessionVersion></DocumentSummary>
<DocumentSummary uid="303"><Caption>AJ400848</Caption><AccessionVersion>AJ400848.1</AccessionVersion></DocumentSummary>
</DocumentSummarySet>
</eSummaryResult>
"""


class FakeClient:
    def __init__(self, body):
        self.body = body

    def request(self, endpoint, params):
        return self.body


def test_run_accessions_matches_versions_exactly():
    """A replay pins the snapshot's versions: a superseded version is kept (and counted),
    and a version NCBI does not serve becomes an error row rather than taking another
    version of the same accession. Unversioned tokens still resolve by accession."""
    tokens = ["AB000001.1", "AB000002.1", "AB000002.2", "AJ400848"]
    info, rows = ncbi_search.run_accessions(FakeClient(REPLAY_ESUMMARY), "nuccore", tokens)
    by_token = dict(zip(tokens, rows))
    assert by_token["AB000001.1"]["request_id"] == "AB000001.1"
    assert by_token["AB000001.1"]["replacedby"] == "AB000001.2"
    assert by_token["AB000002.1"]["summary_status"] == "error"
    assert by_token["AB000002.1"]["request_id"] == "AB000002.1"
    assert "Invalid uid AB000002.1" in by_token["AB000002.1"]["summary_error"]
    assert by_token["AB000002.2"]["request_id"] == "AB000002.2"
    assert by_token["AJ400848"]["request_id"] == "AJ400848.1"
    assert info["n_superseded"] == 1
    ncbi_search.check_manifest(rows, info["count"])


def test_check_manifest_rejects_count_mismatch_and_duplicates():
    rows = [{"uid": "1", "request_id": "A.1"}, {"uid": "2", "request_id": "B.1"}]
    ncbi_search.check_manifest(rows, 2)
    with pytest.raises(SystemExit):
        ncbi_search.check_manifest(rows, 3)
    with pytest.raises(SystemExit):
        ncbi_search.check_manifest(rows + [{"uid": "3", "request_id": "A.1"}], 3)


def test_refuses_to_overwrite_frozen_snapshot(monkeypatch, tmp_path):
    search_json = tmp_path / "search.json"
    search_json.write_text("{}")
    monkeypatch.setattr(sys, "argv", [
        "ncbi_search.py", "--query", "rbcL[Gene Name]", "--search-json", str(search_json),
        "--manifest", str(tmp_path / "m.tsv"), "--accessions", str(tmp_path / "a.txt")])
    with pytest.raises(SystemExit, match="frozen"):
        ncbi_search.main()
    assert search_json.read_text() == "{}"
