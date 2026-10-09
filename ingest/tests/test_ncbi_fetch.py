"""
Tests for batch planning, response validation, atomic archiving and resume.

EFetch answers HTTP 200 while silently dropping IDs, returning duplicates, or replacing
the whole body with an error message, so completeness can only come from parsing and
reconciling the response. These tests guard against accepting a short, truncated or
garbled batch, re-downloading (and so possibly mixing) a frozen snapshot on resume, and
failing to notice an archived batch that was altered after the fact.
"""

import json
import sys

import pytest

import ncbi_fetch
from genbank_helpers import make_genbank


def record_text(accession, length=60):
    return make_genbank("ACGT" * (length // 4), [], accession=accession)


def body(*accessions):
    return "".join(record_text(a) for a in accessions).encode()


# --- planning -------------------------------------------------------------------------

def manifest_row(request_id, slen, uid="1"):
    return {"request_id": request_id, "slen": str(slen), "uid": uid, "summary_error": ""}


def test_plan_batches_caps_isolation_and_skip():
    rows = ([manifest_row(f"A{i}.1", 1000) for i in range(7)]
            + [manifest_row("BIG.1", 600_000), manifest_row("HUGE.1", 5_000_000),
               manifest_row("", 0)]
            + [manifest_row(f"B{i}.1", 150_000) for i in range(3)])
    batches, skipped, unrequestable = ncbi_fetch.plan_batches(
        rows, max_records=3, max_bases=200_000, isolate_bases=500_000, max_record_slen=2_000_000)
    sizes = [[r for r, _ in b] for b in batches]
    assert sizes[0] == ["A0.1", "A1.1", "A2.1"]
    assert sizes[1] == ["A3.1", "A4.1", "A5.1"]
    assert ["BIG.1"] in sizes                                  # isolated
    assert all(sum(s for _, s in b) <= 200_000 or len(b) == 1 for b in batches)
    assert [r["request_id"] for r in skipped] == ["HUGE.1"]
    assert len(unrequestable) == 1
    again = ncbi_fetch.plan_batches(rows, 3, 200_000, 500_000, 2_000_000)[0]
    assert again == batches                                    # deterministic


# --- validation -----------------------------------------------------------------------

def test_scan_accepts_complete_records():
    scans, messages = ncbi_fetch.scan_genbank(body("AA000001", "AA000002").decode())
    assert [s.version for s in scans] == ["AA000001.1", "AA000002.1"]
    assert messages == []


def test_scan_rejects_truncated_response():
    text = body("AA000001", "AA000002").decode()
    with pytest.raises(ncbi_fetch.BatchValidationError):
        ncbi_fetch.scan_genbank(text[: len(text) - 200])


def test_scan_rejects_html_and_stray_text():
    with pytest.raises(ncbi_fetch.BatchValidationError):
        ncbi_fetch.scan_genbank("<html><body>Service unavailable</body></html>")
    with pytest.raises(ncbi_fetch.BatchValidationError):
        ncbi_fetch.scan_genbank(body("AA000001").decode() + "<ERROR>oops</ERROR>\n")


def test_scan_rejects_short_sequence():
    text = body("AA000001").decode().replace("acgtacgtac gtacgtacgt", "acgtacgtac gtacgt")
    with pytest.raises(ncbi_fetch.BatchValidationError, match="LOCUS says"):
        ncbi_fetch.scan_genbank(text)


def test_scan_reports_ncbi_error_body_as_no_records():
    message = "Error: F a i l e d  t o  u n d e r s t a n d  i d :  Z Z 9 9 9 9 9 9 . 1\n"
    scans, messages = ncbi_fetch.scan_genbank(message)
    assert scans == [] and messages


def test_scan_keeps_record_without_sequence():
    text = make_genbank("", [], accession="CC000001", contig=("join(X1.1:1..100)", 100))
    scans, _ = ncbi_fetch.scan_genbank(text)
    assert scans[0].has_sequence is False


def test_scan_accepts_wgs_master_record():
    """A WGS master's LOCUS line gives a record count ('14 rc') and it has no sequence."""
    text = make_genbank("", [], accession="JBMYHK000000000", contig=("x", 14)).replace(
        "14 bp    DNA", "14 rc    DNA").replace("CONTIG      x", "WGS         JBMYHK010000001-JBMYHK010000014")
    scans, _ = ncbi_fetch.scan_genbank(text)
    assert scans[0].version == "JBMYHK000000000.1"
    assert scans[0].has_sequence is False


def test_reconcile():
    scans, _ = ncbi_fetch.scan_genbank(body("AA000001", "AA000001", "ZZ000009").decode())
    missing, extra, duplicates = ncbi_fetch.reconcile(scans, ["AA000001.1", "BB000002.1"])
    assert missing == ["BB000002.1"]
    assert extra == ["ZZ000009.1"]
    assert duplicates == ["AA000001.1"]


# --- fetching, archiving, resume -------------------------------------------------------

class FakeClient:
    """Serves records from a dict; IDs not in it are silently dropped, like EFetch."""

    def __init__(self, records, fail_ids=(), duplicate=False):
        self.records = records
        self.fail_ids = set(fail_ids)
        self.duplicate = duplicate
        self.calls = []
        self.api_key_used = False
        self.rate = 3

    def redact(self, text):
        return text

    def request(self, endpoint, params):
        ids = params["id"].split(",")
        self.calls.append(ids)
        if self.fail_ids & set(ids):
            raise ConnectionError("simulated network failure")
        found = [i for i in ids if i in self.records]
        if self.duplicate:
            found = found + found[:1]
        if not found:
            return b"Error: F a i l e d  t o  u n d e r s t a n d  i d\n"
        return "".join(self.records[i] for i in found).encode()


def served(*accessions):
    return {f"{a}.1": record_text(a) for a in accessions}


def test_fetch_batch_refetches_missing_singly_then_records_missing(tmp_path):
    client = FakeClient(served("AA000001", "AA000002"))
    batch = [("AA000001.1", 60), ("AA000002.1", 60), ("ZZ999999.1", 0)]
    sidecar = ncbi_fetch.fetch_batch(client, "nuccore", "00001", batch, tmp_path, 2,
                                     sleep=lambda s: None)
    assert sidecar["missing"] == ["ZZ999999.1"]
    assert sidecar["received"] == ["AA000001.1", "AA000002.1"]
    assert client.calls[-1] == ["ZZ999999.1"]
    gz, js = ncbi_fetch.batch_paths(tmp_path, "00001")
    assert gz.exists() and js.exists()
    assert not (gz.stat().st_mode & 0o222)                     # read-only


def test_fetch_batch_retries_then_fails_on_duplicates(tmp_path):
    client = FakeClient(served("AA000001"), duplicate=True)
    with pytest.raises(ncbi_fetch.BatchValidationError):
        ncbi_fetch.fetch_batch(client, "nuccore", "00001", [("AA000001.1", 60)], tmp_path, 3,
                               sleep=lambda s: None)
    assert len(client.calls) == 3
    assert not ncbi_fetch.batch_paths(tmp_path, "00001")[0].exists()


def test_archive_is_reproducible(tmp_path):
    """Same bytes in, same sha256 out: no timestamp or filename in the gzip header."""
    raw = body("AA000001")
    shas = []
    for name in ("a", "b"):
        directory = tmp_path / name
        directory.mkdir()
        shas.append(ncbi_fetch.archive_batch(directory, "00001", raw, {})["sha256"])
    assert shas[0] == shas[1]


def write_manifest(path, accessions):
    columns = ["request_id", "uid", "slen", "summary_status", "summary_error"]
    lines = ["\t".join(columns)]
    for i, accession in enumerate(accessions):
        lines.append("\t".join([accession, str(i + 1), "60", "ok", ""]))
    path.write_text("\n".join(lines) + "\n")


def run_main(monkeypatch, tmp_path, client, extra_args=()):
    monkeypatch.setattr(ncbi_fetch, "EutilsClient", lambda **kwargs: client)
    argv = ["ncbi_fetch.py", "--manifest", str(tmp_path / "manifest.tsv"),
            "--records-dir", str(tmp_path / "records"), "--batches", str(tmp_path / "batches.tsv"),
            "--download-manifest", str(tmp_path / "download.tsv"),
            "--unresolved", str(tmp_path / "unresolved.tsv"),
            "--max-records", "2", "--workers", "1", "--batch-tries", "1", *extra_args]
    monkeypatch.setattr(sys, "argv", argv)
    ncbi_fetch.main()


def test_interrupted_run_resumes_without_refetching(monkeypatch, tmp_path):
    accessions = ["AA000001.1", "AA000002.1", "AA000003.1", "AA000004.1", "AA000005.1"]
    write_manifest(tmp_path / "manifest.tsv", accessions)
    records = served("AA000001", "AA000002", "AA000003", "AA000004", "AA000005")

    first = FakeClient(records, fail_ids={"AA000003.1"})       # batch 2 fails
    with pytest.raises(SystemExit):
        run_main(monkeypatch, tmp_path, first)
    archived = sorted(p.name for p in (tmp_path / "records").glob("*.gb.gz"))
    assert archived == ["batch-00001.gb.gz", "batch-00003.gb.gz"]
    before = {p.name: p.stat().st_mtime_ns for p in (tmp_path / "records").iterdir()}

    second = FakeClient(records)
    run_main(monkeypatch, tmp_path, second)
    assert second.calls == [["AA000003.1", "AA000004.1"]]       # only the failed batch
    for name, mtime in before.items():
        assert (tmp_path / "records" / name).stat().st_mtime_ns == mtime
    download = (tmp_path / "download.tsv").read_text().splitlines()
    assert len(download) == 1 + len(accessions)
    assert all(line.split("\t")[3] == "ok" for line in download[1:])


def test_tampered_archive_is_an_error(monkeypatch, tmp_path):
    write_manifest(tmp_path / "manifest.tsv", ["AA000001.1"])
    run_main(monkeypatch, tmp_path, FakeClient(served("AA000001")))
    gz = tmp_path / "records" / "batch-00001.gb.gz"
    gz.chmod(0o644)
    gz.write_bytes(gz.read_bytes() + b"x")
    with pytest.raises(SystemExit, match="does not match sidecar"):
        run_main(monkeypatch, tmp_path, FakeClient(served("AA000001")))


def test_changed_batch_plan_is_refused(monkeypatch, tmp_path):
    write_manifest(tmp_path / "manifest.tsv", ["AA000001.1", "AA000002.1", "AA000003.1"])
    run_main(monkeypatch, tmp_path, FakeClient(served("AA000001", "AA000002", "AA000003")))
    with pytest.raises(SystemExit, match="batch plan differs"):
        run_main(monkeypatch, tmp_path, FakeClient({}), extra_args=["--max-records", "1"])


def test_unresolved_fraction_gate(monkeypatch, tmp_path):
    write_manifest(tmp_path / "manifest.tsv", ["AA000001.1", "ZZ999999.1"])
    with pytest.raises(SystemExit, match="exceeds max_unresolved_fraction"):
        run_main(monkeypatch, tmp_path, FakeClient(served("AA000001")))
    run_main(monkeypatch, tmp_path, FakeClient(served("AA000001")),
             extra_args=["--max-unresolved-fraction", "0.6"])
    unresolved = (tmp_path / "unresolved.tsv").read_text().splitlines()
    assert unresolved[1].split("\t")[:3] == ["ZZ999999.1", "2", "missing"]
    sidecar = json.loads((tmp_path / "records" / "batch-00001.json").read_text())
    assert sidecar["missing"] == ["ZZ999999.1"]
