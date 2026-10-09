#!/usr/bin/env python3
"""
Download the frozen record set as GenBank flat files, in resumable, validated batches.

One process owns all requests, so the NCBI request rate is enforced exactly (a pool of
threads shares one rate limiter). Each batch is archived atomically as
records_dir/batch-NNNNN.gb.gz with a JSON sidecar, then made read-only. On restart,
batches whose sidecar says ok and whose sha256 still matches are skipped, so an
interrupted run resumes without re-downloading or duplicating anything. A batch whose
archived bytes no longer match their sidecar is an error, never silently re-fetched:
re-fetching could mix annotation updates into a frozen snapshot.

An HTTP 200 does not mean a complete batch. EFetch silently drops IDs it cannot serve,
returns a duplicated ID twice, and reports errors as plain text with status 200. A batch
is accepted only after the response is split into records, each record's sequence length
is checked against its LOCUS line, and the set of returned VERSIONs is reconciled against
the request. IDs still missing are re-requested one at a time, then recorded as missing.

Batch files are deliberately not Snakemake outputs: Snakemake deletes declared outputs
before re-running a job, which would destroy the archive.

Usage:
    python ncbi_fetch.py --manifest data/metadata/record-manifest.tsv \
        --records-dir data/records --batches data/metadata/batches.tsv \
        --download-manifest data/metadata/download-manifest.tsv \
        --unresolved data/metadata/unresolved.tsv
"""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import stat
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ncbi_eutils import EutilsClient, log  # noqa: E402

BATCH_COLUMNS = ["batch_id", "n_records", "total_bases", "request_ids"]
DOWNLOAD_COLUMNS = ["request_id", "uid", "batch_id", "status", "attempts", "batch_sha256"]
UNRESOLVED_COLUMNS = ["request_id", "uid", "status", "reason"]

NCBI_ERROR_RE = re.compile(r"^\s*Error:", re.MULTILINE)
RECORD_END_RE = re.compile(r"^//[ \t]*\r?$\n?", re.MULTILINE)
# "rc" (record count) appears on WGS master records, which carry no sequence
LOCUS_LENGTH_RE = re.compile(r"\b(\d+)\s+(?:bp|aa|rc)\b")
SEQUENCE_JUNK = str.maketrans("", "", "0123456789 \t\r\n")


class BatchValidationError(Exception):
    """The response is not a complete, well-formed set of records; retry it."""


class ArchiveError(Exception):
    """An archived batch no longer matches its sidecar."""


@dataclass
class RecordScan:
    version: str
    locus_length: int
    seq_length: int
    has_sequence: bool


# ---------------------------------------------------------------------------
# Batch planning
# ---------------------------------------------------------------------------

def plan_batches(rows: list, max_records: int, max_bases: int, isolate_bases: int,
                 max_record_slen: int):
    """Group requestable manifest rows into batches.

    Records longer than max_record_slen are skipped (in practice whole nuclear
    chromosomes whose rbcL annotation is a plastid-DNA insertion). Records of at least
    isolate_bases get a batch of their own. Rows without a request_id (no summary in
    query mode) cannot be requested.

    Returns (batches, skipped, unrequestable); batches is a list of lists of
    (request_id, slen) in manifest order.
    """
    batches, skipped, unrequestable = [], [], []
    current, current_bases = [], 0
    for row in rows:
        request_id = row["request_id"]
        if not request_id:
            unrequestable.append(row)
            continue
        slen = int(row["slen"] or 0)
        if slen > max_record_slen:
            skipped.append(row)
            continue
        if slen >= isolate_bases:
            batches.append([(request_id, slen)])
            continue
        if current and (len(current) >= max_records or current_bases + slen > max_bases):
            batches.append(current)
            current, current_bases = [], 0
        current.append((request_id, slen))
        current_bases += slen
    if current:
        batches.append(current)
    return batches, skipped, unrequestable


def batch_id(index: int) -> str:
    return f"{index:05d}"


def format_batches(batches: list) -> str:
    lines = ["\t".join(BATCH_COLUMNS)]
    for i, batch in enumerate(batches, 1):
        lines.append("\t".join([batch_id(i), str(len(batch)), str(sum(s for _, s in batch)),
                                ",".join(r for r, _ in batch)]))
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Response validation
# ---------------------------------------------------------------------------

def scan_genbank(text: str):
    """Split a GenBank flat-file response into records and check its structure.

    Returns (scans, messages): scans is a list of RecordScan, messages is any NCBI
    error text found outside records (e.g. the letter-spaced 'Failed to understand id').
    Raises BatchValidationError for anything else: a body that is not records, text
    outside records, a truncated final record, or a sequence shorter than its LOCUS line.
    """
    if not text.strip():
        return [], []
    if "LOCUS" not in text and NCBI_ERROR_RE.search(text):
        return [], [" ".join(text.split())[:300]]
    if not text.lstrip().startswith("LOCUS"):
        raise BatchValidationError(f"response does not start with LOCUS: {text.lstrip()[:120]!r}")

    chunks = RECORD_END_RE.split(text)
    trailing = chunks.pop()
    messages = []
    if trailing.strip():
        if NCBI_ERROR_RE.match(trailing) and "LOCUS" not in trailing:
            messages.append(" ".join(trailing.split())[:300])
        else:
            raise BatchValidationError(
                f"text after the final record terminator (truncated?): {trailing.strip()[:120]!r}")

    scans = []
    for chunk in chunks:
        body = chunk.lstrip()
        if not body.startswith("LOCUS"):
            raise BatchValidationError(f"record does not start with LOCUS: {body[:120]!r}")
        lines = body.split("\n", 1)
        match = LOCUS_LENGTH_RE.search(lines[0])
        if not match:
            raise BatchValidationError(f"unparseable LOCUS line: {lines[0]!r}")
        locus_length = int(match.group(1))
        version = ""
        accession = ""
        for line in body.splitlines():
            if line.startswith("VERSION"):
                fields = line.split()
                version = fields[1] if len(fields) > 1 else ""
                break
            if line.startswith("ACCESSION") and not accession:
                fields = line.split()
                accession = fields[1] if len(fields) > 1 else ""
        version = version or accession
        if not version:
            raise BatchValidationError(f"record without VERSION/ACCESSION: {lines[0]!r}")
        origin = re.search(r"^ORIGIN.*$", body, re.MULTILINE)
        if origin:
            seq_length = len(body[origin.end():].translate(SEQUENCE_JUNK))
            if seq_length != locus_length:
                raise BatchValidationError(
                    f"{version}: sequence has {seq_length} bases, LOCUS says {locus_length}")
            scans.append(RecordScan(version, locus_length, seq_length, True))
        else:
            # No sequence even with gbwithparts: a property of the record, not a transient
            # fault. Kept, and flagged later by extraction as an undefined sequence.
            scans.append(RecordScan(version, locus_length, 0, False))
    return scans, messages


def reconcile(scans: list, requested: list):
    """Compare returned VERSIONs with the request. Returns (missing, extra, duplicates)."""
    returned = [scan.version for scan in scans]
    seen, duplicates = set(), []
    for version in returned:
        if version in seen:
            duplicates.append(version)
        seen.add(version)
    requested_set = set(requested)
    missing = [r for r in requested if r not in seen]
    extra = sorted(seen - requested_set)
    return missing, extra, sorted(set(duplicates))


# ---------------------------------------------------------------------------
# Archive I/O
# ---------------------------------------------------------------------------

def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def batch_paths(records_dir: Path, bid: str):
    return records_dir / f"batch-{bid}.gb.gz", records_dir / f"batch-{bid}.json"


def load_completed(records_dir: Path, bid: str, request_ids: list):
    """Return the sidecar of a completed batch, None if it must be fetched.

    Raises ArchiveError if a sidecar exists but no longer matches its batch.
    """
    gz_path, sidecar_path = batch_paths(records_dir, bid)
    if not sidecar_path.exists():
        return None
    with open(sidecar_path) as handle:
        sidecar = json.load(handle)
    if sidecar.get("status") != "ok":
        return None
    if sidecar.get("requested") != request_ids:
        raise ArchiveError(f"batch {bid}: archived request list differs from the batch plan")
    if not gz_path.exists():
        raise ArchiveError(f"batch {bid}: sidecar exists but {gz_path.name} is missing")
    actual = sha256_file(gz_path)
    if actual != sidecar.get("sha256"):
        raise ArchiveError(f"batch {bid}: sha256 {actual} does not match sidecar "
                           f"{sidecar.get('sha256')}")
    return sidecar


def write_readonly_atomic(path: Path, data: bytes):
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(tmp, path)


def make_readonly(path: Path):
    os.chmod(path, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)


def archive_batch(records_dir: Path, bid: str, raw: bytes, sidecar: dict) -> dict:
    gz_path, sidecar_path = batch_paths(records_dir, bid)
    # mtime=0 and no embedded filename, so identical bytes always compress identically
    gz_bytes = gzip.compress(raw, compresslevel=6, mtime=0)
    sidecar = dict(sidecar)
    sidecar.update({
        "status": "ok",
        "file": gz_path.name,
        "sha256": hashlib.sha256(gz_bytes).hexdigest(),
        "sha256_uncompressed": hashlib.sha256(raw).hexdigest(),
        "bytes": len(gz_bytes),
        "bytes_uncompressed": len(raw),
    })
    write_readonly_atomic(gz_path, gz_bytes)
    write_readonly_atomic(sidecar_path, (json.dumps(sidecar, indent=1) + "\n").encode())
    make_readonly(gz_path)
    make_readonly(sidecar_path)
    return sidecar


# ---------------------------------------------------------------------------
# Fetching
# ---------------------------------------------------------------------------

def efetch(client, db: str, ids: list) -> bytes:
    return client.request("efetch.fcgi", {
        "db": db, "id": ",".join(ids), "rettype": "gbwithparts", "retmode": "text",
    })


def decode(body: bytes) -> str:
    return body.decode("utf-8", errors="replace")


def fetch_batch(client, db: str, bid: str, batch: list, records_dir: Path,
                batch_tries: int, sleep=time.sleep) -> dict:
    request_ids = [r for r, _ in batch]
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    attempts = 0
    for attempt in range(1, batch_tries + 1):
        attempts = attempt
        body = efetch(client, db, request_ids)
        try:
            scans, messages = scan_genbank(decode(body))
            missing, extra, duplicates = reconcile(scans, request_ids)
            if extra or duplicates:
                raise BatchValidationError(f"unexpected records: extra={extra[:5]} "
                                           f"duplicates={duplicates[:5]}")
            break
        except BatchValidationError as error:
            if attempt == batch_tries:
                raise
            delay = min(120, 5 * 2 ** (attempt - 1))
            log(f"  batch {bid}: {error} (attempt {attempt}/{batch_tries}); "
                f"retrying in {delay}s")
            sleep(delay)

    parts = [body if body.endswith(b"\n") else body + b"\n"] if scans else []
    refetched, still_missing = [], []
    for request_id in missing:
        single = efetch(client, db, [request_id])
        try:
            single_scans, single_messages = scan_genbank(decode(single))
        except BatchValidationError as error:
            single_scans, single_messages = [], [str(error)]
        messages.extend(single_messages)
        if [scan.version for scan in single_scans] == [request_id]:
            parts.append(single if single.endswith(b"\n") else single + b"\n")
            refetched.append(request_id)
            scans.extend(single_scans)
        else:
            still_missing.append(request_id)

    sidecar = {
        "batch_id": bid,
        "requested": request_ids,
        "received": [scan.version for scan in scans],
        "missing": still_missing,
        "refetched_singly": refetched,
        "no_sequence": [scan.version for scan in scans if not scan.has_sequence],
        "ncbi_messages": messages[:20],
        "attempts": attempts,
        "started_utc": started,
        "finished_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    return archive_batch(records_dir, bid, b"".join(parts), sidecar)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def read_tsv(path: str) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def write_tsv(path: str, columns: list, rows: list):
    tmp = f"{path}.tmp"
    with open(tmp, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(c, "")) for c in columns) + "\n")
    os.replace(tmp, path)


def main():
    parser = argparse.ArgumentParser(description="Fetch GenBank records in resumable batches")
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--records-dir", required=True)
    parser.add_argument("--batches", required=True, help="Batch plan (written once)")
    parser.add_argument("--download-manifest", required=True)
    parser.add_argument("--unresolved", required=True)
    parser.add_argument("--db", default="nuccore")
    parser.add_argument("--max-records", type=int, default=500)
    parser.add_argument("--max-bases", type=int, default=15_000_000)
    parser.add_argument("--isolate-bases", type=int, default=500_000)
    parser.add_argument("--max-record-slen", type=int, default=2_000_000)
    parser.add_argument("--max-unresolved-fraction", type=float, default=0.001)
    parser.add_argument("--workers", type=int, default=0, help="0 = 3 without an API key, 8 with")
    parser.add_argument("--rate", type=float, default=0)
    parser.add_argument("--timeout", type=float, default=300)
    parser.add_argument("--max-tries", type=int, default=6)
    parser.add_argument("--batch-tries", type=int, default=4)
    args = parser.parse_args()

    rows = read_tsv(args.manifest)
    batches, skipped, unrequestable = plan_batches(
        rows, args.max_records, args.max_bases, args.isolate_bases, args.max_record_slen)
    plan_text = format_batches(batches)
    batches_path = Path(args.batches)
    if batches_path.exists():
        if batches_path.read_text() != plan_text:
            sys.exit(f"Error: the batch plan differs from the existing {batches_path}. The "
                     f"manifest or batching parameters changed after downloading started; "
                     f"restore them, or start a new snapshot.")
    else:
        batches_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = batches_path.with_name(batches_path.name + ".tmp")
        tmp.write_text(plan_text)
        os.replace(tmp, batches_path)

    records_dir = Path(args.records_dir)
    records_dir.mkdir(parents=True, exist_ok=True)
    n_records = sum(len(b) for b in batches)
    log(f"Plan: {n_records:,} records in {len(batches):,} batches; {len(skipped)} skipped as "
        f"oversize (> {args.max_record_slen:,} bp); {len(unrequestable)} without a summary")

    sidecars, todo = {}, []
    for i, batch in enumerate(batches, 1):
        bid = batch_id(i)
        try:
            sidecar = load_completed(records_dir, bid, [r for r, _ in batch])
        except ArchiveError as error:
            sys.exit(f"Error: {error}. The archive is frozen; investigate rather than re-fetch.")
        if sidecar is None:
            todo.append((bid, batch))
        else:
            sidecars[bid] = sidecar
    log(f"Resume: {len(sidecars):,} batches already archived, {len(todo):,} to fetch")

    client = EutilsClient(rate=args.rate, timeout=args.timeout, max_tries=args.max_tries)
    workers = args.workers or (8 if client.api_key_used else 3)
    log(f"Fetching with {workers} workers at <= {client.rate:g} requests/s "
        f"(API key: {'yes' if client.api_key_used else 'no'})")

    failed = {}
    start = time.monotonic()
    done_bytes = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(fetch_batch, client, args.db, bid, batch, records_dir,
                               args.batch_tries): bid for bid, batch in todo}
        for n, future in enumerate(as_completed(futures), 1):
            bid = futures[future]
            try:
                sidecar = future.result()
            except Exception as error:  # report every failed batch, keep the rest going
                failed[bid] = f"{type(error).__name__}: {client.redact(str(error))}"
                log(f"[{n}/{len(todo)}] batch {bid} FAILED: {failed[bid]}")
                continue
            sidecars[bid] = sidecar
            done_bytes += sidecar["bytes_uncompressed"]
            elapsed = time.monotonic() - start
            log(f"[{n}/{len(todo)}] batch {bid}: {len(sidecar['received'])}/"
                f"{len(sidecar['requested'])} records, {sidecar['bytes_uncompressed'] / 1e6:.1f} MB"
                f"{', missing ' + str(len(sidecar['missing'])) if sidecar['missing'] else ''}"
                f" ({done_bytes / 1e6 / max(elapsed, 1e-9):.1f} MB/s)")

    if failed:
        sys.exit(f"Error: {len(failed)} batches failed and were not archived; re-run to resume. "
                 f"First failures: {dict(list(failed.items())[:5])}")

    status, batch_of, sha_of, attempts_of = {}, {}, {}, {}
    for i, batch in enumerate(batches, 1):
        sidecar = sidecars[batch_id(i)]
        missing = set(sidecar["missing"])
        for request_id, _ in batch:
            status[request_id] = "missing" if request_id in missing else "ok"
            batch_of[request_id] = sidecar["batch_id"]
            sha_of[request_id] = sidecar["sha256"]
            attempts_of[request_id] = sidecar["attempts"]

    download_rows, unresolved_rows = [], []
    for row in rows:
        request_id = row["request_id"]
        if not request_id:
            record_status, reason = "summary_error", row["summary_error"]
        elif request_id in status:
            record_status = status[request_id]
            reason = "not returned by EFetch" if record_status == "missing" else ""
        else:
            record_status = "skipped_oversize"
            reason = f"slen {row['slen']} > {args.max_record_slen}"
        download_rows.append({
            "request_id": request_id, "uid": row["uid"], "batch_id": batch_of.get(request_id, ""),
            "status": record_status, "attempts": attempts_of.get(request_id, ""),
            "batch_sha256": sha_of.get(request_id, ""),
        })
        if record_status != "ok":
            unresolved_rows.append({"request_id": request_id, "uid": row["uid"],
                                    "status": record_status, "reason": reason})

    counts = {}
    for row in download_rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    log(f"Records: {counts} of {len(rows):,} requested")
    for row in unresolved_rows:
        log(f"  unresolved: {row['request_id'] or 'uid:' + row['uid']} {row['status']} "
            f"{row['reason']}")

    n_unresolved = counts.get("missing", 0) + counts.get("summary_error", 0)
    fraction = n_unresolved / max(len(rows), 1)
    if fraction > args.max_unresolved_fraction:
        sys.exit(f"Error: {n_unresolved} of {len(rows)} records unresolved ({fraction:.4%}) "
                 f"exceeds max_unresolved_fraction {args.max_unresolved_fraction:.4%}. "
                 f"Archived batches are kept; investigate before continuing.")

    write_tsv(args.unresolved, UNRESOLVED_COLUMNS, unresolved_rows)
    write_tsv(args.download_manifest, DOWNLOAD_COLUMNS, download_rows)


if __name__ == "__main__":
    main()
