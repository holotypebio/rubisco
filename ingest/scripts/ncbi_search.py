#!/usr/bin/env python3
"""
Freeze the record set for one snapshot.

Query mode runs ESearch with the history server, then pages ESummary (XML version 2.0;
JSON is capped at 500 UIDs per call) over the full result set, 5,000 UIDs per page.
Accession mode (the pilot, and replays of a committed snapshot list) summarizes an
explicit accession list instead of running the query. A versioned accession (X.1)
matches only that version. NCBI still serves superseded versions, with ReplacedBy naming
the newer one, so a replay gets the snapshot's records rather than today's. An
unversioned accession resolves to the current version.

Writes:
  search.json          exact query, NCBI's translated query, count, time, versions, config
  record-manifest.tsv  one row per record: accession.version, length, source db, ...
  record-accessions.txt  the frozen accession.version list

Refuses to overwrite an existing search.json: re-running a live query into an existing
snapshot would silently mix two result sets. A new snapshot is a new working directory.

Usage:
    python ncbi_search.py --query 'rbcL[Gene Name] AND txid33090[Organism:exp]' \
        --search-json data/metadata/search.json \
        --manifest data/metadata/record-manifest.tsv \
        --accessions data/metadata/record-accessions.txt
"""

import argparse
import hashlib
import io
import json
import os
import platform
import sys
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ncbi_eutils import EutilsClient, log  # noqa: E402

MANIFEST_COLUMNS = [
    "request_id", "uid", "accession_version", "accession", "slen", "sourcedb", "genome",
    "completeness", "biomol", "moltype", "topology", "taxid", "organism", "title",
    "createdate", "updatedate", "status", "replacedby", "tech", "cdregion_count",
    "summary_status", "summary_error",
]

# ESummary XML field -> manifest column
SUMMARY_FIELDS = {
    "AccessionVersion": "accession_version", "Caption": "accession", "Slen": "slen",
    "SourceDb": "sourcedb", "Genome": "genome", "Completeness": "completeness",
    "Biomol": "biomol", "MolType": "moltype", "Topology": "topology", "TaxId": "taxid",
    "Organism": "organism", "Title": "title", "CreateDate": "createdate",
    "UpdateDate": "updatedate", "Status": "status", "ReplacedBy": "replacedby",
    "Tech": "tech",
}

# XML v2.0 nominally accepts 10,000 UIDs per call but returns only 9,999 when asked for
# 10,000 (verified 2026-10-08); a short page is treated as a failure, so stay well under
ESUMMARY_PAGE = 5000
ESUMMARY_ID_CHUNK = 200    # accession-mode chunk size
PAGE_TRIES = 3


def clean(value) -> str:
    """Make a value safe for a TSV cell."""
    if value is None:
        return ""
    return " ".join(str(value).split())


def parse_esummary_xml(body: bytes):
    """Parse an ESummary version 2.0 XML response.

    Returns (docs, errors): docs is a list of manifest-shaped dicts (one per
    DocumentSummary, including per-UID errors), errors is the list of top-level
    <ERROR> messages (e.g. 'Invalid uid ZZ999999.1 at position= 11').
    """
    docs = []
    errors = []
    for _event, elem in ET.iterparse(io.BytesIO(body), events=("end",)):
        if elem.tag == "ERROR":
            errors.append(clean(elem.text))
        elif elem.tag == "DocumentSummary":
            doc = {column: "" for column in MANIFEST_COLUMNS}
            doc["uid"] = elem.get("uid", "")
            error = elem.find("error")
            if error is not None:
                doc["summary_status"] = "error"
                doc["summary_error"] = clean(error.text)
            else:
                doc["summary_status"] = "ok"
                for tag, column in SUMMARY_FIELDS.items():
                    child = elem.find(tag)
                    if child is not None:
                        doc[column] = clean(child.text)
                stats = elem.find("Statistics")
                if stats is not None:
                    for stat in stats:
                        if stat.get("type") == "cdregion" and stat.get("subtype") is None:
                            doc["cdregion_count"] = stat.get("count", "")
            docs.append(doc)
            elem.clear()
    return docs, errors


def run_query(client: EutilsClient, db: str, query: str):
    body = client.request("esearch.fcgi", {
        "db": db, "term": query, "usehistory": "y", "retmax": 0, "retmode": "json",
    })
    result = json.loads(body)["esearchresult"]
    if "ERROR" in result:
        sys.exit(f"Error: ESearch failed: {result['ERROR']}")
    errorlist = result.get("errorlist") or {}
    if any(errorlist.get(key) for key in ("phrasesnotfound", "fieldsnotfound")):
        sys.exit(f"Error: ESearch could not interpret the query: {errorlist}")

    count = int(result["count"])
    webenv = result["webenv"]
    query_key = result["querykey"]
    log(f"ESearch: {count:,} records for {query!r}")
    log(f"  translated: {result.get('querytranslation')!r}")

    docs = []
    for retstart in range(0, count, ESUMMARY_PAGE):
        expected = min(ESUMMARY_PAGE, count - retstart)
        for attempt in range(1, PAGE_TRIES + 1):
            page_body = client.request("esummary.fcgi", {
                "db": db, "query_key": query_key, "WebEnv": webenv,
                "retstart": retstart, "retmax": ESUMMARY_PAGE, "version": "2.0",
            })
            page, errors = parse_esummary_xml(page_body)
            if not errors and len(page) == expected:
                break
            log(f"  ESummary page at {retstart}: got {len(page)}/{expected} summaries, "
                f"errors={errors[:3]} (attempt {attempt}/{PAGE_TRIES})")
        else:
            sys.exit(f"Error: ESummary page at retstart={retstart} incomplete after "
                     f"{PAGE_TRIES} attempts (history may have expired; nothing was written)")
        docs.extend(page)
        log(f"  summarized {len(docs):,}/{count:,}")

    for doc in docs:
        doc["request_id"] = doc["accession_version"] if doc["summary_status"] == "ok" else ""

    search_info = {
        "mode": "query",
        "query": query,
        "query_translation": result.get("querytranslation"),
        "translation_stack": result.get("translationstack"),
        "count": count,
    }
    return search_info, docs


def read_accessions_file(path: str) -> list:
    """Read accessions from a plain list or a TSV with an 'accession' column."""
    tokens = []
    with open(path) as handle:
        lines = [line.rstrip("\n") for line in handle]
    lines = [line for line in lines if line.strip() and not line.lstrip().startswith("#")]
    if lines and "\t" in lines[0] and "accession" in lines[0].split("\t"):
        column = lines[0].split("\t").index("accession")
        tokens = [line.split("\t")[column].strip() for line in lines[1:]]
    else:
        tokens = [line.split()[0] for line in lines]
    seen = set()
    unique = []
    for token in tokens:
        if token and token not in seen:
            seen.add(token)
            unique.append(token)
    return unique


def run_accessions(client: EutilsClient, db: str, accessions: list):
    docs_by_version = {}
    docs_by_caption = {}
    all_errors = []
    for start in range(0, len(accessions), ESUMMARY_ID_CHUNK):
        chunk = accessions[start:start + ESUMMARY_ID_CHUNK]
        body = client.request("esummary.fcgi", {
            "db": db, "id": ",".join(chunk), "version": "2.0",
        })
        docs, errors = parse_esummary_xml(body)
        all_errors.extend(errors)
        for doc in docs:
            if doc["summary_status"] == "ok":
                docs_by_version[doc["accession_version"]] = doc
                docs_by_caption.setdefault(doc["accession"], doc)

    rows = []
    for token in accessions:
        # Captions are unversioned, so only an unversioned token can match one: a versioned
        # token never falls back to another version of the same accession
        doc = docs_by_version.get(token) or docs_by_caption.get(token)
        if doc is not None:
            row = dict(doc)
            row["request_id"] = row["accession_version"]
        else:
            row = {column: "" for column in MANIFEST_COLUMNS}
            row["request_id"] = token
            row["summary_status"] = "error"
            matching = [error for error in all_errors if token in error]
            row["summary_error"] = matching[0] if matching else "not returned by ESummary"
        rows.append(row)

    n_superseded = sum(1 for r in rows if r["summary_status"] == "ok" and r["replacedby"])
    log(f"ESummary: {sum(r['summary_status'] == 'ok' for r in rows)}/{len(rows)} "
        f"accessions resolved; {n_superseded} have since been replaced by a newer version")
    search_info = {
        "mode": "accessions",
        "query": None,
        "query_translation": None,
        "translation_stack": None,
        "count": len(accessions),
        "n_superseded": n_superseded,
    }
    return search_info, rows


def check_manifest(rows: list, count: int):
    if len(rows) != count:
        sys.exit(f"Error: manifest has {len(rows)} rows but the search count is {count}")
    uids = [row["uid"] for row in rows if row["uid"]]
    if len(uids) != len(set(uids)):
        sys.exit("Error: duplicate UIDs in the manifest")
    request_ids = [row["request_id"] for row in rows if row["request_id"]]
    if len(request_ids) != len(set(request_ids)):
        sys.exit("Error: duplicate accession.versions in the manifest")


def write_atomic(path: str, text: str):
    tmp = f"{path}.tmp"
    with open(tmp, "w") as handle:
        handle.write(text)
    os.replace(tmp, path)


def tool_versions() -> dict:
    import Bio
    import requests
    return {"python": platform.python_version(), "biopython": Bio.__version__,
            "requests": requests.__version__}


def main():
    parser = argparse.ArgumentParser(description="Freeze the NCBI record set for a snapshot")
    parser.add_argument("--db", default="nuccore")
    parser.add_argument("--query", help="Entrez query (query mode)")
    parser.add_argument("--accessions-file", default="",
                        help="Accession list or TSV with an 'accession' column (pilot or "
                             "snapshot replay); overrides --query")
    parser.add_argument("--snapshot-id", default="", help="Default: UTC date of the search")
    parser.add_argument("--config-json", default="{}",
                        help="Workflow config, recorded verbatim in search.json")
    parser.add_argument("--rate", type=float, default=0)
    parser.add_argument("--timeout", type=float, default=300)
    parser.add_argument("--max-tries", type=int, default=6)
    parser.add_argument("--search-json", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--accessions", required=True)
    args = parser.parse_args()

    if os.path.exists(args.search_json):
        sys.exit(f"Error: {args.search_json} already exists. This snapshot is frozen; start a "
                 f"new snapshot in a new working directory instead of re-querying.")
    if not args.accessions_file and not args.query:
        sys.exit("Error: give --query or --accessions-file")

    client = EutilsClient(rate=args.rate, timeout=args.timeout, max_tries=args.max_tries)
    retrieved = datetime.now(timezone.utc)

    if args.accessions_file:
        accessions = read_accessions_file(args.accessions_file)
        search_info, rows = run_accessions(client, args.db, accessions)
        with open(args.accessions_file, "rb") as handle:
            search_info["accessions_file"] = args.accessions_file
            search_info["accessions_file_sha256"] = hashlib.sha256(handle.read()).hexdigest()
    else:
        search_info, rows = run_query(client, args.db, args.query)

    check_manifest(rows, search_info["count"])

    n_errors = sum(row["summary_status"] != "ok" for row in rows)
    info = {
        "snapshot_id": args.snapshot_id or retrieved.strftime("%Y-%m-%d"),
        "db": args.db,
        **search_info,
        "n_manifest_rows": len(rows),
        "n_summary_errors": n_errors,
        "retrieved_utc": retrieved.isoformat(timespec="seconds"),
        "tool_versions": tool_versions(),
        "api_key_used": client.api_key_used,
        "email_set": bool(client.email),
        "config": json.loads(args.config_json),
    }

    for path in (args.search_json, args.manifest, args.accessions):
        Path(path).parent.mkdir(parents=True, exist_ok=True)

    manifest_lines = ["\t".join(MANIFEST_COLUMNS)]
    manifest_lines += ["\t".join(clean(row[c]) for c in MANIFEST_COLUMNS) for row in rows]
    write_atomic(args.manifest, "\n".join(manifest_lines) + "\n")
    write_atomic(args.accessions,
                 "".join(f"{row['request_id']}\n" for row in rows if row["request_id"]))
    # search.json last: its presence marks a complete, frozen search
    write_atomic(args.search_json, json.dumps(info, indent=2) + "\n")

    log(f"Wrote {len(rows):,} manifest rows ({n_errors} without a summary); "
        f"snapshot {info['snapshot_id']}")


if __name__ == "__main__":
    main()
