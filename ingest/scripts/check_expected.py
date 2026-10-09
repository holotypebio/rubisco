#!/usr/bin/env python3
"""
Compare a finished run against an accession list with expected outcomes (the pilot).

For each accession: fetch status (ok / missing / skipped_oversize), outcome (the tier of
its rbcL candidates, or no_candidate), and optionally a reason code that must appear on
every candidate ("technical_duplicate" means technical_duplicate_of is set). Rows whose
expected outcome is 'observe' are reported but not checked. Exits non-zero on any
mismatch.

Usage (from the pilot working directory):
    python ../scripts/check_expected.py --expected ../defaults/pilot-accessions.tsv
"""

import argparse
import csv
import sys


def read_tsv(path: str) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--expected", required=True)
    parser.add_argument("--manifest", default="data/metadata/record-manifest.tsv")
    parser.add_argument("--download-manifest", default="data/metadata/download-manifest.tsv")
    parser.add_argument("--records", default="results/extract/records.tsv")
    parser.add_argument("--metadata", default="results/processed/rbcl-metadata.tsv")
    args = parser.parse_args()

    expected = [row for row in read_tsv(args.expected) if not row["accession"].startswith("#")]
    manifest = read_tsv(args.manifest)
    status = {row["request_id"]: row["status"] for row in read_tsv(args.download_manifest)}
    parsed = {row["accession"] for row in read_tsv(args.records)}
    candidates = {}
    for row in read_tsv(args.metadata):
        candidates.setdefault(row["accession"], []).append(row)

    def resolve(token):
        for row in manifest:
            if token in (row["request_id"], row["accession_version"]) or \
                    (row["accession"] == token and row["request_id"]):
                return row["request_id"]
        return token

    failures = 0
    for row in expected:
        accession = resolve(row["accession"])
        got_status = status.get(accession, "absent")
        rows = candidates.get(accession, [])
        if rows:
            tiers = sorted({r["tier"] for r in rows})
            outcome = tiers[0] if len(tiers) == 1 else "mixed:" + ",".join(tiers)
        elif accession in parsed:
            outcome = "no_candidate"
        else:
            outcome = ""
        reasons = ";".join(sorted({r["reasons"] for r in rows}))
        flags = ";".join(sorted({r["flags"] for r in rows}))
        problems = []
        if row["expected_status"] and got_status != row["expected_status"]:
            problems.append(f"status {got_status} != {row['expected_status']}")
        want = row["expected_outcome"]
        if want and want != "observe" and outcome != want:
            problems.append(f"outcome {outcome or '-'} != {want}")
        reason = row.get("expected_reason", "")
        if reason == "technical_duplicate":
            if not rows or not all(r["technical_duplicate_of"] for r in rows):
                problems.append("expected a technical duplicate")
        elif reason:
            if not rows:
                problems.append(f"reason {reason} expected but there are no candidates")
            elif not all(reason in r["reasons"].split(";") for r in rows):
                problems.append(f"reason {reason} missing (got {reasons or '-'})")
        mark = "FAIL" if problems else ("obs " if want == "observe" else "ok  ")
        failures += bool(problems)
        print(f"{mark} {accession:<14} {row['category']:<22} status={got_status:<16} "
              f"outcome={outcome or '-':<14} reasons={reasons or '-'} flags={flags or '-'}"
              + (f"  <- {'; '.join(problems)}" if problems else ""))
    print(f"\n{len(expected) - failures}/{len(expected)} rows as expected")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
