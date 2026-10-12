#!/usr/bin/env python3
"""
Write the tiered rbcL corpus, the exclusion report, the reconciliation summary, and the
single-marker input that phylogenetic/ consumes.

FASTA conventions (stable; see ingest/README.md):
  results/extract/rbcl-extracted.fna  raw feature.extract() sequence, as annotated
                                      (may include the codon_start offset and the stop)
  every other .fna                    analysis CDS: starts at codon_start, terminal stop
                                      removed, trailing partial codon trimmed, so the
                                      length is a multiple of 3
  .faa                                translation of the analysis CDS (table 11), no '*'
                                      in core

corpus-summary.json reconciles every stage: records requested -> received / missing /
skipped -> parsed -> with and without rbcL candidates -> candidates -> tiers -> tree
input. The arithmetic is asserted before anything is written.

Usage:
    python export_corpus.py --search-json data/metadata/search.json \
        --download-manifest data/metadata/download-manifest.tsv \
        --records results/extract/records.tsv \
        --no-candidates results/extract/no-candidate-records.tsv \
        --metadata results/processed/rbcl-metadata.tsv \
        --analysis-fasta results/extract/rbcl-analysis.fna \
        --analysis-protein results/extract/rbcl-analysis.faa \
        --processed-dir results/processed --reports-dir results/reports \
        --markers-dir results/markers/rbcL \
        --marker-metadata results/processed/marker-metadata.tsv

--marker-metadata redirects the core marker metadata (default: <markers-dir>/metadata.tsv).
The workflow writes it to results/processed/ and publishes metadata.tsv only after trait
sidecars are appended (merge_metadata.py), so the core columns never change with curation.
"""

import argparse
import csv
import json
import os
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

MARKER_COLUMNS = [
    "candidate_id", "accession", "organism", "species", "genus", "family", "order", "class",
    "phylum", "clade", "taxid", "length", "tier", "five_prime_complete", "three_prime_complete",
    "source_type", "sourcedb", "geo_loc_name", "collection_date", "seq_hash", "n_in_group",
    "n_identical",
]
EXCLUSION_COLUMNS = ["level", "id", "accession", "status", "reasons", "detail"]
TIER_FILES = {"core": "rbcl-core", "near_complete": "rbcl-near-complete", "partial": "rbcl-partial"}


def read_tsv(path: str) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def read_fasta(path: str):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


class AtomicWriter:
    def __init__(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self.path = path
        self.handle = open(f"{path}.tmp", "w")

    def write(self, text: str):
        self.handle.write(text)

    def commit(self):
        self.handle.close()
        os.replace(f"{self.path}.tmp", self.path)


def tsv_line(row: dict, columns: list) -> str:
    return "\t".join(str(row.get(c, "")) for c in columns) + "\n"


def summarize_lengths(lengths: list) -> dict:
    if not lengths:
        return {}
    return {"min": min(lengths), "median": statistics.median(lengths), "max": max(lengths)}


def main():
    parser = argparse.ArgumentParser(description="Export the tiered rbcL corpus")
    parser.add_argument("--search-json", required=True)
    parser.add_argument("--download-manifest", required=True)
    parser.add_argument("--records", required=True)
    parser.add_argument("--no-candidates", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--analysis-fasta", required=True)
    parser.add_argument("--analysis-protein", required=True)
    parser.add_argument("--processed-dir", required=True)
    parser.add_argument("--reports-dir", required=True)
    parser.add_argument("--markers-dir", required=True)
    parser.add_argument("--marker-metadata",
                        help="core marker metadata path (default: <markers-dir>/metadata.tsv)")
    args = parser.parse_args()

    search = json.loads(Path(args.search_json).read_text())
    downloads = read_tsv(args.download_manifest)
    records = read_tsv(args.records)
    no_candidates = read_tsv(args.no_candidates)
    metadata = read_tsv(args.metadata)

    # --- reconciliation --------------------------------------------------------------
    status_counts = Counter(row["status"] for row in downloads)
    n_requested = len(downloads)
    n_received = status_counts.get("ok", 0)
    n_with = sum(int(row["n_candidates"]) > 0 for row in records)
    n_candidates_from_records = sum(int(row["n_candidates"]) for row in records)
    tiers = Counter(row["tier"] for row in metadata)
    representatives = [row for row in metadata if row["is_representative"] == "true"]

    checks = {
        "manifest_rows_equal_search_count": n_requested == search["count"],
        "requested_equals_status_sum": n_requested == sum(status_counts.values()),
        "parsed_records_equal_received": len(records) == n_received,
        "parsed_record_ids_equal_received_ids":
            {r["accession"] for r in records} == {d["request_id"] for d in downloads
                                                  if d["status"] == "ok"},
        "with_plus_without_equals_parsed": n_with + len(no_candidates) == len(records),
        "candidates_equal_record_sum": len(metadata) == n_candidates_from_records,
        "tiers_sum_to_candidates": sum(tiers.values()) == len(metadata),
        "unique_candidate_ids": len({r["candidate_id"] for r in metadata}) == len(metadata),
    }
    failed = [name for name, ok in checks.items() if not ok]
    if failed:
        sys.exit(f"Error: reconciliation failed: {failed}\n"
                 f"  requested={n_requested} status={dict(status_counts)} parsed={len(records)} "
                 f"with={n_with} without={len(no_candidates)} candidates={len(metadata)}")

    # --- sequences ----------------------------------------------------------------------
    tier_of = {row["candidate_id"]: row["tier"] for row in metadata}
    rep_ids = {row["candidate_id"] for row in representatives}
    processed = Path(args.processed_dir)
    markers = Path(args.markers_dir)
    writers = {tier: AtomicWriter(processed / f"{stem}.fna") for tier, stem in TIER_FILES.items()}
    writers["core_faa"] = AtomicWriter(processed / "rbcl-core.faa")
    writers["markers"] = AtomicWriter(markers / "sequences.fasta")

    seen_markers = 0
    tree_lengths = []
    for name, sequence in read_fasta(args.analysis_fasta):
        tier = tier_of.get(name)
        if tier in writers:
            writers[tier].write(f">{name}\n{sequence}\n")
        if name in rep_ids:
            writers["markers"].write(f">{name}\n{sequence}\n")
            seen_markers += 1
            tree_lengths.append(len(sequence))
    for name, protein in read_fasta(args.analysis_protein):
        if tier_of.get(name) == "core":
            writers["core_faa"].write(f">{name}\n{protein}\n")
    if seen_markers != len(rep_ids):
        sys.exit(f"Error: {len(rep_ids)} tree representatives but {seen_markers} sequences found")

    # --- marker metadata ----------------------------------------------------------------
    marker_meta = AtomicWriter(Path(args.marker_metadata) if args.marker_metadata
                               else markers / "metadata.tsv")
    marker_meta.write("\t".join(MARKER_COLUMNS) + "\n")
    for row in representatives:
        marker_meta.write(tsv_line({**row, "length": row["analysis_length"]}, MARKER_COLUMNS))

    # --- exclusions ---------------------------------------------------------------------
    exclusions = AtomicWriter(Path(args.reports_dir) / "exclusions.tsv")
    exclusions.write("\t".join(EXCLUSION_COLUMNS) + "\n")
    for row in downloads:
        if row["status"] != "ok":
            exclusions.write(tsv_line({
                "level": "record", "id": row["request_id"] or f"uid:{row['uid']}",
                "accession": row["request_id"], "status": row["status"],
                "reasons": row["status"], "detail": ""}, EXCLUSION_COLUMNS))
    for row in no_candidates:
        detail = f"gene_values={row['gene_values']}"
        if row["rbcl_gene_feature"] == "true":
            detail += "; rbcL gene feature without a CDS"
        exclusions.write(tsv_line({
            "level": "record", "id": row["accession"], "accession": row["accession"],
            "status": "no_candidate", "reasons": "no_rbcl_cds", "detail": detail},
            EXCLUSION_COLUMNS))
    for row in metadata:
        if row["tier"] == "excluded":
            exclusions.write(tsv_line({
                "level": "candidate", "id": row["candidate_id"], "accession": row["accession"],
                "status": "excluded", "reasons": row["reasons"],
                "detail": row["extraction"] if row["extraction"] != "ok" else ""},
                EXCLUSION_COLUMNS))

    # --- summary ------------------------------------------------------------------------
    reasons = Counter(r for row in metadata for r in row["reasons"].split(";") if r)
    flags = Counter(f for row in metadata for f in row["flags"].split(";") if f)
    by_clade = defaultdict(lambda: Counter())
    for row in metadata:
        by_clade[row["clade"]]["candidates"] += 1
        by_clade[row["clade"]][row["tier"]] += 1
        if row["is_representative"] == "true":
            by_clade[row["clade"]]["tree_input"] += 1
    record_length = {r["accession"]: int(r["record_length"]) for r in records}
    genome_records = [r for r in records if int(r["record_length"]) >= 50_000]
    by_source_type = defaultdict(lambda: Counter())
    for row in metadata:
        by_source_type[row["source_type"]][row["tier"]] += 1

    summary = {
        "snapshot_id": search.get("snapshot_id"),
        "mode": search.get("mode"),
        "query": search.get("query"),
        "query_translation": search.get("query_translation"),
        "records": {
            "requested": n_requested,
            "status": dict(status_counts),
            "parsed": len(records),
            "with_rbcl_candidate": n_with,
            "without_rbcl_candidate": len(no_candidates),
            "rbcl_gene_feature_without_cds": sum(r["rbcl_gene_feature"] == "true"
                                                 for r in no_candidates),
        },
        "candidates": {
            "total": len(metadata),
            "extraction": dict(Counter(row["extraction"].split(":")[0] if row["extraction"] != "ok"
                                       else "ok" for row in metadata)),
            "selection_method": dict(Counter(row["selection_method"] for row in metadata)),
            "tier": dict(tiers),
            "tier_by_source_type": {k: dict(v) for k, v in sorted(by_source_type.items())},
            "reasons": dict(reasons.most_common()),
            "flags": dict(flags.most_common()),
        },
        "genome_record_recovery": {
            "genome_records_parsed": len(genome_records),
            "genome_records_with_candidate": sum(int(r["n_candidates"]) > 0
                                                 for r in genome_records),
            "candidates_by_tier": dict(by_source_type.get("genome_record", Counter())),
            "max_extracted_length_from_genome_records": max(
                (int(row["raw_length"] or 0) for row in metadata
                 if record_length.get(row["accession"], 0) >= 50_000), default=0),
        },
        "duplicates": {
            "distinct_sequences_all_tiers": len({row["seq_hash"] for row in metadata
                                                 if row["seq_hash"]}),
            "distinct_sequences_core": len({row["seq_hash"] for row in metadata
                                            if row["tier"] == "core"}),
            "technical_duplicates": sum(bool(row["technical_duplicate_of"]) for row in metadata),
        },
        "tree_input": {
            "sequences": len(representatives),
            "by_tier": dict(Counter(row["tier"] for row in representatives)),
            "species": len({row["species_key"] for row in representatives}),
            "collapse_reason": dict(Counter(row["collapse_reason"] for row in metadata
                                            if row["collapse_reason"])),
            "with_ambiguous_bases": sum(int(row["n_ambiguous"] or 0) > 0
                                        for row in representatives),
            "length": summarize_lengths(tree_lengths),
            "by_clade": dict(Counter(row["clade"] for row in representatives).most_common()),
        },
        "by_clade": {k: dict(v) for k, v in sorted(by_clade.items())},
        "checks": checks,
    }

    for writer in writers.values():
        writer.commit()
    marker_meta.commit()
    exclusions.commit()
    summary_path = Path(args.reports_dir) / "corpus-summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Tiers {dict(tiers)}; tree input {len(representatives)} sequences", file=sys.stderr)


if __name__ == "__main__":
    main()
