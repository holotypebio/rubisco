#!/usr/bin/env python3
"""
Extract rbcL CDS candidates from the archived GenBank batches.

Each batch is parsed in a worker process (records are streamed one at a time, so memory
stays flat even for plastome batches); results are merged in batch order, so outputs are
deterministic regardless of worker scheduling. Any batch that Biopython cannot parse
fails the whole step: the archive is the authority and must be fully readable.

Writes (all keyed by candidate_id = {accession.version}_cds{feature_index}, where the
feature index counts from 0 = source within the archived record):
  candidates.tsv           one row per candidate: record, source, CDS and QC fields
  records.tsv              one row per parsed record: accession, batch, n_candidates
  no-candidate-records.tsv records with no rbcL CDS, with the /gene values seen
  rbcl-extracted.fna       raw feature.extract() sequence, exactly as annotated
  rbcl-analysis.fna        analysis CDS: in frame, stop removed, length a multiple of 3, any
                           upstream-start extension trimmed, reviewed read errors masked as N
  rbcl-analysis.faa        translation of the analysis CDS

Usage:
    python extract_rbcl.py --download-manifest data/metadata/download-manifest.tsv \
        --records-dir data/records --reference defaults/reference/NP_054944.1.faa \
        --masks defaults/sequence-masks.tsv --outdir results/extract --threads 8
"""

import argparse
import csv
import gzip
import os
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

from Bio import BiopythonParserWarning, SeqIO

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbcl_cds  # noqa: E402

RECORD_FIELDS = [
    "accession", "title", "record_length", "topology", "molecule_type", "division",
    "record_date", "organism", "taxid", "mol_type", "organelle", "voucher", "isolate",
    "strain", "cultivar", "collection_date", "geo_loc_name", "lat_lon", "isolation_source",
    "bioproject", "biosample", "pubmed_ids", "unverified", "refseq_derived_from",
]
CDS_FIELDS = [
    "candidate_id", "feature_index", "selection_method", "n_candidates_in_record", "gene",
    "product", "protein_id", "location", "strand", "n_parts", "codon_start",
    "codon_start_valid", "transl_table", "transl_table_source", "pseudo", "exception",
    "transl_except", "editing_note", "five_prime_complete", "three_prime_complete",
    "extraction", "raw_length", "analysis_length", "trim_5p", "trim_3p", "start_codon",
    "start_codon_valid", "has_terminal_stop", "internal_stops", "n_ambiguous",
    "translation_check", "translation_differences", "translation_first_difference",
    "ref_identity", "ref_aligned_aa", "ref_aa_start", "ref_aa_end", "qry_aa_start",
    "qry_aa_end", "ref_coverage", "n_term_extension", "c_term_extension", "n_term_trimmed",
    "n_masked_codons", "seq_hash",
]
CANDIDATE_COLUMNS = ["candidate_id", "batch"] + [f for f in RECORD_FIELDS] + \
    [f for f in CDS_FIELDS if f != "candidate_id"]
RECORD_COLUMNS = ["accession", "batch", "record_length", "n_candidates"]
NO_CANDIDATE_COLUMNS = ["accession", "batch", "title", "record_length", "organelle", "n_cds",
                        "rbcl_gene_feature", "gene_values", "rubisco_products"]

_ALIGNER = None
_MASKS = {}


def tsv_value(value) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return " ".join(str(value).split())


def init_worker(reference_protein: str, masks: dict):
    global _ALIGNER, _MASKS
    _MASKS = masks
    warnings.simplefilter("ignore", BiopythonParserWarning)
    _ALIGNER = rbcl_cds.ReferenceAligner(reference_protein)


def process_batch(task):
    batch, path = task
    candidates, records, no_candidates, sequences = [], [], [], []
    with gzip.open(path, "rt") as handle:
        try:
            for record in SeqIO.parse(handle, "genbank"):
                process_record(record, batch, candidates, records, no_candidates, sequences)
        except Exception as error:
            raise RuntimeError(f"batch {batch} ({path}): {type(error).__name__}: {error}") from error
    return batch, candidates, records, no_candidates, sequences


def process_record(record, batch, candidates, records, no_candidates, sequences):
    info = rbcl_cds.record_info(record)
    found = rbcl_cds.select_candidates(record)
    records.append({"accession": record.id, "batch": batch,
                    "record_length": len(record), "n_candidates": len(found)})
    if not found:
        cds = [f for f in record.features if f.type == "CDS"]
        gene_values = sorted({g for f in record.features if f.type in ("CDS", "gene")
                              for g in f.qualifiers.get("gene", [])})
        products = sorted({rbcl_cds.qualifier(f, "product") for f in cds
                           if rbcl_cds.RUBISCO_RE.search(rbcl_cds.qualifier(f, "product"))})
        no_candidates.append({
            "accession": record.id, "batch": batch, "title": info["title"],
            "record_length": len(record), "organelle": info["organelle"],
            "n_cds": len(cds), "rbcl_gene_feature": bool(rbcl_cds.rbcl_gene_features(record)),
            "gene_values": ";".join(gene_values[:30]),
            "rubisco_products": ";".join(products[:10]),
        })
        return
    rbcl_genes = rbcl_cds.rbcl_gene_features(record)
    for index, feature, method in found:
        row, seqs = rbcl_cds.analyze_candidate(record, index, feature, method, rbcl_genes)
        row.update(info)
        row["batch"] = batch
        row["n_candidates_in_record"] = len(found)
        row.update(_ALIGNER.align(seqs["protein"]) if seqs else
                   rbcl_cds.align_to_reference(None, "", ""))
        rbcl_cds.trim_n_terminal_extension(row, seqs)
        rbcl_cds.apply_masks(row, seqs, _MASKS.get(row["candidate_id"]))
        candidates.append(row)
        if seqs:
            sequences.append((row["candidate_id"], seqs))


def read_reference(path: str) -> str:
    record = next(SeqIO.parse(path, "fasta"))
    return str(record.seq).upper()


def batch_tasks(download_manifest: str, records_dir: Path) -> list:
    with open(download_manifest, newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        batches = sorted({row["batch_id"] for row in rows if row["batch_id"]})
    tasks = []
    for batch in batches:
        path = records_dir / f"batch-{batch}.gb.gz"
        if not path.exists():
            sys.exit(f"Error: {path} is listed in the download manifest but missing")
        tasks.append((batch, str(path)))
    return tasks


class Outputs:
    """Write every output to a temporary path and rename only after success."""

    def __init__(self, outdir: Path):
        outdir.mkdir(parents=True, exist_ok=True)
        self.paths = {
            "candidates": outdir / "candidates.tsv",
            "records": outdir / "records.tsv",
            "no_candidates": outdir / "no-candidate-records.tsv",
            "raw": outdir / "rbcl-extracted.fna",
            "analysis": outdir / "rbcl-analysis.fna",
            "protein": outdir / "rbcl-analysis.faa",
        }
        self.handles = {key: open(f"{path}.tmp", "w") for key, path in self.paths.items()}
        self.write_header("candidates", CANDIDATE_COLUMNS)
        self.write_header("records", RECORD_COLUMNS)
        self.write_header("no_candidates", NO_CANDIDATE_COLUMNS)

    def write_header(self, key, columns):
        self.handles[key].write("\t".join(columns) + "\n")

    def write_rows(self, key, columns, rows):
        handle = self.handles[key]
        for row in rows:
            handle.write("\t".join(tsv_value(row.get(c, "")) for c in columns) + "\n")

    def write_fasta(self, key, name, sequence):
        self.handles[key].write(f">{name}\n{sequence}\n")

    def commit(self):
        for key, handle in self.handles.items():
            handle.close()
            os.replace(f"{self.paths[key]}.tmp", self.paths[key])


def main():
    parser = argparse.ArgumentParser(description="Extract rbcL CDS candidates from GenBank batches")
    parser.add_argument("--download-manifest", required=True)
    parser.add_argument("--records-dir", required=True)
    parser.add_argument("--reference", required=True, help="Reference rbcL protein FASTA")
    parser.add_argument("--masks", required=True,
                        help="Reviewed codon masks (TSV), applied after N-terminal trimming")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()

    tasks = batch_tasks(args.download_manifest, Path(args.records_dir))
    reference = read_reference(args.reference)
    masks = rbcl_cds.read_masks(args.masks)
    print(f"Extracting from {len(tasks)} batches with {args.threads} workers "
          f"(reference {len(reference)} aa; {len(masks)} masked candidates)",
          file=sys.stderr, flush=True)

    outputs = Outputs(Path(args.outdir))
    totals = {"records": 0, "with_candidates": 0, "candidates": 0, "extracted": 0}
    unmasked = set(masks)
    with Pool(args.threads, initializer=init_worker, initargs=(reference, masks)) as pool:
        for n, (batch, candidates, records, no_candidates, sequences) in enumerate(
                pool.imap(process_batch, tasks, chunksize=1), 1):
            outputs.write_rows("candidates", CANDIDATE_COLUMNS, candidates)
            unmasked.difference_update(row["candidate_id"] for row in candidates)
            outputs.write_rows("records", RECORD_COLUMNS, records)
            outputs.write_rows("no_candidates", NO_CANDIDATE_COLUMNS, no_candidates)
            for name, seqs in sequences:
                outputs.write_fasta("raw", name, seqs["raw"])
                if seqs["analysis"]:
                    outputs.write_fasta("analysis", name, seqs["analysis"])
                    outputs.write_fasta("protein", name, seqs["protein"])
            totals["records"] += len(records)
            totals["with_candidates"] += len(records) - len(no_candidates)
            totals["candidates"] += len(candidates)
            totals["extracted"] += len(sequences)
            if n % 50 == 0 or n == len(tasks):
                print(f"  [{n}/{len(tasks)}] {totals}", file=sys.stderr, flush=True)
    if unmasked:
        raise SystemExit(f"{len(unmasked)} masked candidates were not extracted: "
                         f"{sorted(unmasked)[:10]}")
    outputs.commit()
    print(f"Done: {totals}", file=sys.stderr)


if __name__ == "__main__":
    main()
