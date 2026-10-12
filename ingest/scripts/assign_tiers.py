#!/usr/bin/env python3
"""
Assign each rbcL candidate to a dataset tier, with explicit reason codes, and map
duplicates to tree representatives.

Tiers:
  core           validated complete CDS: the main modeling corpus and the tree input
  near_complete  valid frame and rbcL identity, reference coverage >= near-complete
                 threshold; missing ends recorded
  partial        valid frame and rbcL identity, lower coverage (e.g. rbcL-a barcodes)
  excluded       anything with a hard failure; product-name-only matches are listed
                 here as review_product_name_only

`reasons` lists every gate a candidate failed (';'-joined), so a threshold can be
revisited without re-reading the archive. `flags` are informational and never change a
tier (alternative start codon, default translation table, N/C-terminal extension
relative to the reference, length outside the 1,350-1,500 nt screen).

Duplicates:
  - A RefSeq record whose COMMENT says it was derived from / is identical to an INSDC
    record in the corpus, with the same analysis sequence, is a technical duplicate.
  - Tree representatives: among tree-eligible candidates (tier in --tree-tiers, not a
    technical duplicate), one per (analysis-sequence hash, species taxid). Identical
    sequences from different species are all kept. Tie-break: earlier --tree-tiers
    entry (core first), then INSDC before RefSeq, then earliest create date, then
    accession, then feature index.
  - A tip from a later tree tier (near-complete) whose sequence is contained in a longer
    tip of the same species is folded into that tip (collapse_reason
    contained_in_longer). Complete genes are never folded.

Usage:
    python assign_tiers.py --search-json data/metadata/search.json \
        --candidates results/extract/candidates.tsv \
        --manifest data/metadata/record-manifest.tsv \
        --taxonomy results/taxonomy/taxonomy.tsv \
        --analysis-fasta results/extract/rbcl-analysis.fna \
        --metadata results/processed/rbcl-metadata.tsv \
        --duplicate-map results/processed/rbcl-duplicate-map.tsv
"""

import argparse
import csv
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

REFSEQ_ACCESSION_RE = re.compile(r"^[A-Z]{2}_")

# Gates that exclude a candidate from every tier
HARD_REASONS = {
    "extraction_failed", "review_product_name_only", "multiple_candidates_in_record",
    "non_plastid_organelle", "rna_molecule", "unverified_record", "pseudo",
    "translation_exception_annotated", "translation_mismatch", "internal_stop",
    "no_terminal_stop", "not_multiple_of_3", "invalid_start_codon", "invalid_codon_start",
    "mixed_strand", "low_identity", "short_alignment", "empty_sequence",
}
# Gates that only keep a candidate out of core
CORE_ONLY_REASONS = {"partial_5p", "partial_3p", "codon_start_not_1", "ambiguous_bases",
                     "low_coverage"}

METADATA_COLUMNS = [
    # provenance
    "candidate_id", "accession", "uid", "feature_index", "snapshot_id", "batch",
    # record
    "title", "record_length", "topology", "sourcedb", "esummary_genome", "molecule_type",
    "mol_type", "organelle", "division", "createdate", "updatedate", "unverified",
    "refseq_derived_from", "source_type",
    # taxonomy
    "organism", "taxid", "taxid_resolved", "species_taxid", "species", "genus", "family",
    "order", "class", "phylum", "kingdom", "clade",
    # sample
    "voucher", "isolate", "strain", "cultivar", "collection_date", "geo_loc_name", "lat_lon",
    "isolation_source",
    # cross-references
    "protein_id", "biosample", "bioproject", "pubmed_ids",
    # CDS annotation
    "gene", "product", "selection_method", "n_candidates_in_record", "location", "strand",
    "n_parts", "codon_start", "codon_start_valid", "transl_table", "transl_table_source",
    "pseudo", "exception", "transl_except", "editing_note", "five_prime_complete",
    "three_prime_complete", "start_codon", "start_codon_valid", "has_terminal_stop",
    # quality control
    "extraction", "raw_length", "analysis_length", "trim_5p", "trim_3p", "n_ambiguous",
    "internal_stops", "translation_check", "translation_differences",
    "translation_first_difference", "ref_identity", "ref_aligned_aa", "ref_aa_start",
    "ref_aa_end", "qry_aa_start", "qry_aa_end", "ref_coverage", "n_term_extension",
    "c_term_extension", "n_term_trimmed", "n_masked_codons",
    # outcome
    "tier", "reasons", "flags", "seq_hash", "technical_duplicate_of", "species_key",
    "representative_id", "is_representative", "collapse_reason", "n_in_group", "n_identical",
]
DUPLICATE_MAP_COLUMNS = [
    "candidate_id", "accession", "tier", "seq_hash", "species_key", "technical_duplicate_of",
    "representative_id", "is_representative", "collapse_reason", "n_in_group", "n_identical",
    "n_species_with_seq", "n_genera_with_seq",
]


def read_tsv(path: str) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def write_tsv(path: str, columns: list, rows: list):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    tmp = f"{path}.tmp"
    with open(tmp, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(c, "")) for c in columns) + "\n")
    os.replace(tmp, path)


def is_true(value) -> bool:
    return str(value).lower() == "true"


def as_int(value, default=0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def as_float(value, default=None):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def is_plastid_context(organelle: str) -> bool:
    organelle = organelle.lower()
    return not organelle or organelle.startswith("plastid") or "chloroplast" in organelle


def source_type(record_length: int) -> str:
    if record_length >= 50_000:
        return "genome_record"
    if record_length >= 5_000:
        return "region_record"
    return "gene_record"


def assess(row: dict, qc: dict):
    """Return (tier, reasons, flags) for one candidate row."""
    reasons, flags = [], []
    if row["extraction"] != "ok":
        reasons.append("extraction_failed")
    if row["selection_method"] == "product_name":
        reasons.append("review_product_name_only")
    if as_int(row["n_candidates_in_record"], 1) > 1:
        reasons.append("multiple_candidates_in_record")
    if not is_plastid_context(row["organelle"]):
        reasons.append("non_plastid_organelle")
    if "RNA" in row["mol_type"].upper() or "RNA" in row["molecule_type"].upper():
        reasons.append("rna_molecule")
    if is_true(row["unverified"]):
        reasons.append("unverified_record")
    if is_true(row["pseudo"]):
        reasons.append("pseudo")
    if not is_true(row["codon_start_valid"]):
        reasons.append("invalid_codon_start")
    if row["strand"] == "mixed":
        reasons.append("mixed_strand")

    if row["extraction"] == "ok":
        five = is_true(row["five_prime_complete"])
        three = is_true(row["three_prime_complete"])
        check = row["translation_check"]
        if check == "exception_annotated":
            reasons.append("translation_exception_annotated")
        elif check == "mismatch":
            reasons.append("translation_mismatch")
        if as_int(row["internal_stops"]) > 0:
            reasons.append("internal_stop")
        if three and not is_true(row["has_terminal_stop"]):
            reasons.append("no_terminal_stop")
        if three and as_int(row["trim_3p"]) > 0:
            reasons.append("not_multiple_of_3")
        if row["start_codon"] and not is_true(row["start_codon_valid"]):
            reasons.append("invalid_start_codon")
        if as_int(row["analysis_length"]) == 0:
            reasons.append("empty_sequence")
        identity = as_float(row["ref_identity"])
        if identity is None or identity < qc["min_identity"]:
            reasons.append("low_identity")
        if as_int(row["ref_aligned_aa"]) < qc["min_aligned_aa"]:
            reasons.append("short_alignment")

        if not five:
            reasons.append("partial_5p")
        if not three:
            reasons.append("partial_3p")
        if as_int(row["codon_start"], 1) != 1:
            reasons.append("codon_start_not_1")
        if qc["acgt_only"] and as_int(row["n_ambiguous"]) > 0:
            reasons.append("ambiguous_bases")
        coverage = as_float(row["ref_coverage"], 0.0)
        if coverage < qc["core_min_coverage"]:
            reasons.append("low_coverage")

        if row["start_codon"] and row["start_codon"] != "ATG" and is_true(row["start_codon_valid"]):
            flags.append("alternative_start")
        if row["transl_table_source"] == "default":
            flags.append("transl_table_default")
        if check == "absent":
            flags.append("no_annotated_translation")
        elif check == "match_ambiguous":
            flags.append("translation_match_ambiguous")
        elif check == "partial_codon_extra":
            flags.append("translation_partial_codon_extra")
        if as_int(row["n_term_extension"]) > 0:
            flags.append("n_terminal_extension")
        if as_int(row["c_term_extension"]) > 0:
            flags.append("c_terminal_extension")
        if as_int(row.get("n_masked_codons")) > 0:
            flags.append("masked_read_error")
        length = as_int(row["analysis_length"])
        if not qc["length_flag_min"] <= length <= qc["length_flag_max"]:
            flags.append("length_outside_screen")

    if set(reasons) & HARD_REASONS:
        tier = "excluded"
    elif not set(reasons) & CORE_ONLY_REASONS:
        tier = "core"
    elif as_float(row["ref_coverage"], 0.0) >= qc["near_complete_min_coverage"]:
        tier = "near_complete"
    else:
        tier = "partial"
    return tier, reasons, flags


def unversioned(accession: str) -> str:
    return accession.split(".")[0]


def read_sequences(path: str, names: set) -> dict:
    """Read the named single-line records of an analysis FASTA."""
    sequences, name = {}, None
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
            elif name in names:
                sequences[name] = sequences.get(name, "") + line
    return sequences


def collapse_contained_tips(groups: dict, sequences: dict, tier_rank: dict, preference):
    """Fold a lower-tier tip into a longer tip of the same species that contains it.

    A near-complete sequence that is an exact substring of another tip of the same
    species (a complete gene, or a longer near-complete one) adds no information, but
    exact-sequence grouping cannot see that. Only tips below the first tree tier are
    folded: a complete gene is never folded into a longer one, which would replace a
    canonical-start CDS with an annotation carrying an N-terminal extension.
    """
    by_species = defaultdict(list)
    for members in groups.values():
        by_species[members[0]["species_key"]].append(members)
    for species_groups in by_species.values():
        if len(species_groups) < 2:
            continue
        species_groups.sort(key=lambda m: (-len(sequences[m[0]["candidate_id"]]),
                                           preference(m[0])))
        kept = []
        for members in species_groups:
            representative = members[0]
            sequence = sequences[representative["candidate_id"]]
            if tier_rank[representative["tier"]] > 0:
                container = next((k for k in kept if sequence in sequences[k["candidate_id"]]),
                                 None)
                if container is not None:
                    for member in members:
                        member["representative_id"] = container["candidate_id"]
                        member["is_representative"] = "false"
                        member["collapse_reason"] = "contained_in_longer"
                    continue
            kept.append(representative)


def main():
    parser = argparse.ArgumentParser(description="Assign tiers and tree representatives")
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--taxonomy", required=True)
    parser.add_argument("--search-json", required=True, help="Supplies the snapshot_id")
    parser.add_argument("--min-identity", type=float, default=0.70)
    parser.add_argument("--min-aligned-aa", type=int, default=50)
    parser.add_argument("--core-min-coverage", type=float, default=0.95)
    parser.add_argument("--near-complete-min-coverage", type=float, default=0.90)
    parser.add_argument("--acgt-only", choices=["true", "false"], default="true")
    parser.add_argument("--length-flag-min", type=int, default=1350)
    parser.add_argument("--length-flag-max", type=int, default=1500)
    parser.add_argument("--tree-tiers", nargs="+", default=["core"],
                        help="Tiers eligible for the tree, in order of preference")
    parser.add_argument("--analysis-fasta", required=True,
                        help="Analysis CDS FASTA, for folding contained near-complete tips")
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--duplicate-map", required=True)
    args = parser.parse_args()

    qc = {
        "min_identity": args.min_identity, "min_aligned_aa": args.min_aligned_aa,
        "core_min_coverage": args.core_min_coverage,
        "near_complete_min_coverage": args.near_complete_min_coverage,
        "acgt_only": args.acgt_only == "true",
        "length_flag_min": args.length_flag_min, "length_flag_max": args.length_flag_max,
    }

    with open(args.search_json) as handle:
        snapshot_id = json.load(handle).get("snapshot_id", "")
    candidates = read_tsv(args.candidates)
    manifest = {row["request_id"]: row for row in read_tsv(args.manifest) if row["request_id"]}
    taxonomy = {row["taxid"]: row for row in read_tsv(args.taxonomy)}

    rows = []
    for candidate in candidates:
        row = dict(candidate)
        record = manifest.get(row["accession"], {})
        row["uid"] = record.get("uid", "")
        row["sourcedb"] = record.get("sourcedb", "")
        row["esummary_genome"] = record.get("genome", "")
        row["createdate"] = record.get("createdate", "")
        row["updatedate"] = record.get("updatedate", "")
        row["snapshot_id"] = snapshot_id
        row["source_type"] = source_type(as_int(row["record_length"]))
        if not row["taxid"]:
            row["taxid"] = record.get("taxid", "")
        taxon = taxonomy.get(row["taxid"], {})
        for column in ("taxid_resolved", "species_taxid", "species", "genus", "family", "order",
                       "class", "phylum", "kingdom", "clade"):
            row[column] = taxon.get(column, "")
        if not row["clade"]:
            row["clade"] = "unassigned"
        tier, reasons, flags = assess(row, qc)
        row["tier"] = tier
        row["reasons"] = ";".join(reasons)
        row["flags"] = ";".join(flags)
        row["species_key"] = row["species_taxid"] or row["taxid_resolved"] or row["taxid"]
        rows.append(row)

    # technical duplicates: RefSeq copies of INSDC records in the corpus
    by_unversioned = defaultdict(list)
    for row in rows:
        by_unversioned[unversioned(row["accession"])].append(row)
    for row in rows:
        row["technical_duplicate_of"] = ""
        is_refseq = row["sourcedb"] == "refseq" or REFSEQ_ACCESSION_RE.match(row["accession"])
        if not (is_refseq and row["refseq_derived_from"] and row["seq_hash"]):
            continue
        sources = sorted((r for r in by_unversioned.get(unversioned(row["refseq_derived_from"]), [])
                          if r["seq_hash"] == row["seq_hash"] and r is not row),
                         key=lambda r: r["candidate_id"])
        if sources:
            row["technical_duplicate_of"] = sources[0]["candidate_id"]

    # identical-sequence statistics and tree representatives
    by_hash = defaultdict(list)
    for row in rows:
        if row["seq_hash"]:
            by_hash[row["seq_hash"]].append(row)
    tier_rank = {tier: rank for rank, tier in enumerate(args.tree_tiers)}
    groups = defaultdict(list)
    for row in rows:
        row["representative_id"] = ""
        row["is_representative"] = "false"
        row["collapse_reason"] = "technical_duplicate" if row["technical_duplicate_of"] else ""
        row["n_in_group"] = ""
        row["n_identical"] = len(by_hash[row["seq_hash"]]) if row["seq_hash"] else ""
        if row["tier"] in tier_rank and not row["technical_duplicate_of"] and row["seq_hash"]:
            groups[(row["seq_hash"], row["species_key"])].append(row)

    def preference(row):
        return (tier_rank[row["tier"]], row["sourcedb"] != "insd", row["createdate"] or "9999",
                row["accession"], as_int(row["feature_index"]))

    for members in groups.values():
        members.sort(key=preference)
        representative = members[0]
        representative["is_representative"] = "true"
        for member in members:
            member["representative_id"] = representative["candidate_id"]
            member["collapse_reason"] = "identical_sequence"
            member["n_in_group"] = len(members)
        representative["collapse_reason"] = "representative"

    collapse_contained_tips(groups, read_sequences(args.analysis_fasta,
                                                   {m[0]["candidate_id"] for m in groups.values()}),
                            tier_rank, preference)

    eligible_by_hash = defaultdict(list)
    for (seq, _species), members in groups.items():
        eligible_by_hash[seq].extend(members)
    duplicate_rows = []
    for row in rows:
        eligible = eligible_by_hash.get(row["seq_hash"], [])
        duplicate_rows.append({
            **{column: row[column] for column in DUPLICATE_MAP_COLUMNS
               if column in row},
            "n_species_with_seq": len({m["species_key"] for m in eligible}) if eligible else "",
            "n_genera_with_seq": len({m["genus"] for m in eligible if m["genus"]}) if eligible else "",
        })

    write_tsv(args.metadata, METADATA_COLUMNS, rows)
    write_tsv(args.duplicate_map, DUPLICATE_MAP_COLUMNS, duplicate_rows)

    tiers = defaultdict(int)
    for row in rows:
        tiers[row["tier"]] += 1
    n_rep = sum(row["is_representative"] == "true" for row in rows)
    n_tech = sum(bool(row["technical_duplicate_of"]) for row in rows)
    n_contained = sum(row["collapse_reason"] == "contained_in_longer" for row in rows)
    print(f"Tiers: {dict(tiers)}; {n_tech} technical duplicates; {n_contained} folded into a "
          f"longer same-species tip; {n_rep} tree representatives", file=sys.stderr)


if __name__ == "__main__":
    main()
