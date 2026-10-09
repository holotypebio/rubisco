"""
Tests for taxonomy annotation, tier assignment, duplicate mapping and the
phylogenetic-input validator.

Guards against: clades assigned by rank (unranked groups such as Acrogymnospermae
vanish), a mistyped clade taxid silently mislabelling everything, merged taxids
dropping out, tier gates that let a partial or frameshifted CDS into core, RefSeq copies
counted as independent samples, identical sequences from different species collapsed
into one tip, and a marker export that breaks Newick or the codon-aware chain.
"""

import csv
import io
import json
import sys
import tarfile

import pytest

import assign_tiers
import build_taxonomy
import validate_markers

# --- taxonomy -------------------------------------------------------------------------

NODES = [  # taxid, parent, rank
    ("1", "1", "no rank"), ("33090", "1", "kingdom"), ("35493", "33090", "phylum"),
    ("1437180", "35493", "no rank"), ("3312", "1437180", "family"),
    ("3337", "3312", "genus"), ("3338", "3337", "species"), ("77", "3338", "varietas"),
    ("3398", "35493", "class"), ("3524", "3398", "family"), ("3562", "3524", "species"),
]
NAMES = {"1": "root", "33090": "Viridiplantae", "35493": "Streptophyta",
         "1437180": "Acrogymnospermae", "3312": "Pinaceae", "3337": "Pinus",
         "3338": "Pinus sylvestris", "77": "Pinus sylvestris var. foo",
         "3398": "Magnoliopsida", "3524": "Amaranthaceae", "3562": "Spinacia oleracea"}
CLADES = [{"taxid": 3398, "name": "Magnoliopsida", "label": "angiosperms"},
          {"taxid": 1437180, "name": "Acrogymnospermae", "label": "gymnosperms"},
          {"taxid": 33090, "name": "Viridiplantae", "label": "other_green_plants"}]


def dmp(rows):
    return "".join("\t|\t".join(row) + "\t|\n" for row in rows).encode()


def make_taxdump(path):
    parent = {t: p for t, p, _ in NODES}

    def lineage(taxid):
        out = []
        while parent[taxid] != taxid:
            taxid = parent[taxid]
            out.append(taxid)
        return " ".join(reversed(out)) + " "

    members = {
        "nodes.dmp": dmp([(t, p, r) for t, p, r in NODES]),
        "names.dmp": dmp([(t, n, "", "scientific name") for t, n in NAMES.items()]),
        "taxidlineage.dmp": dmp([(t, lineage(t)) for t, _, _ in NODES]),
        "merged.dmp": dmp([("999", "3562")]),
        "delnodes.dmp": dmp([("555",)]),
    }
    with tarfile.open(path, "w:gz") as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))


def read_rows(path):
    with open(path, newline="") as handle:
        return {row["taxid"]: row for row in csv.DictReader(handle, delimiter="\t")}


def test_taxonomy_ranks_merged_and_unranked_clade(tmp_path):
    make_taxdump(tmp_path / "taxdump.tar.gz")
    table = tmp_path / "taxids.tsv"
    table.write_text("taxid\n3562\n77\n999\n555\n12345\n")
    out = tmp_path / "taxonomy.tsv"
    build_taxonomy.annotate(str(tmp_path / "taxdump.tar.gz"), [str(table)], CLADES, str(out))
    rows = read_rows(out)
    assert rows["3562"]["family"] == "Amaranthaceae" and rows["3562"]["clade"] == "angiosperms"
    assert rows["3562"]["species_taxid"] == "3562"
    pine = rows["77"]                                   # variety under an unranked clade
    assert pine["clade"] == "gymnosperms"
    assert pine["species"] == "Pinus sylvestris" and pine["species_taxid"] == "3338"
    assert pine["genus"] == "Pinus" and pine["phylum"] == "Streptophyta"
    assert rows["999"]["taxid_status"] == "merged" and rows["999"]["taxid_resolved"] == "3562"
    assert rows["555"]["taxid_status"] == "deleted"
    assert rows["12345"]["taxid_status"] == "not_found"


def test_wrong_clade_taxid_fails_loudly(tmp_path):
    make_taxdump(tmp_path / "taxdump.tar.gz")
    table = tmp_path / "taxids.tsv"
    table.write_text("taxid\n3562\n")
    bad = [{"taxid": 3524, "name": "Magnoliopsida", "label": "angiosperms"}]
    with pytest.raises(SystemExit, match="expected 'Magnoliopsida'"):
        build_taxonomy.annotate(str(tmp_path / "taxdump.tar.gz"), [str(table)], bad,
                                str(tmp_path / "out.tsv"))


# --- tiers ----------------------------------------------------------------------------

QC = {"min_identity": 0.70, "min_aligned_aa": 50, "core_min_coverage": 0.95,
      "near_complete_min_coverage": 0.90, "acgt_only": True, "length_flag_min": 1350,
      "length_flag_max": 1500}


def core_row(**overrides):
    row = {
        "extraction": "ok", "selection_method": "gene_qualifier", "n_candidates_in_record": "1",
        "organelle": "plastid:chloroplast", "mol_type": "genomic DNA", "molecule_type": "DNA",
        "unverified": "false", "pseudo": "false", "codon_start_valid": "true", "strand": "+",
        "five_prime_complete": "true", "three_prime_complete": "true",
        "translation_check": "match", "internal_stops": "0", "has_terminal_stop": "true",
        "trim_3p": "0", "start_codon": "ATG", "start_codon_valid": "true",
        "analysis_length": "1425", "ref_identity": "0.95", "ref_aligned_aa": "475",
        "codon_start": "1", "n_ambiguous": "0", "ref_coverage": "1.0",
        "transl_table_source": "annotated", "n_term_extension": "0", "c_term_extension": "0",
    }
    row.update(overrides)
    return row


@pytest.mark.parametrize("overrides, tier, reason", [
    ({}, "core", None),
    ({"five_prime_complete": "false", "ref_coverage": "0.97"}, "near_complete", "partial_5p"),
    ({"five_prime_complete": "false", "three_prime_complete": "false", "ref_coverage": "0.38",
      "analysis_length": "540"}, "partial", "low_coverage"),
    ({"n_ambiguous": "2"}, "near_complete", "ambiguous_bases"),
    ({"internal_stops": "1"}, "excluded", "internal_stop"),
    ({"trim_3p": "2"}, "excluded", "not_multiple_of_3"),
    ({"has_terminal_stop": "false"}, "excluded", "no_terminal_stop"),
    ({"pseudo": "true"}, "excluded", "pseudo"),
    ({"translation_check": "exception_annotated"}, "excluded", "translation_exception_annotated"),
    ({"translation_check": "mismatch"}, "excluded", "translation_mismatch"),
    ({"selection_method": "product_name"}, "excluded", "review_product_name_only"),
    ({"n_candidates_in_record": "2"}, "excluded", "multiple_candidates_in_record"),
    ({"organelle": "mitochondrion"}, "excluded", "non_plastid_organelle"),
    ({"mol_type": "mRNA"}, "excluded", "rna_molecule"),
    ({"ref_identity": "0.30"}, "excluded", "low_identity"),
    ({"extraction": "failed:remote_reference"}, "excluded", "extraction_failed"),
    ({"unverified": "true"}, "excluded", "unverified_record"),
])
def test_assess(overrides, tier, reason):
    got_tier, reasons, _ = assign_tiers.assess(core_row(**overrides), QC)
    assert got_tier == tier
    if reason:
        assert reason in reasons
    else:
        assert reasons == []


def test_flags_never_change_tier():
    tier, reasons, flags = assign_tiers.assess(
        core_row(start_codon="GTG", n_term_extension="7", analysis_length="1530",
                 transl_table_source="default", translation_check="absent"), QC)
    assert tier == "core" and reasons == []
    assert {"alternative_start", "n_terminal_extension", "length_outside_screen",
            "transl_table_default", "no_annotated_translation"} <= set(flags)


CANDIDATE_BASE = {**core_row(), "batch": "00001", "feature_index": "5", "record_length": "150725",
                  "refseq_derived_from": "", "taxid": "", "title": "t"}


def write_tsv(path, rows):
    columns = list(rows[0].keys())
    with open(path, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[c]) for c in columns) + "\n")


TAXONOMY = [
    {"taxid": "3562", "taxid_resolved": "3562", "species_taxid": "3562", "species": "S",
     "genus": "Spinacia", "family": "", "order": "", "class": "", "phylum": "Streptophyta",
     "kingdom": "Viridiplantae", "clade": "angiosperms"},
    {"taxid": "3338", "taxid_resolved": "3338", "species_taxid": "3338", "species": "P",
     "genus": "Pinus", "family": "", "order": "", "class": "", "phylum": "Streptophyta",
     "kingdom": "Viridiplantae", "clade": "gymnosperms"},
]


def run_assign_tiers(monkeypatch, tmp_path, candidates, sequences, tree_tiers=None):
    """Run assign_tiers.main on in-memory candidates; manifest create dates follow list order."""
    write_tsv(tmp_path / "candidates.tsv", candidates)
    write_tsv(tmp_path / "manifest.tsv", [
        {"request_id": c["accession"], "uid": str(i), "sourcedb": "refseq" if "NC_" in c["accession"]
         else "insd", "genome": "chloroplast", "createdate": f"2000/{i + 1:02d}/01", "updatedate": "",
         "taxid": c["taxid"]} for i, c in enumerate(candidates)])
    write_tsv(tmp_path / "taxonomy.tsv", TAXONOMY)
    (tmp_path / "search.json").write_text(json.dumps({"snapshot_id": "test"}))
    (tmp_path / "analysis.fna").write_text(
        "".join(f">{c['candidate_id']}\n{sequences[c['seq_hash']]}\n" for c in candidates))
    argv = ["assign_tiers.py", "--search-json", str(tmp_path / "search.json"),
            "--candidates", str(tmp_path / "candidates.tsv"),
            "--manifest", str(tmp_path / "manifest.tsv"), "--taxonomy", str(tmp_path / "taxonomy.tsv"),
            "--analysis-fasta", str(tmp_path / "analysis.fna"),
            "--metadata", str(tmp_path / "metadata.tsv"),
            "--duplicate-map", str(tmp_path / "dup.tsv")]
    if tree_tiers:
        argv += ["--tree-tiers", *tree_tiers]
    monkeypatch.setattr(sys, "argv", argv)
    assign_tiers.main()
    with open(tmp_path / "metadata.tsv") as handle:
        return {r["candidate_id"]: r for r in csv.DictReader(handle, delimiter="\t")}


def test_duplicates_and_representatives(monkeypatch, tmp_path):
    candidates = [
        # INSDC spinach and its RefSeq copy: same sequence, same species
        {**CANDIDATE_BASE, "candidate_id": "AJ400848.1_cds5", "accession": "AJ400848.1",
         "taxid": "3562", "seq_hash": "h1"},
        {**CANDIDATE_BASE, "candidate_id": "NC_002202.1_cds5", "accession": "NC_002202.1",
         "taxid": "3562", "seq_hash": "h1", "refseq_derived_from": "AJ400848"},
        # a second spinach specimen with the identical sequence: collapsed
        {**CANDIDATE_BASE, "candidate_id": "MN000002.1_cds1", "accession": "MN000002.1",
         "taxid": "3562", "seq_hash": "h1"},
        # the same sequence in a different species: kept
        {**CANDIDATE_BASE, "candidate_id": "MN000003.1_cds1", "accession": "MN000003.1",
         "taxid": "3338", "seq_hash": "h1"},
        # a different sequence, partial: not tree input
        {**CANDIDATE_BASE, "candidate_id": "MN000004.1_cds1", "accession": "MN000004.1",
         "taxid": "3562", "seq_hash": "h2", "five_prime_complete": "false",
         "ref_coverage": "0.4"},
    ]
    rows = run_assign_tiers(monkeypatch, tmp_path, candidates,
                            {"h1": "ATGGCAGCACCC", "h2": "GCAGCA"})
    assert rows["NC_002202.1_cds5"]["technical_duplicate_of"] == "AJ400848.1_cds5"
    assert rows["NC_002202.1_cds5"]["representative_id"] == ""
    assert rows["NC_002202.1_cds5"]["collapse_reason"] == "technical_duplicate"
    assert rows["AJ400848.1_cds5"]["is_representative"] == "true"       # INSDC, earliest
    assert rows["MN000002.1_cds1"]["representative_id"] == "AJ400848.1_cds5"
    assert rows["MN000002.1_cds1"]["is_representative"] == "false"
    assert rows["MN000002.1_cds1"]["collapse_reason"] == "identical_sequence"
    assert rows["MN000003.1_cds1"]["is_representative"] == "true"       # other species kept
    assert rows["MN000004.1_cds1"]["tier"] == "partial"
    assert rows["MN000004.1_cds1"]["representative_id"] == ""
    assert rows["AJ400848.1_cds5"]["n_identical"] == "4"
    assert rows["AJ400848.1_cds5"]["snapshot_id"] == "test"


def test_near_complete_tips_prefer_core_and_fold_into_longer(monkeypatch, tmp_path):
    """With near-complete in the tree: core wins ties, and a near-complete sequence
    contained in a longer same-species tip is folded into it (but not across species,
    and a complete gene is never folded into a longer complete one)."""
    near = {"five_prime_complete": "false", "ref_coverage": "0.97"}
    full = "ATGTCACCACAAACAGAAACTAAAGCAAGT"          # 30 nt
    other = "ATGGGGCCCAAATTTGGGCCCAAATTTGGG"         # 30 nt, unrelated
    third = "ATGCCCGGGTTTAAACCCGGGTTTAAACCC"         # 30 nt, the second species' gene
    extended = "ATGAAAAAA" + third                   # core with an N-terminal extension
    sequences = {"hS": full, "hT": full[3:-3], "hX": other, "hY": other[6:], "hE": extended,
                 "hC": third}
    candidates = [
        # identical to the core tip but created earlier: core must still represent it
        {**CANDIDATE_BASE, **near, "candidate_id": "N1.1_cds1", "accession": "N1.1",
         "taxid": "3562", "seq_hash": "hS"},
        {**CANDIDATE_BASE, "candidate_id": "C1.1_cds1", "accession": "C1.1", "taxid": "3562",
         "seq_hash": "hS"},
        # truncated copy of the core tip, same species: folded into it
        {**CANDIDATE_BASE, **near, "candidate_id": "N2.1_cds1", "accession": "N2.1",
         "taxid": "3562", "seq_hash": "hT"},
        # unrelated near-complete: kept; its own truncated copy is folded into it
        {**CANDIDATE_BASE, **near, "candidate_id": "N3.1_cds1", "accession": "N3.1",
         "taxid": "3562", "seq_hash": "hX"},
        {**CANDIDATE_BASE, **near, "candidate_id": "N4.1_cds1", "accession": "N4.1",
         "taxid": "3562", "seq_hash": "hY"},
        # the truncated sequence in another species: kept
        {**CANDIDATE_BASE, **near, "candidate_id": "N5.1_cds1", "accession": "N5.1",
         "taxid": "3338", "seq_hash": "hT"},
        # a core gene contained in a longer (N-extended) core gene: both kept
        {**CANDIDATE_BASE, "candidate_id": "C2.1_cds1", "accession": "C2.1", "taxid": "3338",
         "seq_hash": "hE"},
        {**CANDIDATE_BASE, "candidate_id": "C3.1_cds1", "accession": "C3.1", "taxid": "3338",
         "seq_hash": "hC"},
    ]
    rows = run_assign_tiers(monkeypatch, tmp_path, candidates, sequences,
                            tree_tiers=["core", "near_complete"])
    assert rows["N1.1_cds1"]["tier"] == "near_complete"
    assert rows["C1.1_cds1"]["is_representative"] == "true"
    assert rows["N1.1_cds1"]["representative_id"] == "C1.1_cds1"
    assert rows["N2.1_cds1"]["is_representative"] == "false"
    assert rows["N2.1_cds1"]["representative_id"] == "C1.1_cds1"
    assert rows["N2.1_cds1"]["collapse_reason"] == "contained_in_longer"
    assert rows["N3.1_cds1"]["is_representative"] == "true"
    assert rows["N4.1_cds1"]["representative_id"] == "N3.1_cds1"
    assert rows["N4.1_cds1"]["collapse_reason"] == "contained_in_longer"
    assert rows["N5.1_cds1"]["is_representative"] == "true"
    assert rows["C2.1_cds1"]["is_representative"] == "true"
    assert rows["C3.1_cds1"]["is_representative"] == "true"
    tips = sorted(r for r, row in rows.items() if row["is_representative"] == "true")
    assert tips == ["C1.1_cds1", "C2.1_cds1", "C3.1_cds1", "N3.1_cds1", "N5.1_cds1"]


# --- validator ------------------------------------------------------------------------

def write_marker(tmp_path, records, ids=None):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    meta = tmp_path / "metadata.tsv"
    ids = ids if ids is not None else [name for name, _ in records]
    meta.write_text("candidate_id\tclade\n" + "".join(f"{i}\tx\n" for i in ids))
    return str(fasta), str(meta)


def test_validator_accepts_clean_cds(tmp_path):
    fasta, meta = write_marker(tmp_path, [("NC_002202.1_cds5", "ATGGCAGCA")])
    errors, n = validate_markers.validate(fasta, meta, "candidate_id", 11, False)
    assert errors == [] and n == 1


@pytest.mark.parametrize("name, seq, message", [
    ("AB1.1:CDS:5", "ATGGCA", "Newick-safe"),
    ("X1.1_cds1", "ATGGC", "multiple of 3"),
    ("X1.1_cds1", "ATGTAA", "stop codon"),
    ("X1.1_cds1", "ATG-CA", "gap"),
    ("X1.1_cds1", "ATGNCA", "unexpected characters"),
])
def test_validator_rejects_contract_violations(tmp_path, name, seq, message):
    fasta, meta = write_marker(tmp_path, [(name, seq)])
    errors, _ = validate_markers.validate(fasta, meta, "candidate_id", 11, False)
    assert any(message in e for e in errors), errors


def test_validator_requires_matching_ids(tmp_path):
    fasta, meta = write_marker(tmp_path, [("X1.1_cds1", "ATGGCA")], ids=["X2.1_cds1"])
    errors, _ = validate_markers.validate(fasta, meta, "candidate_id", 11, False)
    assert any("IDs differ" in e for e in errors)
