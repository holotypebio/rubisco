"""
Tests for rbcL candidate selection and analysis-sequence derivation.

These guard the frame decisions the downstream codon-aware chain cannot check for
itself (it translates without codon_start handling and back-translates 3 nt/residue):
wrong strand, wrong 5'/3' end on the minus strand, codon_start ignored, terminal stop
left in, a non-x3 "complete" CDS passed through, or a whole plastome mistaken for rbcL.
"""

import pytest

import rbcl_cds
from genbank_helpers import (SPINACH_CDS, SPINACH_PROTEIN, make_genbank, parse_genbank, revcomp,
                      translate11)

FLANK5 = "ACGTTGCAAC" * 3          # 30 nt
FLANK3 = "TTGACCAGTA" * 3          # 30 nt
ALIGNER = rbcl_cds.ReferenceAligner(SPINACH_PROTEIN)


def analyze_only(text, which=0):
    record = parse_genbank(text)
    candidates = rbcl_cds.select_candidates(record)
    index, feature, method = candidates[which]
    row, seqs = rbcl_cds.analyze_candidate(record, index, feature, method,
                                           rbcl_cds.rbcl_gene_features(record))
    return record, candidates, row, seqs


def plus_record(cds=SPINACH_CDS, qualifiers=None, **kwargs):
    sequence = FLANK5 + cds + FLANK3
    start, end = len(FLANK5) + 1, len(FLANK5) + len(cds)
    q = {"gene": "rbcL", "codon_start": 1, "transl_table": 11}
    q.update(qualifiers or {})
    q = {key: value for key, value in q.items() if value is not None}
    return make_genbank(sequence, [("gene", f"{start}..{end}", {"gene": "rbcL"}),
                                   ("CDS", f"{start}..{end}", q)], **kwargs)


# --- geometry -------------------------------------------------------------------------

def test_plus_strand_complete_cds():
    """A complete + strand CDS: stop stripped, x3, protein equals the annotation."""
    text = plus_record(qualifiers={"translation": SPINACH_PROTEIN})
    _, candidates, row, seqs = analyze_only(text)
    assert len(candidates) == 1 and candidates[0][2] == "gene_qualifier"
    assert row["five_prime_complete"] and row["three_prime_complete"]
    assert row["has_terminal_stop"] is True
    assert seqs["raw"] == SPINACH_CDS
    assert seqs["analysis"] == SPINACH_CDS[:-3]
    assert len(seqs["analysis"]) == 1425 and len(seqs["analysis"]) % 3 == 0
    assert seqs["protein"] == SPINACH_PROTEIN
    assert row["translation_check"] == "match"
    assert row["internal_stops"] == 0
    assert row["start_codon"] == "ATG"
    assert row["candidate_id"] == "TEST000001.1_cds2"
    assert row["strand"] == "+"


def test_minus_strand_rbcl_next_to_plus_strand_decoy():
    """Only rbcL is extracted from a multi-gene record, reverse-complemented correctly."""
    atpb = "ATG" + "GCA" * 99 + "TAA"
    sequence = FLANK5 + atpb + FLANK3 + revcomp(SPINACH_CDS) + FLANK3
    a_start, a_end = 31, 30 + len(atpb)
    r_start = a_end + 31
    r_end = r_start + len(SPINACH_CDS) - 1
    text = make_genbank(sequence, [
        ("CDS", f"{a_start}..{a_end}", {"gene": "atpB", "transl_table": 11}),
        ("CDS", f"complement({r_start}..{r_end})", {"gene": "rbcL", "transl_table": 11}),
    ])
    _, candidates, row, seqs = analyze_only(text)
    assert len(candidates) == 1
    assert seqs["raw"] == SPINACH_CDS
    assert seqs["protein"] == SPINACH_PROTEIN
    assert row["strand"] == "-"


def test_compound_notations_extract_identically():
    """complement(join(a,b)) and join(complement(b),complement(a)) are the same feature."""
    exon1, exon2 = SPINACH_CDS[:700], SPINACH_CDS[700:]
    intron = "A" * 50
    # minus strand: biological order exon1 then exon2, written reversed on the record
    sequence = FLANK5 + revcomp(exon2) + intron + revcomp(exon1) + FLANK3
    e2_start, e2_end = 31, 30 + len(exon2)
    e1_start = e2_end + len(intron) + 1
    e1_end = e1_start + len(exon1) - 1
    loc_a = f"complement(join({e2_start}..{e2_end},{e1_start}..{e1_end}))"
    loc_b = f"join(complement({e1_start}..{e1_end}),complement({e2_start}..{e2_end}))"
    results = []
    for location in (loc_a, loc_b):
        text = make_genbank(sequence, [("CDS", location, {"gene": "rbcL", "transl_table": 11})])
        _, _, row, seqs = analyze_only(text)
        results.append((seqs["raw"], row["five_prime_complete"], row["three_prime_complete"]))
    assert results[0] == results[1]
    assert results[0][0] == SPINACH_CDS


def test_origin_spanning_join():
    """A CDS crossing the origin of a circular plastome is extracted whole."""
    sequence = SPINACH_CDS[1000:] + FLANK5 * 10 + SPINACH_CDS[:1000]
    n = len(sequence)
    location = f"join({n - 999}..{n},1..{len(SPINACH_CDS) - 1000})"
    text = make_genbank(sequence, [("CDS", location, {"gene": "rbcL", "transl_table": 11})],
                        topology="circular")
    _, _, row, seqs = analyze_only(text)
    assert seqs["raw"] == SPINACH_CDS
    assert row["n_parts"] == 2
    assert row["location"].startswith("join(")


def test_partial_both_ends_with_codon_start_2():
    """<1..>600 with codon_start=2: frame from base 2, trailing partial codon trimmed."""
    fragment = "G" + SPINACH_CDS[99:699] + "AC"     # 1 + 600 + 2 = 603 nt
    protein = translate11(SPINACH_CDS[99:699])
    text = make_genbank(fragment, [("CDS", f"<1..>{len(fragment)}",
                                    {"gene": "rbcL", "codon_start": 2, "transl_table": 11,
                                     "translation": protein})])
    _, _, row, seqs = analyze_only(text)
    assert not row["five_prime_complete"] and not row["three_prime_complete"]
    assert row["trim_5p"] == 1 and row["trim_3p"] == 2
    assert seqs["analysis"] == SPINACH_CDS[99:699]
    assert row["translation_check"] == "match"
    assert row["start_codon"] == ""


def test_minus_strand_partial_with_codon_start_3():
    """complement(<10..>N) with codon_start=3: the 5' end is the high coordinate."""
    core = SPINACH_CDS[300:900]
    bio = "TA" + core + "G"                          # 2 leading bases (codon_start 3)
    sequence = "C" * 9 + revcomp(bio) + "C" * 9
    start, end = 10, 9 + len(bio)
    text = make_genbank(sequence, [("CDS", f"complement(<{start}..>{end})",
                                    {"gene": "rbcL", "codon_start": 3, "transl_table": 11})])
    _, _, row, seqs = analyze_only(text)
    assert seqs["raw"] == bio
    assert row["trim_5p"] == 2 and row["trim_3p"] == 1
    assert seqs["analysis"] == core
    assert not row["five_prime_complete"] and not row["three_prime_complete"]


def test_minus_strand_fuzzy_end_maps_to_five_prime():
    """On the minus strand, '>' (record end) marks the biological 5' end as partial."""
    cds = SPINACH_CDS[30:]                           # missing the real start
    sequence = FLANK5 + revcomp(cds) + FLANK3
    start, end = 31, 30 + len(cds)
    text = make_genbank(sequence, [("CDS", f"complement({start}..>{end})",
                                    {"gene": "rbcL", "transl_table": 11})])
    _, _, row, seqs = analyze_only(text)
    assert row["five_prime_complete"] is False
    assert row["three_prime_complete"] is True
    assert row["has_terminal_stop"] is True


# --- translation ----------------------------------------------------------------------

def test_gtg_start_translates_to_m():
    """A table-11 alternative start is accepted, recorded, and translated as M."""
    cds = "GTG" + SPINACH_CDS[3:]
    _, _, row, seqs = analyze_only(plus_record(cds, {"translation": SPINACH_PROTEIN}))
    assert row["start_codon"] == "GTG" and row["start_codon_valid"] is True
    assert seqs["protein"][0] == "M"
    assert row["translation_check"] == "match"


def test_internal_stop_is_counted():
    cds = SPINACH_CDS[:300] + "TAA" + SPINACH_CDS[303:]
    _, _, row, seqs = analyze_only(plus_record(cds))
    assert row["internal_stops"] == 1
    assert len(seqs["analysis"]) == 1425


def test_complete_cds_not_multiple_of_3():
    """A 'complete' CDS whose length is not x3 is reported, never silently padded."""
    cds = SPINACH_CDS[:600] + SPINACH_CDS[601:]
    _, _, row, seqs = analyze_only(plus_record(cds))
    assert row["trim_3p"] == 2
    assert len(seqs["analysis"]) % 3 == 0


def test_translation_mismatch():
    bad = SPINACH_PROTEIN[:100] + ("A" if SPINACH_PROTEIN[100] != "A" else "G") + SPINACH_PROTEIN[101:]
    _, _, row, _ = analyze_only(plus_record(qualifiers={"translation": bad}))
    assert row["translation_check"] == "mismatch"
    assert row["translation_first_difference"] == 101


def test_transl_except_and_rna_editing_route_to_review():
    """Annotated translation exceptions are recorded; nucleotides are never edited."""
    for extra in ({"transl_except": "(pos:100..102,aa:Leu)"}, {"exception": "RNA editing"}):
        _, _, row, seqs = analyze_only(plus_record(qualifiers=extra))
        assert row["translation_check"] == "exception_annotated"
        assert seqs["raw"] == SPINACH_CDS
    _, _, row, _ = analyze_only(plus_record(qualifiers={"exception": "RNA editing"}))
    assert row["editing_note"] is True


def test_pseudo_on_cds_or_gene():
    _, _, row, _ = analyze_only(plus_record(qualifiers={"pseudo": True}))
    assert row["pseudo"] is True
    sequence = FLANK5 + SPINACH_CDS + FLANK3
    s, e = 31, 30 + len(SPINACH_CDS)
    text = make_genbank(sequence, [("gene", f"{s}..{e}", {"gene": "rbcL", "pseudogene": "unknown"}),
                                   ("CDS", f"{s}..{e}", {"gene": "rbcL"})])
    _, _, row, _ = analyze_only(text)
    assert row["pseudo"] is True


def test_remote_reference_fails_extraction():
    sequence = FLANK5 + SPINACH_CDS + FLANK3
    text = make_genbank(sequence, [("CDS", f"join(OTHER1.1:1..10,31..{30 + len(SPINACH_CDS)})",
                                    {"gene": "rbcL"})])
    _, _, row, seqs = analyze_only(text)
    assert row["extraction"] == "failed:remote_reference"
    assert seqs is None


def test_contig_only_record_has_undefined_sequence():
    text = make_genbank("", [("CDS", "31..1458", {"gene": "rbcL"})],
                        contig=("join(ABCD01000001.1:1..1500)", 1500))
    _, _, row, seqs = analyze_only(text)
    assert row["extraction"] == "failed:undefined_sequence"
    assert seqs is None


def test_default_translation_table_is_plastid_11():
    _, _, row, _ = analyze_only(plus_record(qualifiers={"transl_table": None}))
    assert row["transl_table"] == 11
    assert row["transl_table_source"] == "default"


# --- selection ------------------------------------------------------------------------

def test_selection_fallbacks_and_rejections():
    sequence = FLANK5 + SPINACH_CDS + FLANK3
    s, e = 31, 30 + len(SPINACH_CDS)
    span = f"{s}..{e}"
    cases = [
        ([("gene", span, {"gene": "rbcL"}), ("CDS", span, {"product": "hypothetical"})],
         ["gene_feature_span"]),
        ([("CDS", span, {"product": "ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit"})],
         ["product_name"]),
        ([("CDS", span, {"gene": "rbcS", "product": "ribulose bisphosphate carboxylase small subunit"})],
         []),
        ([("CDS", span, {"product": "ribulose bisphosphate carboxylase small subunit"})], []),
        ([("CDS", span, {"product": "ribulose-1,5 bisphosphate carboxylase/oxygenase large "
                                    "subunit N-methyltransferase"})], []),
        ([("CDS", span, {"gene": "RBCL"})], ["gene_qualifier"]),
    ]
    for features, expected in cases:
        record = parse_genbank(make_genbank(sequence, features))
        assert [m for _, _, m in rbcl_cds.select_candidates(record)] == expected, features


def test_two_rbcl_cds_in_one_record():
    sequence = FLANK5 + SPINACH_CDS + FLANK3 + SPINACH_CDS + FLANK3
    s1, e1 = 31, 30 + len(SPINACH_CDS)
    s2 = e1 + 31
    e2 = s2 + len(SPINACH_CDS) - 1
    record = parse_genbank(make_genbank(sequence, [("CDS", f"{s1}..{e1}", {"gene": "rbcL"}),
                                                   ("CDS", f"{s2}..{e2}", {"gene": "rbcL"})]))
    candidates = rbcl_cds.select_candidates(record)
    assert [index for index, _, _ in candidates] == [1, 2]


def test_gene_feature_without_cds_is_not_a_candidate():
    sequence = FLANK5 + SPINACH_CDS + FLANK3
    record = parse_genbank(make_genbank(sequence, [("gene", "31..1458", {"gene": "rbcL"})]))
    assert rbcl_cds.select_candidates(record) == []
    assert len(rbcl_cds.rbcl_gene_features(record)) == 1


# --- comparison, reference and record metadata ----------------------------------------

@pytest.mark.parametrize("computed, annotated, trim, expected", [
    ("MSPQ", "MSPQ", 0, "match"),
    ("MSXQ", "MSPQ", 0, "match_ambiguous"),
    ("MSBQ", "MSDQ", 0, "match_ambiguous"),
    ("MSPQ", "MSPQK", 2, "partial_codon_extra"),
    ("MSPQ", "MSPQK", 0, "mismatch"),
    ("MSPQ", "MAPQ", 0, "mismatch"),
    ("MSPQ", "", 0, "absent"),
])
def test_compare_translation(computed, annotated, trim, expected):
    assert rbcl_cds.compare_translation(computed, annotated, trim)[0] == expected


def test_reference_alignment_reports_n_terminal_extension():
    """An annotator's upstream start shows up as an N-terminal extension, not a mismatch."""
    result = ALIGNER.align("MSCREGL" + SPINACH_PROTEIN)
    assert result["ref_identity"] == 1.0
    assert result["ref_coverage"] == 1.0
    assert result["n_term_extension"] == 7
    assert result["ref_aa_start"] == 1 and result["ref_aa_end"] == 475


def test_reference_alignment_of_barcode_fragment():
    fragment = SPINACH_PROTEIN[0:180]
    result = ALIGNER.align(fragment)
    assert result["ref_aa_start"] == 1 and result["ref_aa_end"] == 180
    assert result["ref_coverage"] == round(180 / 475, 4)


def test_record_info_metadata():
    comment = "PROVISIONAL REFSEQ: The reference sequence was derived from AJ400848."
    text = plus_record(accession="NC_002202", comment=comment)
    text = text.replace('/mol_type="genomic DNA"',
                        '/mol_type="genomic DNA"\n                     /country="Spain"')
    info = rbcl_cds.record_info(parse_genbank(text))
    assert info["refseq_derived_from"] == "AJ400848"
    assert info["geo_loc_name"] == "Spain"
    assert info["taxid"] == "3562"
    assert info["accession"] == "NC_002202.1"
    assert info["unverified"] is False


def test_refseq_comment_identical_to_wording():
    match = rbcl_cds.REFSEQ_SOURCE_RE.search("The reference sequence is identical to MN123456.2.")
    assert match.group(1) == "MN123456.2"


def test_unverified_title():
    text = plus_record(definition="UNVERIFIED: Foo bar rbcL gene, complete cds.")
    assert rbcl_cds.record_info(parse_genbank(text))["unverified"] is True


def test_upstream_start_extension_is_trimmed_to_the_canonical_start():
    """MSCREGL... is an annotator's upstream start: the analysis CDS starts at Met1 instead."""
    extension = "ATGTCATGCAGAGAAGGTCTT"                       # M S C R E G L
    analysis = extension + SPINACH_CDS[:-3]
    seqs = {"analysis": analysis, "protein": "MSCREGL" + SPINACH_PROTEIN}
    row = {"five_prime_complete": True, **ALIGNER.align(seqs["protein"])}
    rbcl_cds.trim_n_terminal_extension(row, seqs)
    assert row["n_term_trimmed"] == 7
    assert seqs["analysis"] == SPINACH_CDS[:-3] and seqs["protein"] == SPINACH_PROTEIN
    assert row["analysis_length"] == len(SPINACH_CDS) - 3
    assert row["start_codon"] == "ATG" and row["seq_hash"] == rbcl_cds.seq_hash(SPINACH_CDS[:-3])
    assert row["n_term_extension"] == 7                       # metrics still describe the record


def test_extension_without_met_at_the_reference_start_is_kept():
    seqs = {"analysis": "ATGTCATGC" + "CTG" + SPINACH_CDS[3:-3],
            "protein": "MSC" + "L" + SPINACH_PROTEIN[1:]}
    row = {"five_prime_complete": True, "n_term_extension": 3}
    rbcl_cds.trim_n_terminal_extension(row, seqs)
    assert row["n_term_trimmed"] == 0 and seqs["protein"].startswith("MSCL")


def test_no_extension_trims_nothing():
    seqs = {"analysis": SPINACH_CDS[:-3], "protein": SPINACH_PROTEIN}
    row = {"n_term_extension": 0}
    rbcl_cds.trim_n_terminal_extension(row, seqs)
    assert row["n_term_trimmed"] == 0 and seqs["protein"] == SPINACH_PROTEIN


# --- reviewed read-error masks ---------------------------------------------------------

def masked(spans, five=True, three=True):
    seqs = {"analysis": SPINACH_CDS[:-3], "protein": SPINACH_PROTEIN}
    row = {"candidate_id": "X1.1_cds2", "five_prime_complete": five, "three_prime_complete": three}
    rbcl_cds.apply_masks(row, seqs, spans)
    return row, seqs


def test_mask_turns_a_span_into_missing_data():
    row, seqs = masked([(10, 12, SPINACH_PROTEIN[9:12], "mask")])
    assert seqs["analysis"][27:36] == "N" * 9 and seqs["protein"][9:12] == "XXX"
    assert seqs["analysis"][:27] == SPINACH_CDS[:27] and seqs["analysis"][36:] == SPINACH_CDS[36:-3]
    assert row["n_masked_codons"] == 3 and row["n_ambiguous"] == 9
    assert row["seq_hash"] == rbcl_cds.seq_hash(seqs["analysis"])
    assert row["five_prime_complete"] and row["three_prime_complete"]


def test_mask_reaching_either_end_makes_that_end_partial():
    n = len(SPINACH_PROTEIN)
    row, seqs = masked([(1, 2, SPINACH_PROTEIN[:2], "mask"),
                        (n - 3, n, SPINACH_PROTEIN[-4:], "mask")])
    assert not row["five_prime_complete"] and not row["three_prime_complete"]
    assert seqs["protein"].startswith("XX") and seqs["protein"].endswith("XXXX")


def test_keep_rows_are_checked_but_not_applied():
    row, seqs = masked([(10, 12, SPINACH_PROTEIN[9:12], "keep")])
    assert seqs["analysis"] == SPINACH_CDS[:-3] and row["n_masked_codons"] == 0
    with pytest.raises(ValueError, match="translate to"):
        masked([(10, 12, "WWW", "keep")])


def test_mask_whose_residues_moved_fails():
    with pytest.raises(ValueError, match="translate to"):
        masked([(11, 13, SPINACH_PROTEIN[9:12], "mask")])


def test_read_masks(tmp_path):
    path = tmp_path / "masks.tsv"
    header = "\t".join(rbcl_cds.MASK_COLUMNS)
    path.write_text(f"# reviewed\n{header}\nA1.1_cds2\t3\t5\tSKQ\tmask\tdel1\n"
                    "A1.1_cds2\t9\t9\tL\tkeep\treal\n")
    assert rbcl_cds.read_masks(str(path)) == {"A1.1_cds2": [(3, 5, "SKQ", "mask"),
                                                            (9, 9, "L", "keep")]}
    path.write_text(f"{header}\nA1.1_cds2\t3\t5\tSK\tmask\tlength mismatch\n")
    with pytest.raises(ValueError, match="bad row"):
        rbcl_cds.read_masks(str(path))
