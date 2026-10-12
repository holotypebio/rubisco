#!/usr/bin/env python3
"""
Pure functions for finding rbcL CDS features in GenBank records and deriving an
analysis-ready coding sequence from each.

The downstream codon-aware (nt-full) chain translates whatever it is given with no
codon_start handling and no translation check, so every frame decision is made here:

- Features are extracted with feature.extract(), never by slicing between minimum and
  maximum coordinates: that handles strand, joins and origin-spanning locations.
  (location.start/end are the min/max over all parts, so an origin-spanning join
  appears to cover the whole record.)
- 5'/3' completeness is read in biological orientation. Biopython stores the parts of
  a compound location in biological order, so the 5' end is parts[0].start on the plus
  strand and parts[0].end on the minus strand.
- Translation is done here (Bio.Seq.translate with cds=False) rather than with
  feature.translate(), which raises on every partial CDS and ignores /transl_except.
- Nucleotides are never edited to reproduce an annotated protein. A disagreement is
  recorded and routed to review.
"""

import csv
import hashlib
import re
from functools import lru_cache

from Bio.Data import CodonTable
from Bio.Data.CodonTable import TranslationError
from Bio.Seq import UndefinedSequenceError, translate
from Bio.SeqFeature import ExactPosition

DEFAULT_TRANSL_TABLE = 11          # Bacterial, Archaeal and Plant Plastid code
AMBIGUOUS_AA = frozenset("XBZJ")   # ambiguous codons translate to any of these

LARGE_SUBUNIT_RE = re.compile(r"large[\s_-]*(sub[\s_-]*unit|chain)", re.IGNORECASE)
RUBISCO_RE = re.compile(r"ribulose|rubisco|carboxylase", re.IGNORECASE)
NOT_RBCL_RE = re.compile(r"small|methyltransferase|binding|chaperon|activase|assembly|"
                         r"accumulation|like", re.IGNORECASE)
EDITING_RE = re.compile(r"\bRNA[\s-]*edit|\bedit(ed|ing)\b", re.IGNORECASE)
REFSEQ_SOURCE_RE = re.compile(r"(?:identical to|derived from)\s+([A-Z]{1,6}_?\d+(?:\.\d+)?)",
                              re.IGNORECASE)


# ---------------------------------------------------------------------------
# Qualifier helpers
# ---------------------------------------------------------------------------

def qualifier(feature, key: str, default: str = "") -> str:
    if feature is None:
        return default
    values = feature.qualifiers.get(key)
    return " ".join(str(values[0]).split()) if values else default


def is_rbcl_name(value: str) -> bool:
    return value.strip().lower() == "rbcl"


def product_is_large_subunit(product: str) -> bool:
    return bool(product and LARGE_SUBUNIT_RE.search(product) and RUBISCO_RE.search(product)
                and not NOT_RBCL_RE.search(product))


def overlaps(location_a, location_b) -> bool:
    """Part-wise overlap test, so origin-spanning locations are handled correctly."""
    return any(a.start < b.end and b.start < a.end
               for a in location_a.parts for b in location_b.parts)


def insdc_location(location, record_length: int) -> str:
    try:
        from Bio.SeqIO.InsdcIO import _insdc_location_string
        return _insdc_location_string(location, record_length)
    except Exception:  # private helper; fall back to Biopython's own notation
        return str(location)


# ---------------------------------------------------------------------------
# Candidate selection
# ---------------------------------------------------------------------------

def rbcl_gene_features(record) -> list:
    return [f for f in record.features
            if f.type == "gene" and any(is_rbcl_name(g) for g in f.qualifiers.get("gene", []))]


def select_candidates(record):
    """Return [(feature_index, feature, selection_method)] for every rbcL CDS candidate.

    1. gene_qualifier: a CDS whose /gene is rbcL (case-insensitive).
    2. gene_feature_span: a CDS with no /gene whose location equals that of a gene
       feature named rbcL.
    3. product_name: a CDS with no /gene whose /product names the Rubisco large subunit.
       Evidence is weaker, so these are routed to review downstream.
    A CDS whose /gene names anything else (rbcS, ...) is never a candidate.
    """
    gene_locations = {str(f.location) for f in rbcl_gene_features(record)}
    candidates = []
    for index, feature in enumerate(record.features):
        if feature.type != "CDS":
            continue
        genes = feature.qualifiers.get("gene", [])
        if genes:
            if any(is_rbcl_name(g) for g in genes):
                candidates.append((index, feature, "gene_qualifier"))
        elif str(feature.location) in gene_locations:
            candidates.append((index, feature, "gene_feature_span"))
        elif product_is_large_subunit(qualifier(feature, "product")):
            candidates.append((index, feature, "product_name"))
    return candidates


# ---------------------------------------------------------------------------
# Location geometry
# ---------------------------------------------------------------------------

def end_completeness(location):
    """Return (five_prime_complete, three_prime_complete) in biological orientation."""
    first, last = location.parts[0], location.parts[-1]
    five = first.end if first.strand == -1 else first.start
    three = last.start if last.strand == -1 else last.end
    return isinstance(five, ExactPosition), isinstance(three, ExactPosition)


def strand_label(location) -> str:
    strands = {part.strand for part in location.parts}
    if strands == {1}:
        return "+"
    if strands == {-1}:
        return "-"
    return "mixed"


# ---------------------------------------------------------------------------
# Translation
# ---------------------------------------------------------------------------

def parse_int(value: str, default: int):
    try:
        return int(value), True
    except (TypeError, ValueError):
        return default, False


def compare_translation(computed: str, annotated: str, trim_3p: int):
    """Compare our translation with the annotated /translation.

    Returns (status, n_differences, first_difference_1based).
    """
    if not annotated:
        return "absent", 0, ""
    if computed == annotated:
        return "match", 0, ""
    n = min(len(computed), len(annotated))
    diffs = [i for i in range(n) if computed[i] != annotated[i]]
    hard = [i for i in diffs
            if computed[i] not in AMBIGUOUS_AA and annotated[i] not in AMBIGUOUS_AA]
    if len(computed) == len(annotated):
        if not hard:
            return "match_ambiguous", len(diffs), ""
        return "mismatch", len(hard), hard[0] + 1
    if len(annotated) == len(computed) + 1 and trim_3p and not hard:
        # NCBI translates a final partial codon when its residue is unambiguous
        return "partial_codon_extra", 1, ""
    first = hard[0] + 1 if hard else n + 1
    return "mismatch", len(hard) + abs(len(computed) - len(annotated)), first


def seq_hash(sequence: str) -> str:
    return hashlib.sha256(sequence.encode()).hexdigest()[:20]


# ---------------------------------------------------------------------------
# Reference alignment
# ---------------------------------------------------------------------------

def make_reference_aligner():
    from Bio.Align import PairwiseAligner
    aligner = PairwiseAligner(scoring="blastp")
    aligner.mode = "local"
    return aligner


def align_to_reference(aligner, reference: str, protein: str) -> dict:
    """Local protein alignment against the reference rbcL.

    Coordinates are 1-based and closed. An extension counts query residues beyond a
    reference terminus, e.g. an annotator-chosen upstream start codon: n_term_extension
    is non-zero only when the alignment reaches reference residue 1, c_term_extension
    only when it reaches the last reference residue. (Residues left unaligned because
    the termini diverge are not extensions; qry_aa_start/end still report them.)
    """
    empty = {"ref_identity": "", "ref_aligned_aa": 0, "ref_aa_start": "", "ref_aa_end": "",
             "qry_aa_start": "", "qry_aa_end": "", "ref_coverage": 0.0,
             "n_term_extension": "", "c_term_extension": ""}
    if not protein:
        return empty
    try:
        alignment = aligner.align(reference, protein)[0]
    except (IndexError, ValueError):
        return empty
    ref_blocks, qry_blocks = alignment.aligned
    if len(ref_blocks) == 0:
        return empty
    identities = aligned = 0
    for (r0, r1), (q0, q1) in zip(ref_blocks, qry_blocks):
        segment_ref = reference[r0:r1]
        segment_qry = protein[q0:q1]
        aligned += r1 - r0
        identities += sum(a == b for a, b in zip(segment_ref, segment_qry))
    ref_start, ref_end = int(ref_blocks[0][0]), int(ref_blocks[-1][1])
    qry_start, qry_end = int(qry_blocks[0][0]), int(qry_blocks[-1][1])
    return {
        "ref_identity": round(identities / aligned, 4) if aligned else "",
        "ref_aligned_aa": aligned,
        "ref_aa_start": ref_start + 1,
        "ref_aa_end": ref_end,
        "qry_aa_start": qry_start + 1,
        "qry_aa_end": qry_end,
        "ref_coverage": round((ref_end - ref_start) / len(reference), 4),
        "n_term_extension": qry_start if ref_start == 0 else 0,
        "c_term_extension": len(protein) - qry_end if ref_end == len(reference) else 0,
    }


def trim_n_terminal_extension(row: dict, seqs: dict):
    """Cut an annotator's upstream-start extension back to the canonical start, in place.

    Plastome annotators often start rbcL at an upstream ATG (MSCREGL... before MSPQTETK...).
    That is not rbcL protein, and left in the alignment it toggled on and off across the tree,
    putting a 7-residue prefix into ~10% of reconstructed ancestors. When the reference alignment
    reports an N-terminal extension of k residues and residue k+1 (the one aligned to the
    reference's Met1) is Met, the analysis CDS and protein start there. Otherwise nothing is
    trimmed. Alignment metrics and the translation check keep describing the record as
    annotated; n_term_trimmed records the codons removed.
    """
    k = row.get("n_term_extension") or 0
    row["n_term_trimmed"] = 0
    if not seqs or not k or seqs["protein"][k:k + 1] != "M":
        return
    analysis = seqs["analysis"][3 * k:]
    seqs["analysis"] = analysis
    seqs["protein"] = seqs["protein"][k:]
    row.update({
        "analysis_length": len(analysis),
        "n_ambiguous": sum(base not in "ACGT" for base in analysis),
        "internal_stops": seqs["protein"].count("*"),
        "seq_hash": seq_hash(analysis),
        "n_term_trimmed": k,
    })
    if row.get("five_prime_complete"):
        row["start_codon"] = analysis[:3]
        row["start_codon_valid"] = True


MASK_COLUMNS = ["candidate_id", "first_codon", "last_codon", "observed", "action", "evidence"]
MASK_ACTIONS = ("mask", "keep")


def read_masks(path: str) -> dict:
    """Reviewed codon spans: candidate_id -> [(first_codon, last_codon, observed, action)]."""
    masks = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader((line for line in handle if not line.startswith("#")),
                                delimiter="\t")
        if reader.fieldnames != MASK_COLUMNS:
            raise ValueError(f"{path}: columns must be {MASK_COLUMNS}")
        for row in reader:
            first, last, observed = int(row["first_codon"]), int(row["last_codon"]), row["observed"]
            if not 1 <= first <= last or len(observed) != last - first + 1 \
                    or row["action"] not in MASK_ACTIONS:
                raise ValueError(f"{path}: {row['candidate_id']}: bad row {first}-{last} "
                                 f"{observed!r} {row['action']!r}")
            masks.setdefault(row["candidate_id"], []).append((first, last, observed, row["action"]))
    return masks


def apply_masks(row: dict, seqs: dict, spans: list):
    """Turn reviewed read errors into missing data (N), in place.

    A frameshifting read error makes a run of codons translate as nonsense. Downstream it looks
    like a burst of real substitutions that pulls the tip toward anything sharing the error.
    Codons are 1-based in the analysis CDS after N-terminal trimming. `observed` is what each
    span must translate to, checked for `keep` rows too: a mismatch fails extraction, so a
    changed coordinate can never mask the wrong codons. A masked span that reaches either end
    of the CDS means the read ends out of frame: a start or stop codon read in that frame is
    not rbcL's, so that end becomes partial. Alignment metrics keep describing the record as
    annotated.
    """
    row["n_masked_codons"] = 0
    if not spans:
        return
    if not seqs:
        raise ValueError(f"{row['candidate_id']}: listed in masks but has no analysis sequence")
    analysis, protein = seqs["analysis"], seqs["protein"]
    for first, last, observed, action in spans:
        if protein[first - 1:last] != observed:
            raise ValueError(f"{row['candidate_id']}: codons {first}-{last} translate to "
                             f"{protein[first - 1:last]!r}, the mask lists {observed!r}")
        if action != "mask":
            continue
        n = last - first + 1
        analysis = analysis[:3 * (first - 1)] + "N" * 3 * n + analysis[3 * last:]
        protein = protein[:first - 1] + "X" * n + protein[last:]
        row["n_masked_codons"] += n
        if first == 1:
            row["five_prime_complete"] = False
        if last == len(protein):
            row["three_prime_complete"] = False
    seqs["analysis"], seqs["protein"] = analysis, protein
    row.update({
        "n_ambiguous": sum(base not in "ACGT" for base in analysis),
        "internal_stops": protein.count("*"),
        "seq_hash": seq_hash(analysis),
    })


class ReferenceAligner:
    """Caches alignments: identical proteins are very common among rbcL records."""

    def __init__(self, reference: str):
        self.reference = reference
        self.aligner = make_reference_aligner()
        self.align = lru_cache(maxsize=200_000)(self._align)

    def _align(self, protein: str) -> dict:
        return align_to_reference(self.aligner, self.reference, protein)


# ---------------------------------------------------------------------------
# Per-record and per-candidate analysis
# ---------------------------------------------------------------------------

def source_feature(record):
    for feature in record.features:
        if feature.type == "source":
            return feature
    return None


def record_info(record) -> dict:
    """Record-level provenance, source and sample metadata."""
    source = source_feature(record)
    taxid = ""
    for xref in (source.qualifiers.get("db_xref", []) if source else []):
        if xref.startswith("taxon:"):
            taxid = xref.split(":", 1)[1]
    dbxrefs = record.dbxrefs or []
    references = record.annotations.get("references", []) or []
    pubmed_ids = sorted({r.pubmed_id for r in references if getattr(r, "pubmed_id", "")})
    keywords = record.annotations.get("keywords", []) or []
    title = record.description or ""
    comment = record.annotations.get("comment", "") or ""
    refseq_match = REFSEQ_SOURCE_RE.search(comment)
    return {
        "accession": record.id,
        "title": title,
        "record_length": len(record),
        "topology": record.annotations.get("topology", ""),
        "molecule_type": record.annotations.get("molecule_type", ""),
        "division": record.annotations.get("data_file_division", ""),
        "record_date": record.annotations.get("date", ""),
        "organism": qualifier(source, "organism") or record.annotations.get("organism", ""),
        "taxid": taxid,
        "mol_type": qualifier(source, "mol_type"),
        "organelle": qualifier(source, "organelle"),
        "voucher": qualifier(source, "specimen_voucher"),
        "isolate": qualifier(source, "isolate"),
        "strain": qualifier(source, "strain"),
        "cultivar": qualifier(source, "cultivar"),
        "collection_date": qualifier(source, "collection_date"),
        "geo_loc_name": qualifier(source, "geo_loc_name") or qualifier(source, "country"),
        "lat_lon": qualifier(source, "lat_lon"),
        "isolation_source": qualifier(source, "isolation_source"),
        "bioproject": ";".join(x.split(":", 1)[1] for x in dbxrefs if x.startswith("BioProject:")),
        "biosample": ";".join(x.split(":", 1)[1] for x in dbxrefs if x.startswith("BioSample:")),
        "pubmed_ids": ";".join(pubmed_ids),
        "unverified": title.upper().startswith("UNVERIFIED")
        or any("UNVERIFIED" in k.upper() for k in keywords),
        "refseq_derived_from": refseq_match.group(1) if refseq_match else "",
    }


def analyze_candidate(record, index: int, feature, method: str, rbcl_genes: list):
    """Derive QC metrics and sequences for one candidate CDS.

    Returns (row, sequences) where sequences is None when extraction failed, else a dict
    with 'raw' (feature.extract output, as annotated), 'analysis' (in frame from
    codon_start, terminal stop removed, trailing partial codon trimmed) and 'protein'
    (translation of 'analysis', initiator residue set to M on a complete 5' end).
    """
    location = feature.location
    parts = location.parts
    five_ok, three_ok = end_completeness(location)

    codon_start, ok = parse_int(qualifier(feature, "codon_start", "1"), 1)
    codon_start_valid = ok and codon_start in (1, 2, 3)
    if not codon_start_valid:
        codon_start = 1
    table_text = qualifier(feature, "transl_table")
    table_id, table_annotated = parse_int(table_text, DEFAULT_TRANSL_TABLE)
    if table_id not in CodonTable.unambiguous_dna_by_id:
        table_id, table_annotated = DEFAULT_TRANSL_TABLE, False

    gene_pseudo = any(("pseudo" in g.qualifiers or "pseudogene" in g.qualifiers)
                      and overlaps(g.location, location) for g in rbcl_genes)
    notes = " ".join(feature.qualifiers.get("note", []))
    exception = qualifier(feature, "exception")
    transl_except = ";".join(feature.qualifiers.get("transl_except", []))
    editing = bool(EDITING_RE.search(notes) or EDITING_RE.search(exception))

    row = {
        "candidate_id": f"{record.id}_cds{index}",
        "feature_index": index,
        "selection_method": method,
        "gene": qualifier(feature, "gene"),
        "product": qualifier(feature, "product"),
        "protein_id": qualifier(feature, "protein_id"),
        "location": insdc_location(location, len(record)),
        "strand": strand_label(location),
        "n_parts": len(parts),
        "codon_start": codon_start if codon_start_valid else qualifier(feature, "codon_start"),
        "codon_start_valid": codon_start_valid,
        "transl_table": table_id,
        "transl_table_source": "annotated" if table_annotated else "default",
        "pseudo": "pseudo" in feature.qualifiers or "pseudogene" in feature.qualifiers
        or gene_pseudo,
        "exception": exception,
        "transl_except": transl_except,
        "editing_note": editing,
        "five_prime_complete": five_ok,
        "three_prime_complete": three_ok,
        "extraction": "ok",
        "raw_length": "",
        "analysis_length": "",
        "trim_5p": "",
        "trim_3p": "",
        "start_codon": "",
        "start_codon_valid": "",
        "has_terminal_stop": "",
        "internal_stops": "",
        "n_ambiguous": "",
        "translation_check": "",
        "translation_differences": "",
        "translation_first_difference": "",
        "seq_hash": "",
    }

    if any(part.ref for part in parts):
        row["extraction"] = "failed:remote_reference"
        return row, None
    try:
        raw = str(feature.extract(record.seq)).upper()
    except UndefinedSequenceError:
        row["extraction"] = "failed:undefined_sequence"
        return row, None
    except ValueError as error:
        row["extraction"] = f"failed:extract_error:{' '.join(str(error).split())[:80]}"
        return row, None

    offset = codon_start - 1
    in_frame = raw[offset:]
    remainder = len(in_frame) % 3
    coding = in_frame[:len(in_frame) - remainder]
    table = CodonTable.unambiguous_dna_by_id[table_id]
    try:
        aa = translate(coding, table=table_id)
    except TranslationError as error:
        row["extraction"] = f"failed:translation_error:{' '.join(str(error).split())[:80]}"
        return row, None

    has_stop = aa.endswith("*")
    if has_stop and three_ok:
        # strip a terminal stop only where the annotation says the 3' end is complete;
        # on a 3'-partial CDS a final stop is premature and counts as internal
        analysis, protein = coding[:-3], aa[:-1]
    else:
        analysis, protein = coding, aa

    start_codon = in_frame[:3] if five_ok and codon_start == 1 else ""
    start_valid = start_codon in table.start_codons if start_codon else ""
    if start_codon and start_valid and protein:
        protein = "M" + protein[1:]

    check, n_diff, first_diff = compare_translation(
        protein, qualifier(feature, "translation").replace(" ", ""), remainder)
    if exception or transl_except or editing:
        check = "exception_annotated"

    row.update({
        "raw_length": len(raw),
        "analysis_length": len(analysis),
        "trim_5p": offset,
        "trim_3p": remainder,
        "start_codon": start_codon,
        "start_codon_valid": start_valid,
        "has_terminal_stop": has_stop and three_ok,
        "internal_stops": protein.count("*"),
        "n_ambiguous": sum(base not in "ACGT" for base in analysis),
        "translation_check": check,
        "translation_differences": n_diff,
        "translation_first_difference": first_diff,
        "seq_hash": seq_hash(analysis) if analysis else "",
    })
    return row, {"raw": raw, "analysis": analysis, "protein": protein}
