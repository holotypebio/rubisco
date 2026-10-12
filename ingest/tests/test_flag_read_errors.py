"""
Tests for the read-error review tool: a frameshift is found where the frame breaks and
closes where it is restored or at the read's end, codon indels are not frameshifts, and a
read that only differs by substitutions is never flagged.
"""

import flag_read_errors as fre
from genbank_helpers import SPINACH_CDS, SPINACH_PROTEIN

CDS = SPINACH_CDS[:-3]
CODONS = {r: CDS[3 * r:3 * r + 3] for r in range(len(CDS) // 3)}
RESIDUES = dict(enumerate(SPINACH_PROTEIN))


def spans(read):
    """Mapping: the read's codon q sits at reference residue q (no codon indels here)."""
    return fre.frameshift_spans(read, tuple(range(len(read) // 3)), CODONS)


def test_in_frame_read_has_no_spans():
    assert spans(CDS) == []
    substituted = CDS[:300] + ("A" if CDS[300] != "A" else "C") + CDS[301:]
    assert spans(substituted) == []


def test_compensating_indels_close_the_span():
    # Drop a base in codon 100 and add one in codon 104: codons 100-104 are out of frame.
    read = CDS[:301] + CDS[302:313] + "G" + CDS[313:]
    assert len(read) == len(CDS)
    [(first, last, indels)] = spans(read)
    assert 99 <= first <= 100 and 103 <= last <= 104
    assert [n for _, n in indels] == [-1, 1]


def test_shift_running_off_the_read_end_spans_to_the_end():
    # Two deletions 12 nt apart near the 3' end, as in the KC16/KF16 grass reads.
    end = 3 * 430
    read = CDS[:end - 21] + CDS[end - 20:end - 9] + CDS[end - 8:end]
    read = read[:len(read) - len(read) % 3]
    [(first, last, indels)] = spans(read)
    assert last == len(read) // 3 - 1 and first <= (end - 21) // 3 + 1
    assert [n for _, n in indels] == [-1, -1]


def test_codon_deletion_is_not_a_frameshift():
    read = CDS[:300] + CDS[303:]
    mapping = tuple(list(range(100)) + list(range(101, len(CDS) // 3)))
    assert fre.frameshift_spans(read, mapping, CODONS) == []


def test_signature_needs_the_shifted_frame_to_explain_the_window():
    read = CDS[:301] + CDS[302:313] + "G" + CDS[313:]
    protein = fre.translate(read)
    mapping = tuple(range(len(protein)))
    flagged = fre.signature_windows(read, protein, mapping, RESIDUES, 4, 1, 3)
    assert flagged and min(flagged) >= 96 and max(flagged) <= 107
    # A block of unrelated residues (not a shifted copy) is not flagged.
    scrambled = CDS[:300] + "TGGTGGTGGTGGTGGTGG" + CDS[318:]
    protein = fre.translate(scrambled)
    assert not fre.signature_windows(scrambled, protein, mapping, RESIDUES, 4, 1, 3)


def test_shared_artifact_copies_a_confirmed_span_to_identical_bases():
    end = 3 * 430
    bad = CDS[:end - 21] + CDS[end - 20:end - 9] + CDS[end - 8:end]
    bad = bad[:len(bad) - len(bad) % 3]
    n = len(bad) // 3
    sequences = {"A1.1_cds2": bad, "B1.1_cds2": bad, "C1.1_cds2": CDS[:end]}
    extracted = {name: fre.translate(seq) for name, seq in sequences.items()}
    maps = {fre.translate(seq): tuple(range(len(seq) // 3)) for seq in sequences.values()}
    candidates = {name: {"tier": "near_complete", "five_prime_complete": "false",
                         "three_prime_complete": "false", "organism": "x", "genus": "g",
                         "family": "f", "is_representative": "true"} for name in sequences}
    confirmed = {"candidate_id": "A1.1_cds2", "status": "frameshift", "first_codon": n - 5,
                 "last_codon": n, "ref_first": n - 5, "observed": extracted["A1.1_cds2"][-6:],
                 "n_codons": n, "same_as": "", "indels": "del1@codon424;del1@codon428"}
    found = fre.shared_artifacts([confirmed], sequences, extracted, candidates, maps)
    assert [(r["candidate_id"], r["first_codon"], r["last_codon"], r["same_as"]) for r in found] \
        == [("B1.1_cds2", n - 5, n, "A1.1_cds2")]
