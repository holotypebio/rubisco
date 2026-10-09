"""
Tests for translation, strict back-translation and the codon-safe column floor.

The downstream reconstruction cannot tell a shifted codon from a real substitution, so
these guard the places a frame shift could enter: an ambiguous residue the aligner might
handle oddly, a protein that is not the translation of its CDS, a padded or truncated CDS,
an ID present on one side only, and a floor that keeps part of a codon.
"""

import os
import subprocess
import sys

import pytest

import pal2nal
import trim_floor
from translate_markers import translate

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts")
CDS = "ATGTCACCACAAACAGAAACTAAAGCAAGTGTTGGATTCAAAGCT"   # 15 codons, MSPQTETKASVGFKA


def write(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    return str(path)


# --- translation ---------------------------------------------------------------------

def test_translate_normalises_ambiguity_to_x():
    """RAT->B, SAR->Z, MTT->J in Biopython; all must become X before alignment."""
    assert translate("ATGRATSARMTTNNN", 11) == "MXXXX"


def test_translate_strips_one_terminal_stop_and_rejects_internal_stops():
    assert translate("ATGGCATAA", 11) == "MA"
    with pytest.raises(ValueError, match="internal stop"):
        translate("ATGTAAGCA", 11)


def test_translate_rejects_non_multiple_of_three():
    with pytest.raises(ValueError, match="multiple of 3"):
        translate("ATGGC", 11)


# --- strict back-translation ----------------------------------------------------------

def test_back_translation_places_codons_and_whole_codon_gaps():
    protein = translate(CDS, 11)
    aligned = protein[:4] + "--" + protein[4:]
    out = pal2nal.back_translate("s", aligned, CDS, 11)
    assert out == CDS[:12] + "------" + CDS[12:]
    assert len(out) % 3 == 0


def test_x_residue_consumes_its_codon():
    cds = "ATGNNNGCA"
    assert pal2nal.back_translate("s", "M-XA", cds, 11) == "ATG---NNNGCA"


def test_back_translation_rejects_a_length_mismatch():
    with pytest.raises(pal2nal.BackTranslationError, match="residues"):
        pal2nal.back_translate("s", "MSPQ", CDS, 11)


def test_back_translation_rejects_a_residue_mismatch():
    with pytest.raises(pal2nal.BackTranslationError, match="differs .* residue 15"):
        pal2nal.back_translate("s", "MSPQTETKASVGFKV", CDS, 11)


def test_back_translation_accepts_a_synonymous_codon():
    cds = CDS[:-1] + "A"                                  # GCT -> GCA, still Ala
    assert pal2nal.back_translate("s", "MSPQTETKASVGFKA", cds, 11) == cds


def run_pal2nal(tmp_path, proteins, cds):
    return subprocess.run(
        [sys.executable, os.path.join(SCRIPTS, "fullcds", "pal2nal.py"),
         "--prot-aln", write(tmp_path / "p.fasta", proteins),
         "--nt-cds", write(tmp_path / "n.fasta", cds),
         "--output", str(tmp_path / "out.fasta")],
        capture_output=True, text=True)


def test_ids_must_match_on_both_sides(tmp_path):
    protein = translate(CDS, 11)
    missing_cds = run_pal2nal(tmp_path, [("a", protein), ("b", protein)], [("a", CDS)])
    assert missing_cds.returncode != 0 and "not in the CDS file" in missing_cds.stderr
    missing_protein = run_pal2nal(tmp_path, [("a", protein)], [("a", CDS), ("b", CDS)])
    assert missing_protein.returncode != 0 and "missing from the protein alignment" in missing_protein.stderr
    ok = run_pal2nal(tmp_path, [("a", protein)], [("a", CDS)])
    assert ok.returncode == 0


# --- floor ----------------------------------------------------------------------------

def test_effective_floor():
    assert trim_floor.effective_floor(10, 15, 0.001) == 2
    assert trim_floor.effective_floor(1000, 15, 0.001) == 15
    assert trim_floor.effective_floor(62335, 15, 0.001) == 63


def run_floor(tmp_path, records, metadata=None, min_count=2, frac=0.0):
    args = [sys.executable, os.path.join(SCRIPTS, "fullcds", "trim_floor.py"),
            "--input", write(tmp_path / "in.fasta", records),
            "--output", str(tmp_path / "out.fasta"),
            "--kept-columns", str(tmp_path / "kept.txt"),
            "--min-count", str(min_count), "--frac", str(frac)]
    if metadata:
        (tmp_path / "meta.tsv").write_text(
            "candidate_id\tclade\n" + "".join(f"{k}\t{v}\n" for k, v in metadata.items()))
        args += ["--metadata", str(tmp_path / "meta.tsv"), "--report", str(tmp_path / "report.tsv")]
    return subprocess.run(args, capture_output=True, text=True)


def test_floor_keeps_and_drops_whole_codons(tmp_path):
    # 30+ sequences so the absolute floor applies; one rare 2-codon insertion
    records = [(f"s{i}", "ATG---GCA") for i in range(40)] + [("rare", "ATGCCCGCA")]
    result = run_floor(tmp_path, records, metadata={"rare": "ferns"}, min_count=5)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "out.fasta").read_text().split("\n")
    assert out[1] == "ATGGCA"
    assert (tmp_path / "kept.txt").read_text().split() == ["1", "2", "3", "7", "8", "9"]
    report = (tmp_path / "report.tsv").read_text().splitlines()
    ferns = next(line.split("\t") for line in report if line.startswith("ferns"))
    assert ferns[1:4] == ["1", "3", "1"]          # 1 sequence, 3 codons, 1 codon lost


def test_floor_rejects_a_non_codon_gap(tmp_path):
    records = [(f"s{i}", "ATG-CAGCA") for i in range(40)]
    result = run_floor(tmp_path, records)
    assert result.returncode != 0 and "unequal column occupancy" in result.stderr


def test_floor_rejects_width_not_multiple_of_three(tmp_path):
    result = run_floor(tmp_path, [("a", "ATGG"), ("b", "ATGC")])
    assert result.returncode != 0 and "multiple of 3" in result.stderr
