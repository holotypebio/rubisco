"""
Shared helpers: build synthetic GenBank flat files in memory.

Records are written as text and parsed back with Biopython, so tests exercise the same
location-string parsing (fuzzy ends, complement/join nesting, remote references) as the
real archive.
"""

import io
import os
import sys
import warnings

import pytest
from Bio import BiopythonParserWarning, SeqIO
from Bio.Seq import Seq

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(TESTS_DIR, "..", "scripts"))

REFERENCE_DIR = os.path.join(TESTS_DIR, "..", "defaults", "reference")


def _read_fasta_seq(path):
    with open(path) as handle:
        return "".join(line.strip() for line in handle if not line.startswith(">"))


# Spinach rbcL: 1,428 nt CDS including the stop; 475 aa protein
SPINACH_CDS = _read_fasta_seq(os.path.join(REFERENCE_DIR, "NC_002202.1_rbcL_53825-55252.fna"))
SPINACH_PROTEIN = _read_fasta_seq(os.path.join(REFERENCE_DIR, "NP_054944.1.faa"))


def revcomp(sequence: str) -> str:
    return str(Seq(sequence).reverse_complement())


def _qualifier_lines(key, value):
    pad = " " * 21
    if value is True:
        return [f"{pad}/{key}"]
    if isinstance(value, int):
        return [f"{pad}/{key}={value}"]
    text = f'/{key}="{value}"'
    lines = []
    while len(text) > 58:
        lines.append(pad + text[:58])
        text = text[58:]
    lines.append(pad + text)
    return lines


def make_genbank(sequence, features, accession="TEST000001", version=1, topology="linear",
                 definition="Synthetic test record.", comment=None, organelle="plastid:chloroplast",
                 mol_type="genomic DNA", taxid=3562, organism="Spinacia oleracea",
                 contig=None, keywords="."):
    """Return GenBank flat-file text.

    features: list of (type, location_string, {qualifier: value}); a True value writes a
    flag qualifier (e.g. /pseudo). A source feature is added automatically. With
    contig set, the record has a CONTIG line instead of a sequence.
    """
    length = len(sequence) if contig is None else contig[1]
    locus = ("LOCUS" + " " * 7 + accession.ljust(16) + " " + str(length).rjust(11) + " bp "
             + "   " + "DNA".ljust(6) + "  " + topology.ljust(8) + " PLN 01-JAN-2026")
    lines = [
        locus,
        f"DEFINITION  {definition}",
        f"ACCESSION   {accession}",
        f"VERSION     {accession}.{version}",
        f"KEYWORDS    {keywords}",
        f"SOURCE      chloroplast {organism}",
        f"  ORGANISM  {organism}",
        "            Eukaryota; Viridiplantae; Streptophyta.",
    ]
    if comment:
        lines.append(f"COMMENT     {comment}")
    lines.append("FEATURES             Location/Qualifiers")
    source_qualifiers = {"organism": organism, "mol_type": mol_type, "db_xref": f"taxon:{taxid}"}
    if organelle:
        source_qualifiers["organelle"] = organelle
    all_features = [("source", f"1..{length}", source_qualifiers)] + list(features)
    for feature_type, location, qualifiers in all_features:
        lines.append(f"     {feature_type.ljust(16)}{location}")
        for key, value in qualifiers.items():
            lines.extend(_qualifier_lines(key, value))
    if contig is not None:
        lines.append(f"CONTIG      {contig[0]}")
    else:
        lines.append("ORIGIN")
        lower = sequence.lower()
        for start in range(0, len(lower), 60):
            blocks = [lower[i:i + 10] for i in range(start, min(start + 60, len(lower)), 10)]
            lines.append(f"{start + 1:>9} " + " ".join(blocks))
    lines.append("//")
    return "\n".join(lines) + "\n"


def parse_genbank(text):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonParserWarning)
        return SeqIO.read(io.StringIO(text), "genbank")


def translate11(sequence: str) -> str:
    return str(Seq(sequence).translate(table=11))


@pytest.fixture
def spinach_cds():
    return SPINACH_CDS


@pytest.fixture
def spinach_protein():
    return SPINACH_PROTEIN
