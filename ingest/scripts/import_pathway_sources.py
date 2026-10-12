#!/usr/bin/env python3
"""
One-off importer: turn the raw pathway source files into the vendored rule tables in
defaults/pathway/rules/. Not part of the Snakemake workflow; rerun it only when a source is
re-downloaded, then review the diff. Sage (2016) is transcribed by hand from its PDF tables.

Each subcommand reads one source and writes rules/<key>.tsv with the columns
taxon, rank, family, pathway, lineage, source, detail (see defaults/pathway/README.md).

The .xls/.xlsx/.pdf sources need xlrd, openpyxl and pypdf, which the rubisco env does not
carry:
    python -m pip install --target /tmp/pathway-pylib xlrd==2.0.2 openpyxl==3.1.5 pypdf
    PYTHONPATH=/tmp/pathway-pylib python scripts/import_pathway_sources.py ...

Usage:
    python import_pathway_sources.py osborne2014 --genera nph12942-sup-0005-tables3.xls \
        --panicum nph12942-sup-0006-tables4.xls --output defaults/pathway/rules/osborne2014.tsv
    python import_pathway_sources.py gilman2023 --table Supplementary-Table-S3.csv \
        --output defaults/pathway/rules/gilman2023.tsv
    python import_pathway_sources.py lundgren2017 --table erw451_suppl_supplementary_table_s2.xlsx \
        --output defaults/pathway/rules/lundgren2017.tsv
    python import_pathway_sources.py schussler2017 --jats PMC5853613.xml \
        --output defaults/pathway/rules/schussler2017.tsv
    python import_pathway_sources.py crayn2015 --table Table_1_emended_xls_for_DRYAD.xlsx \
        --output defaults/pathway/rules/crayn2015.tsv
    python import_pathway_sources.py frohlich2022 --table boab082_suppl_supplementary_table.xlsx \
        --output defaults/pathway/rules/frohlich2022.tsv
    python import_pathway_sources.py bruhl2007 --pdf "Photosynthetic Pathways in Cyperaceae.pdf" \
        --output defaults/pathway/rules/bruhl2007.tsv
    python import_pathway_sources.py horn2014 --pdf evo12534-sup-0001-SuppMAT.pdf \
        --output defaults/pathway/rules/horn2014.tsv

Schütze et al. (2003) and Kadereit et al. (2010) are transcribed by hand (schutze2003.tsv,
kadereit2010.tsv).
"""

import argparse
import csv
import os
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

COLUMNS = ["taxon", "rank", "family", "pathway", "lineage", "source", "detail"]
PATHWAY_TEXT = {"C3": "C3", "C4": "C4", "C3-C4": "C3-C4", "C3–C4": "C3-C4"}


def clean(text) -> str:
    """One line, no tabs or double quotes (augur reads metadata with pandas)."""
    return " ".join(str(text or "").replace('"', "'").split())


def write_rules(rows: list, output: str):
    """Duplicates that agree collapse to the first; duplicates that disagree are all dropped."""
    states = {}
    for row in rows:
        states.setdefault((row["taxon"], row["rank"]), set()).add(row["pathway"])
    seen, unique = set(), []
    for row in rows:
        key = (row["taxon"], row["rank"])
        if len(states[key]) > 1:
            if key not in seen:
                print(f"  {key} listed as {sorted(states[key])}: dropped", file=sys.stderr)
            seen.add(key)
            continue
        if key in seen:
            continue
        seen.add(key)
        unique.append(row)
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    with open(tmp, "w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in unique:
            handle.write("\t".join(clean(row.get(c, "")) for c in COLUMNS) + "\n")
    os.replace(tmp, out)
    counts = {}
    for row in unique:
        counts[row["pathway"]] = counts.get(row["pathway"], 0) + 1
    print(f"Wrote {len(unique)} rules to {output}: {counts}", file=sys.stderr)


def rule(taxon, rank, family, pathway, source, lineage="", detail="") -> dict:
    return {"taxon": taxon, "rank": rank, "family": family, "pathway": pathway,
            "lineage": lineage, "source": source, "detail": detail}


UNCERTAIN = {"cf.", "aff.", "x", "×", "sp.", "spp."}


def binomial(text: str) -> str:
    """'Anabasis aphylla L.' -> 'Anabasis aphylla'; keeps subsp./var. epithets. Returns ''
    for uncertain or hybrid names ('Dyckia cf. ...', 'Tillandsia × ...')."""
    words = clean(text).split()
    if len(words) < 2 or words[1] in UNCERTAIN:
        return ""
    keep = words[:2]
    for i in range(2, len(words) - 1):
        if words[i] in ("subsp.", "var.", "ssp."):
            keep += ["subsp." if words[i] == "ssp." else words[i], words[i + 1]]
            break
    return " ".join(keep)


# --- Osborne et al. 2014 ------------------------------------------------------------------

def osborne_pathway(text: str):
    text = clean(text)
    if text in ("C3", "C4"):
        return text, ""
    if text.casefold() == "unknown" or not text:
        return None, ""
    return "mixed", f"Osborne 2014: {text}"


def import_osborne(genera: str, panicum: str, output: str):
    import xlrd
    rows = []
    sheet = xlrd.open_workbook(genera).sheet_by_index(0)
    header = next(r for r in range(sheet.nrows)
                  if str(sheet.cell_value(r, 0)).startswith("Genus Authority"))
    for r in range(header + 1, sheet.nrows):
        name, types = str(sheet.cell_value(r, 0)).strip(), sheet.cell_value(r, 1)
        if not name:
            continue
        pathway, detail = osborne_pathway(types)
        if pathway:
            rows.append(rule(name.split()[0], "genus", "Poaceae", pathway, "osborne2014",
                             detail=detail))
    sheet = xlrd.open_workbook(panicum).sheet_by_index(0)
    header = next(r for r in range(sheet.nrows) if sheet.cell_value(r, 0) == "Species")
    for r in range(header + 1, sheet.nrows):
        name, pathway = clean(sheet.cell_value(r, 0)), clean(sheet.cell_value(r, 2))
        if name and pathway in ("C3", "C4"):
            rows.append(rule(binomial(name), "species", "Poaceae", pathway, "osborne2014",
                             detail="Panicum s.l. (Osborne 2014 Table S4)"))
    write_rules(rows, output)


# --- Gilman et al. 2023 -------------------------------------------------------------------

def import_gilman(table: str, output: str):
    rows = []
    with open(table, newline="") as handle:
        for row in csv.DictReader(handle):
            bin_ = row["Bin"].strip()
            detail = f"Gilman 2023 bin {bin_}, ~{row['Species with CAM (%)'].strip()} of " \
                     f"{row['Species'].strip()} species CAM"
            pathway = {"All": "CAM", "Few": "C3"}.get(bin_, "mixed")
            rows.append(rule(row["Genus"].strip(), "genus", row["Family"].strip(), pathway,
                             "gilman2023", detail=detail))
    write_rules(rows, output)


# --- Lundgren & Christin 2017 -------------------------------------------------------------

# The table files Flaveria under its AMARANTHACEAE heading, and NCBI places Heliotropium in
# Heliotropiaceae rather than Boraginaceae.
LUNDGREN_FAMILY = {"Flaveria": "Asteraceae", "Heliotropium": "Heliotropiaceae"}

def import_lundgren(table: str, output: str):
    import openpyxl
    sheet = openpyxl.load_workbook(table, read_only=True, data_only=True).worksheets[0]
    rows, family, group = [], "", ""
    for values in sheet.iter_rows(values_only=True):
        cells = [clean(v) for v in values[:3]]
        if not any(cells):
            continue
        first = cells[0]
        if first.startswith("Table S2") or first.startswith("§") or first == "C3-C4 taxa":
            continue
        if first.startswith("TABLE S2 REFERENCES"):
            break
        if first in ("Eudicots", "Monocots"):
            continue
        if first.isupper() and not any(cells[1:]):
            family = first.split("/")[-1].capitalize()
            continue
        if first and not any(cells[1:]) and len(first.split()) == 1:
            group = first
            continue
        for pathway, cell in zip(["C3-C4", "C3", "C4"], cells):
            if not cell or "+" in cell or "(=" in cell or cell.startswith("("):
                continue
            name = re.sub(r"\s*\(\d+\)\s*$", "", cell)
            if name.startswith("Alloteropsis semialata"):
                continue  # populations, not taxa: curated.tsv carries them
            rows.append(rule(binomial(name), "species", LUNDGREN_FAMILY.get(group, family),
                             pathway, "lundgren2017",
                             lineage=group if pathway == "C3-C4" else "",
                             detail=f"Lundgren & Christin 2017 {group} comparison"))
    write_rules(rows, output)


# --- Schüssler et al. 2017 ----------------------------------------------------------------

def table_rows(root, table_id: str) -> list:
    table = next(t for t in root.iter("table-wrap") if t.get("id") == table_id)
    return [[clean("".join(c.itertext())) for c in tr] for tr in table.iter("tr")]


def import_schussler(jats: str, output: str):
    """Table 1 types by carbon isotope ratio, which cannot tell C3-C4 from C3; Table 2's CO2
    compensation points identify the C3-C4 species, so Table 2 wins where it speaks."""
    root = ET.parse(jats).getroot()
    gamma = {}
    for cells in table_rows(root, "T2"):
        match = re.match(r"([A-Z])\. (\S+), (C3[–-]C4|C3|C4)$", cells[0])
        if match:
            gamma[(match.group(1), match.group(2))] = PATHWAY_TEXT[match.group(3)]
    rows = []
    for cells in table_rows(root, "T1"):
        if len(cells) < 3 or cells[0].startswith("Species"):
            continue
        match = re.match(r"(C3[–-]C4|C3|C4)\b", cells[2])
        if not match:
            print(f"  skipped {cells[0]!r}: trait {cells[2]!r}", file=sys.stderr)
            continue
        name = binomial(cells[0])
        pathway = PATHWAY_TEXT[match.group(1)]
        detail = f"Schüssler 2017 Table 1 (d13C): {cells[2]}"
        genus, epithet = name.split()[:2]
        if (genus[0], epithet) in gamma:
            pathway = gamma.pop((genus[0], epithet))
            detail += f"; Table 2 (CO2 compensation point): {pathway}"
        rows.append(rule(name, "species", "Amaranthaceae", pathway, "schussler2017",
                         lineage="Salsola" if pathway == "C3-C4" else "",
                         detail=detail))
    if gamma:
        sys.exit(f"Error: Table 2 species not found in Table 1: {sorted(gamma)}")
    write_rules(rows, output)


# --- Crayn et al. 2015 --------------------------------------------------------------------

CRAYN_THRESHOLD = -20.0  # δ13C: more negative is C3, less negative CAM (Crayn et al. 2015)


def import_crayn(table: str, output: str):
    """Species-level C3/CAM for bromeliads from tissue δ13C, split at -20‰ as in the paper.
    A species measured on both sides of the threshold is 'variable'."""
    import openpyxl
    sheet = openpyxl.load_workbook(table, read_only=True, data_only=True).worksheets[0]
    genus, values = "", {}
    for row in list(sheet.iter_rows(values_only=True))[1:]:
        taxon, value = clean(row[0]), clean(row[4]).replace("−", "-")
        if not taxon:
            continue
        if not value:
            first = taxon.split()[0]
            if not first.endswith("oideae"):
                genus = first
            continue
        initial, rest = taxon.split(" ", 1)
        if initial != f"{genus[0]}.":
            sys.exit(f"Error: {taxon!r} does not abbreviate the current genus {genus!r}")
        name = binomial(f"{genus} {rest}")
        if name:
            values.setdefault(name, []).append(float(value))
    rows = []
    for name, measured in values.items():
        mean = sum(measured) / len(measured)
        sides = {v > CRAYN_THRESHOLD for v in measured}
        pathway = "variable" if len(sides) > 1 else ("CAM" if mean > CRAYN_THRESHOLD else "C3")
        rank = {"var.": "varietas", "subsp.": "subspecies"}.get(
            name.split()[2] if len(name.split()) > 2 else "", "species")
        rows.append(rule(name, rank, "Bromeliaceae", pathway, "crayn2015",
                         detail=f"d13C mean {mean:.1f} permil (n={len(measured)}); "
                                f"CAM above {CRAYN_THRESHOLD:.0f} (Crayn 2015)"))
    write_rules(rows, output)


# --- Frohlich et al. 2022 -----------------------------------------------------------------

def classify_d13c(values: list, c4_above: float, c3_below: float):
    """C4 / C3 from the mean δ13C; None between the cutoffs; 'variable' when specimens fall
    on both sides."""
    sides = {"C4" if v >= c4_above else "C3" if v <= c3_below else "?" for v in values}
    sides.discard("?")
    if len(sides) > 1:
        return "variable"
    mean = sum(values) / len(values)
    return "C4" if mean >= c4_above else "C3" if mean <= c3_below else None


def import_frohlich(table: str, output: str):
    """Euploca and Heliotropium s.s. δ13C (Table S1). C3 plants run -22 to -32 permil and C4
    -9 to -16 (the paper's ranges); values between are left out. δ13C cannot separate C2 from
    C3, so 'C3' here means C3-like, and known C3-C4 species come from Lundgren & Christin."""
    import openpyxl
    sheet = openpyxl.load_workbook(table, read_only=True, data_only=True).worksheets[0]
    section, values, alias = "", {}, {}
    for row in sheet.iter_rows(values_only=True):
        cells = [clean(c).replace("\xa0", " ") for c in row[:4]]
        if cells[3] in ("Euploca species", "Heliotropium sensu stricto species") \
                or cells[3].startswith("Unidentified") or cells[3].endswith("species") \
                and not cells[2]:
            section = cells[3]
            continue
        if section not in ("Euploca species", "Heliotropium sensu stricto species"):
            continue
        value = cells[2].rstrip("?")
        if not re.match(r"^-?\d+(\.\d+)?$", value):
            continue
        if section == "Euploca species":
            name = binomial(cells[0].replace("E. ", "Euploca ", 1))
            other = binomial(cells[3].replace("H. ", "Heliotropium ", 1)) if cells[3] else ""
        else:
            name, other = binomial(cells[3].replace("H. ", "Heliotropium ", 1)), ""
        if not name:
            continue
        values.setdefault(name, []).append(float(value))
        if other:
            alias.setdefault(name, set()).add(other)
    owners = {}
    for name, others in alias.items():
        for other in others:
            owners.setdefault(other, set()).add(name)
    rows = []
    for name, measured in values.items():
        pathway = classify_d13c(measured, -16.0, -22.0)
        if pathway is None:
            continue
        mean = sum(measured) / len(measured)
        detail = (f"d13C mean {mean:.1f} permil (n={len(measured)})"
                  + ("; C3-like, C2 not excluded" if pathway == "C3" else ""))
        # a Heliotropium name given for two Euploca species is ambiguous; use neither
        for taxon in [name] + sorted(a for a in alias.get(name, ()) if len(owners[a]) == 1):
            rows.append(rule(taxon, "species", "Heliotropiaceae", pathway, "frohlich2022",
                             lineage="Euploca" if pathway == "C4" else "", detail=detail))
    write_rules(rows, output)


# --- Bruhl & Wilson 2007 ------------------------------------------------------------------

BW_PATHWAY = {"C3": "C3", "C4": "C4", "C3–C4": "C3-C4", "C3-C4": "C3-C4"}


def import_bruhl(pdf: str, output: str):
    """Appendix 1, 'Published and inferred records of photosynthetic pathway type'. Records
    marked '+' (anomalous, discussed in their Appendix 2) and queried types ('C3?') are left
    out; a species with both C3 and C4 records is 'variable'."""
    from pypdf import PdfReader
    text = "\n".join(page.extract_text(extraction_mode="layout") for page in PdfReader(pdf).pages)
    body = text[text.index("Appendix 1.    Published and inferred"):]
    entry = re.compile(r"^\s{0,3}(?P<genus>[A-Z][a-z]+|[A-Z]\.)\s+(?P<ep>[a-z][a-z\-ﬁﬂ]+)"
                       r"(?P<rest>.*)$")
    token = re.compile(r"(?<![A-Za-z(])(C3[–-]C4\??|C3\??|C4\??)(?P<flag>/H11001)?"
                       r"(?=\s|$|[A-Z(/])")
    genus, records = "", {}
    for line in body.splitlines():
        match = entry.match(line)
        if not match:
            continue
        name = match.group("genus")
        if name.endswith("."):
            if not genus or genus[0] != name[0]:
                continue
            name = genus
        else:
            genus = name
        found = token.search(match.group("rest"))
        if not found or found.group("flag") or found.group(1).endswith("?"):
            continue
        epithet = match.group("ep").replace("ﬁ", "fi").replace("ﬂ", "fl")
        taxon = binomial(f"{name} {epithet}")
        if taxon:
            records.setdefault(taxon, set()).add(BW_PATHWAY[found.group(1)])
    rows = []
    for taxon, states in records.items():
        pathway = states.pop() if len(states) == 1 else "variable"
        rows.append(rule(taxon, "species", "Cyperaceae", pathway, "bruhl2007",
                         detail="Bruhl & Wilson 2007 Appendix 1"
                                + ("" if pathway != "variable" else ": C3 and C4 records")))
    write_rules(rows, output)


# --- Horn et al. 2014 ---------------------------------------------------------------------

def import_horn(pdf: str, output: str):
    """Table S3 δ13C for Euphorbia. Horn et al. bin C3-like vs CO2-concentrating (CCM) at
    -19, -20 and -21 permil; values inside that band are left out. In Euphorbia a CCM outside
    the C4 sect. Anisophyllum is CAM, so CCM is written as CAM, and curated.tsv corrects any
    Anisophyllum species to C4."""
    from pypdf import PdfReader
    text = "\n".join(page.extract_text(extraction_mode="layout") for page in PdfReader(pdf).pages)
    body = text[text.rindex("Table S3. Values of"):text.rindex("Table S4. Clade tip-diversity")]
    line_re = re.compile(r"^\s*(?P<genus>Euphorbia|E\.)\s+(?P<ep>[a-z][a-z\-]+)\s.*?"
                         r"(?P<value>-\d+\.\d+)[*#]?\s*$")
    values = {}
    for line in body.splitlines():
        match = line_re.match(line)
        if match:
            name = binomial(f"Euphorbia {match.group('ep')}")
            if name:
                values.setdefault(name, []).append(float(match.group("value")))
    rows = []
    for name, measured in values.items():
        pathway = classify_d13c(measured, -19.0, -21.0)
        if pathway is None:
            continue
        pathway = {"C4": "CAM"}.get(pathway, pathway)
        mean = sum(measured) / len(measured)
        rows.append(rule(name, "species", "Euphorbiaceae", pathway, "horn2014",
                         detail=f"d13C mean {mean:.1f} permil (n={len(measured)}); "
                                + ("CCM, read as CAM" if pathway == "CAM" else "C3-like")))
    write_rules(rows, output)


def main():
    parser = argparse.ArgumentParser(description="Import raw pathway sources into rule tables")
    sub = parser.add_subparsers(dest="source", required=True)
    p = sub.add_parser("osborne2014")
    p.add_argument("--genera", required=True)
    p.add_argument("--panicum", required=True)
    p.add_argument("--output", required=True)
    for name, flag in (("gilman2023", "--table"), ("lundgren2017", "--table"),
                       ("schussler2017", "--jats"), ("crayn2015", "--table"),
                       ("frohlich2022", "--table"), ("bruhl2007", "--pdf"), ("horn2014", "--pdf")):
        p = sub.add_parser(name)
        p.add_argument(flag, required=True)
        p.add_argument("--output", required=True)
    args = parser.parse_args()
    if args.source == "osborne2014":
        import_osborne(args.genera, args.panicum, args.output)
    elif args.source == "gilman2023":
        import_gilman(args.table, args.output)
    elif args.source == "lundgren2017":
        import_lundgren(args.table, args.output)
    elif args.source == "crayn2015":
        import_crayn(args.table, args.output)
    elif args.source == "frohlich2022":
        import_frohlich(args.table, args.output)
    elif args.source == "bruhl2007":
        import_bruhl(args.pdf, args.output)
    elif args.source == "horn2014":
        import_horn(args.pdf, args.output)
    else:
        import_schussler(args.jats, args.output)


if __name__ == "__main__":
    main()
