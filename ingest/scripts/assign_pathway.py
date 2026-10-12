#!/usr/bin/env python3
"""
Photosynthetic pathway (C3 / C4 / C3-C4 / CAM) for every tree tip, from the vendored rule
tables in defaults/pathway/ and the snapshot's NCBI taxdump.

Rules name a taxon at whatever rank a source speaks to (a C4 tribe, a mixed genus, a C3-C4
species, an accession). Each rule resolves to one NCBI taxid inside Viridiplantae: by
scientific name, then equivalent name, then synonym; its NCBI rank must equal the rule's rank
and, when given, its family must be an ancestor. Synonyms above species rank only resolve in
curated.tsv (NCBI's "Kali" is the whole of Salsola, "Chamaesyce" a subgenus wider than the C4
section). Tables that disagree at one taxid fail the run unless curated.tsv settles it.

Each candidate is labelled by walking its NCBI lineage upward (own taxon first); the first
taxon with a rule wins. 'mixed' or 'variable' stops the walk with a missing label, as does a
candidate whose own taxon is an ancestor of some non-C3 rule (too coarse to place). An
accession rule applies before the walk. Deleted taxids fall back to the organism name, then
its binomial. A tip's label is the consensus of its members (representative_id groups) that
have one; members that disagree leave the tip missing.

The root rule (Viridiplantae -> C3, basis 'default') makes C3 the inferred state outside every
listed C4/CAM lineage; pathway_basis says how each label was reached.

Usage:
    python assign_pathway.py --taxdump data/taxonomy/new_taxdump.tar.gz \
        --rules-dir defaults/pathway \
        --marker-metadata results/processed/marker-metadata.tsv \
        --candidates results/processed/rbcl-metadata.tsv \
        --output results/traits/pathway.tsv \
        --rules-report results/reports/pathway-rules.tsv \
        --unresolved-report results/reports/pathway-unresolved.tsv \
        --summary results/reports/pathway-summary.json
"""

import argparse
import csv
import json
import os
import re
import sys
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

from build_taxonomy import dmp_rows

ROOT = "33090"  # Viridiplantae
STATES = ["C3", "C4", "C3-C4", "CAM"]
STOP_STATES = {"mixed", "variable"}
RULE_STATES = set(STATES) | STOP_STATES
# curated.tsv only: 'absent' acknowledges a source row with no NCBI taxon; 'suspect' (accession
# rules only) withholds a tip's label when its sequence is likely misidentified, contaminated or
# corrupted, and vetoes the whole tip
CURATED_STATES = RULE_STATES | {"absent", "suspect"}
RULE_COLUMNS = ["taxon", "rank", "family", "pathway", "lineage", "source", "detail"]
SOURCE_COLUMNS = ["key", "table", "citation", "doi", "url", "licence", "retrieved", "note"]
OUTPUT_COLUMNS = ["candidate_id", "pathway", "pathway_basis", "pathway_taxon", "pathway_lineage",
                  "pathway_source", "pathway_detail"]
RULES_REPORT_COLUMNS = ["table", "taxon", "rank", "family", "pathway", "source", "status",
                        "taxid", "ncbi_name", "n_tips", "note"]
UNRESOLVED_COLUMNS = ["candidate_id", "organism", "species", "genus", "family", "cause",
                      "detail"]
CURATED = "curated.tsv"
NAME_CLASSES = ["scientific name", "equivalent name", "synonym"]
FAMILY_NAME_CLASSES = NAME_CLASSES + ["includes"]
LINEAGE_STATES = {"C4", "C3-C4"}
SPECIES_RANKS = {"species", "subspecies", "varietas", "forma"}
BAD_CHARS = re.compile(r'[\t\n\r"]')
NOT_EPITHETS = {"sp.", "cf.", "aff.", "x", "×", "spp.", "nr."}


def read_tsv(path) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def write_tsv(path, rows: list, columns: list):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(c, "")) for c in columns) + "\n")
    os.replace(tmp, path)


def normalize(name: str) -> str:
    """Matching key: no diacritics, single spaces, subsp./x spelled one way, casefolded."""
    text = unicodedata.normalize("NFKD", name)
    text = "".join(c for c in text if not unicodedata.combining(c))
    text = text.replace("×", "x")
    text = " ".join(text.split())
    text = re.sub(r"\bssp\.", "subsp.", text)
    return text.casefold()


# --- taxonomy ------------------------------------------------------------------------------

class Taxonomy:
    """The Viridiplantae part of a taxdump: parents, ranks, names, merged and deleted ids."""

    def __init__(self, parent: dict, rank: dict, name: dict, index: dict, merged: dict,
                 deleted: set):
        self.parent, self.rank, self.name = parent, rank, name
        self.index, self.merged, self.deleted = index, merged, deleted
        self._lineages = {}

    @classmethod
    def from_taxdump(cls, archive: str) -> "Taxonomy":
        plants = set()
        for taxid, lineage in dmp_rows(archive, "taxidlineage.dmp"):
            if taxid == ROOT or f" {ROOT} " in f" {lineage.strip()} ":
                plants.add(taxid)
        parent, rank = {}, {}
        for row in dmp_rows(archive, "nodes.dmp"):
            if row[0] in plants:
                parent[row[0]] = row[1]
                rank[row[0]] = row[2]
        name, index = {}, defaultdict(list)
        for row in dmp_rows(archive, "names.dmp"):
            if row[0] in plants and row[3] in FAMILY_NAME_CLASSES:
                index[normalize(row[1])].append((row[0], row[3]))
                if row[3] == "scientific name":
                    name[row[0]] = row[1]
        merged = {old: new for old, new in dmp_rows(archive, "merged.dmp")}
        deleted = {row[0] for row in dmp_rows(archive, "delnodes.dmp")}
        return cls(parent, rank, name, dict(index), merged, deleted)

    def resolve_id(self, taxid: str) -> str:
        taxid = self.merged.get(taxid, taxid)
        return taxid if taxid in self.parent else ""

    def lineage(self, taxid: str) -> list:
        """[taxid, parent, ..., Viridiplantae]."""
        if taxid not in self._lineages:
            out, node = [], taxid
            while node in self.parent:
                out.append(node)
                if node == ROOT:
                    break
                node = self.parent[node]
            self._lineages[taxid] = out
        return self._lineages[taxid]

    def at_or_below_species(self, taxid: str) -> bool:
        return any(self.rank.get(t) == "species" for t in self.lineage(taxid))

    def lookup(self, text: str, classes: list, rank: str = None) -> list:
        """[(taxid, class)] for every plant name of an allowed class (optionally one rank)."""
        hits = self.index.get(normalize(text), [])
        return sorted({(taxid, c) for taxid, c in hits
                       if c in classes and (rank is None or self.rank.get(taxid) == rank)})


def best_class(hits: list, classes: list) -> list:
    """The hits of the most preferred name class present."""
    for cls in classes:
        found = [(t, c) for t, c in hits if c == cls]
        if found:
            return found
    return []


def basis_for(lineage: list, index: int, rank: dict) -> str:
    """How specific a match at lineage[index] is, by position, not by rank name."""
    if lineage[index] == ROOT:
        return "default"
    species = next((i for i, t in enumerate(lineage) if rank.get(t) == "species"), None)
    genus = next((i for i, t in enumerate(lineage) if rank.get(t) == "genus"), None)
    if species is not None and index <= species:
        return "species"
    if genus is not None and index <= genus:
        return "genus"
    return "lineage"


# --- rule tables ---------------------------------------------------------------------------

def load_tables(rules_dir: Path, errors: list):
    """Sources (ordered) and rules: [(table, row)], derived tables first, curated last."""
    sources = read_tsv(rules_dir / "sources.tsv")
    missing = [c for c in SOURCE_COLUMNS if sources and c not in sources[0]]
    if missing:
        errors.append(f"sources.tsv lacks columns {missing}")
        return [], []
    keys = [row["key"] for row in sources]
    for key, n in Counter(keys).items():
        if n > 1:
            errors.append(f"sources.tsv: key {key!r} listed {n} times")
    tables = [row["table"] for row in sources if row["table"]] + [CURATED]
    rules = []
    for table in tables:
        path = rules_dir / "rules" / table
        if not path.exists():
            errors.append(f"rule table {path} not found")
            continue
        rows = read_tsv(path)
        if rows and list(rows[0].keys()) != RULE_COLUMNS:
            errors.append(f"{table}: columns {list(rows[0].keys())} != {RULE_COLUMNS}")
            continue
        seen = Counter()
        for line, row in enumerate(rows, start=2):
            row = {c: (row.get(c) or "").strip() for c in RULE_COLUMNS}
            where = f"{table}:{line}"
            allowed = CURATED_STATES if table == CURATED else RULE_STATES
            if row["pathway"] not in allowed:
                errors.append(f"{where}: pathway {row['pathway']!r} not in {sorted(allowed)}")
            if not row["taxon"] or not row["rank"]:
                errors.append(f"{where}: taxon and rank are required")
            if row["rank"] == "accession" and table != CURATED:
                errors.append(f"{where}: accession rules belong in {CURATED}")
            if row["pathway"] == "suspect" and row["rank"] != "accession":
                errors.append(f"{where}: 'suspect' applies to accessions only")
            for key in filter(None, row["source"].split(";")):
                if key.strip() not in keys:
                    errors.append(f"{where}: source {key.strip()!r} not in sources.tsv")
            if not row["source"]:
                errors.append(f"{where}: source is required")
            if any(BAD_CHARS.search(v) for v in row.values()):
                errors.append(f"{where}: tab, newline or double quote in a value")
            seen[(normalize(row["taxon"]), row["rank"], normalize(row["family"]))] += 1
            rules.append((table, row))
        for key, n in seen.items():
            if n > 1:
                errors.append(f"{table}: {key[0]!r} ({key[1]}) listed {n} times")
    return sources, rules


def resolve_rule(row: dict, curated: bool, tax: Taxonomy, accessions: set):
    """(taxid, status, note). taxid is '' unless status == 'ok'."""
    if row["rank"] == "accession":
        if row["taxon"] in accessions:
            return row["taxon"], "ok", ""
        return "", "unresolved", "accession not among the candidates"
    hits = tax.lookup(row["taxon"], NAME_CLASSES)
    if not hits:
        return "", "unresolved", "name not in NCBI Viridiplantae"
    ranked = [(t, c) for t, c in hits if tax.rank.get(t) == row["rank"]]
    if not ranked:
        found = sorted({tax.rank.get(t, '?') for t, _ in hits})
        return "", "rank_mismatch", f"NCBI rank {','.join(found)}"
    if row["family"]:
        families = {t for t, _ in best_class(
            tax.lookup(row["family"], FAMILY_NAME_CLASSES, rank="family"), FAMILY_NAME_CLASSES)}
        if not families:
            return "", "family_unresolved", f"family {row['family']!r} not an NCBI family"
        guarded = [(t, c) for t, c in ranked if families & set(tax.lineage(t))]
        if not guarded:
            return "", "family_mismatch", "not inside " + ",".join(
                tax.name.get(f, f) for f in sorted(families))
        ranked = guarded
    ranked = best_class(ranked, NAME_CLASSES)
    if len(ranked) > 1:
        return "", "ambiguous", "taxids " + ",".join(t for t, _ in ranked)
    taxid, cls = ranked[0]
    if cls == "synonym" and not curated and not tax.at_or_below_species(taxid):
        return "", "synonym_held", f"synonym of {tax.name.get(taxid, taxid)} ({taxid})"
    return taxid, "ok", "" if cls == "scientific name" else f"{cls} of {tax.name.get(taxid)}"


def merge_rules(entries: list, source_order: list) -> dict:
    """One effective rule per taxid from [(table, row)], curated winning outright."""
    curated = [row for table, row in entries if table == CURATED]
    derived = [row for table, row in entries if table != CURATED]
    states = {row["pathway"] for row in derived}
    if curated:
        rule = dict(curated[0])
        agree = [row for row in derived if row["pathway"] == rule["pathway"]]
    elif len(states) == 1:
        rule = dict(derived[0])
        agree = derived
    else:
        return {}
    keys = [k.strip() for row in ([rule] + agree) for k in row["source"].split(";") if k.strip()]
    rule["source"] = ";".join(dict.fromkeys(keys))
    order = {key: i for i, key in enumerate(source_order)}
    lineages = sorted((order.get(r["source"].split(";")[0], 99), r["lineage"])
                      for r in agree if r["lineage"])
    if not rule["lineage"] and lineages:
        rule["lineage"] = lineages[0][1]
    details = [r["detail"] for r in ([rule] + agree) if r["detail"]]
    rule["detail"] = "; ".join(dict.fromkeys(details))
    return rule


def build_rules(rules: list, sources: list, tax: Taxonomy, accessions: set, errors: list):
    """Resolve every rule; return ({taxid: rule}, report rows)."""
    report, by_taxid = [], defaultdict(list)
    for table, row in rules:
        if row["pathway"] == "absent":
            continue
        taxid, status, note = resolve_rule(row, table == CURATED, tax, accessions)
        entry = {"table": table, **row, "status": status, "taxid": taxid,
                 "ncbi_name": tax.name.get(taxid, ""), "note": note, "n_tips": 0}
        report.append(entry)
        if status == "ok":
            by_taxid[taxid].append((table, row))
        elif table == CURATED:
            errors.append(f"{CURATED}: {row['taxon']} ({row['rank']}) is {status}: {note}")

    source_order = [s["key"] for s in sources]
    effective = {}
    for taxid, entries in by_taxid.items():
        if len([1 for table, _ in entries if table == CURATED]) > 1:
            errors.append(f"{CURATED}: several rules resolve to {tax.name.get(taxid)} ({taxid})")
            continue
        rule = merge_rules(entries, source_order)
        if not rule:
            listing = "; ".join(f"{t}: {r['taxon']} = {r['pathway']}" for t, r in entries)
            errors.append(f"conflict at {tax.name.get(taxid)} ({taxid}): {listing}")
            continue
        effective[taxid] = rule
        if any(table == CURATED for table, _ in entries):
            for entry in report:
                if entry["taxid"] == taxid and entry["table"] != CURATED \
                        and entry["pathway"] != rule["pathway"]:
                    entry["status"] = "overridden"

    # unresolved non-C3 derived rows must sit under a 'mixed' rule or be acknowledged absent
    absent = {(normalize(row["taxon"]), row["rank"]): row for table, row in rules
              if table == CURATED and row["pathway"] == "absent"}
    used_absent = set()
    for entry in report:
        if entry["table"] == CURATED or entry["status"] in ("ok", "overridden"):
            continue
        key = (normalize(entry["taxon"]), entry["rank"])
        if key in absent:
            entry["status"] = "absent"
            used_absent.add(key)
            continue
        # an unresolved species-level row strands no tips (none carry that name); an
        # unresolved non-C3 genus or wider rule would drop its NCBI-named tips to the default
        if entry["pathway"] == "C3" or entry["rank"] in SPECIES_RANKS:
            continue
        guard = first_rule_above_family(entry["family"], tax, effective)
        if guard and guard["pathway"] == "mixed":
            continue
        errors.append(f"{entry['table']}: {entry['taxon']} ({entry['rank']}, {entry['pathway']}) "
                      f"is {entry['status']} ({entry['note']}); its tips would fall to "
                      f"{guard['pathway'] if guard else 'nothing'}. Fix the name in {CURATED} or "
                      f"acknowledge it there as 'absent'")
    for key, row in absent.items():
        if key not in used_absent:
            report.append({"table": CURATED, **row, "status": "stale",
                           "note": "matches no unresolved row", "n_tips": 0})

    # a non-C3 rule below genus rank: unlisted species of that genus must not fall silently to
    # the root default, so the genus's own walk has to meet an explicit rule first
    for taxid, rule in effective.items():
        if rule["pathway"] == "C3" or rule["rank"] == "accession":
            continue
        lineage = tax.lineage(taxid)
        genus = next((i for i, t in enumerate(lineage) if tax.rank.get(t) == "genus"), None)
        if genus is None or genus == 0:
            continue
        guard = next((t for t in lineage[genus:] if t in effective), None)
        if guard == ROOT:
            errors.append(f"{rule['taxon']} ({rule['pathway']}): its genus "
                          f"{tax.name.get(lineage[genus])} reaches only the root default; add a "
                          f"genus (or wider) rule to {CURATED}")
    return effective, report


def first_rule_above_family(family: str, tax: Taxonomy, effective: dict):
    if not family:
        return None
    for taxid, _ in best_class(tax.lookup(family, FAMILY_NAME_CLASSES, rank="family"),
                               FAMILY_NAME_CLASSES):
        for node in tax.lineage(taxid):
            if node in effective:
                return effective[node]
    return None


# --- labelling -----------------------------------------------------------------------------

def missing(detail: str, cause: str) -> dict:
    return {"pathway": "", "pathway_basis": "unresolved", "pathway_taxon": "",
            "pathway_lineage": "", "pathway_source": "", "pathway_detail": detail,
            "cause": cause}


def label_taxid(taxid: str, tax: Taxonomy, effective: dict, coarse: set) -> dict:
    lineage = tax.lineage(taxid)
    for i, node in enumerate(lineage):
        rule = effective.get(node)
        if rule is None:
            if i == 0 and node in coarse:
                return missing(f"{tax.name.get(node)} ({tax.rank.get(node)}) is too coarse: it "
                               f"contains non-C3 rules", "coarse taxon")
            continue
        if rule["pathway"] in STOP_STATES:
            why = rule["detail"] or "no rule for this taxon"
            return {**missing(f"{rule['pathway']} {tax.rank.get(node)} {tax.name.get(node)}: "
                              f"{why}", rule["pathway"]),
                    "pathway_taxon": tax.name.get(node, ""), "rule": node}
        label = {"pathway": rule["pathway"], "pathway_basis": basis_for(lineage, i, tax.rank),
                 "pathway_taxon": tax.name.get(node, ""), "pathway_lineage": "",
                 "pathway_source": rule["source"], "pathway_detail": rule["detail"],
                 "cause": "", "rule": node}
        if rule["pathway"] in LINEAGE_STATES:
            label["pathway_lineage"] = next(
                (effective[t]["lineage"] for t in lineage[i:]
                 if t in effective and effective[t]["lineage"]), "")
        return label
    return missing("no rule in lineage", "no rule")


def name_fallback(organism: str, tax: Taxonomy) -> str:
    """Taxid for a deleted taxid's organism: the exact name, then its binomial; never genus."""
    words = organism.split()
    candidates = [organism]
    if len(words) > 2 and words[1].casefold() not in NOT_EPITHETS:
        candidates.append(" ".join(words[:2]))
    for text in candidates:
        hits = {t for t, _ in best_class(tax.lookup(text, NAME_CLASSES), NAME_CLASSES)}
        if len(hits) == 1:
            taxid = hits.pop()
            if tax.at_or_below_species(taxid):
                return taxid
    return ""


def label_member(row: dict, tax: Taxonomy, effective: dict, coarse: set) -> dict:
    accession_rule = effective.get(row["accession"])
    if accession_rule and accession_rule["pathway"] in STOP_STATES | {"suspect"}:
        cause = accession_rule["pathway"]
        return {**missing(f"{cause} accession {row['accession']}: {accession_rule['detail']}",
                          cause), "pathway_taxon": row["accession"], "rule": row["accession"]}
    if accession_rule:
        return {"pathway": accession_rule["pathway"], "pathway_basis": "accession",
                "pathway_taxon": row["accession"],
                "pathway_lineage": accession_rule["lineage"],
                "pathway_source": accession_rule["source"],
                "pathway_detail": accession_rule["detail"], "cause": "",
                "rule": row["accession"]}
    taxid = tax.resolve_id(row.get("taxid_resolved") or row.get("taxid") or "")
    if not taxid:
        taxid = name_fallback(row.get("organism", ""), tax)
        if not taxid:
            return missing(f"taxid {row.get('taxid')} not in this taxdump; organism "
                           f"{row.get('organism')!r} unresolved", "deleted taxid")
    return label_taxid(taxid, tax, effective, coarse)


def consensus(members: list) -> dict:
    """Tip label from labelled members; the representative's label when it has one. A suspect
    member vetoes the tip: the sequence is shared, so its doubt applies to every member."""
    suspect = [m for m in members if m["cause"] == "suspect"]
    if suspect:
        return suspect[0]
    labelled = [m for m in members if m["pathway"]]
    if not labelled:
        return members[0]
    states = Counter(m["pathway"] for m in labelled)
    if len(states) > 1:
        listing = ", ".join(f"{s} x{n}" for s, n in sorted(states.items()))
        return missing(f"members disagree: {listing}", "members disagree")
    return labelled[0]


# --- main ----------------------------------------------------------------------------------

def assign(taxdump, rules_dir, marker_metadata, candidates_path, output, rules_report,
           unresolved_report, summary_path, tax: Taxonomy = None):
    errors = []
    sources, rules = load_tables(Path(rules_dir), errors)
    if errors:
        sys.exit("Error: invalid rule tables:\n  " + "\n  ".join(errors))

    tips = read_tsv(marker_metadata)
    tip_ids = [row["candidate_id"] for row in tips]
    members = defaultdict(list)
    accessions = set()
    for row in read_tsv(candidates_path):
        accessions.add(row["accession"])
        if row.get("representative_id"):
            members[row["representative_id"]].append(row)
    absent_tips = [t for t in tip_ids if t not in members]
    if absent_tips:
        sys.exit(f"Error: {len(absent_tips)} tips have no members in {candidates_path}, "
                 f"e.g. {absent_tips[:3]}")

    tax = tax or Taxonomy.from_taxdump(taxdump)
    effective, report = build_rules(rules, sources, tax, accessions, errors)
    if errors:
        sys.exit(f"Error: {len(errors)} rule problems:\n  " + "\n  ".join(errors))

    coarse = set()
    for taxid, rule in effective.items():
        if rule["pathway"] != "C3" and rule["rank"] != "accession":
            coarse.update(tax.lineage(taxid)[1:])

    labels, rule_tips = [], Counter()
    for tip in tips:
        group = sorted(members[tip["candidate_id"]],
                       key=lambda r: (r["candidate_id"] != tip["candidate_id"],
                                      r["candidate_id"]))
        label = consensus([label_member(m, tax, effective, coarse) for m in group])
        if label.get("rule"):
            rule_tips[label["rule"]] += 1
        labels.append({**tip, **label, "n_members": len(group)})
    for entry in report:
        if entry["status"] == "ok":
            entry["n_tips"] = rule_tips.get(entry["taxid"], 0)

    write_tsv(output, labels, OUTPUT_COLUMNS)
    write_tsv(rules_report, report, RULES_REPORT_COLUMNS)
    unresolved = sorted((row for row in labels if not row["pathway"]),
                        key=lambda r: (r["family"], r["genus"], r["species"], r["candidate_id"]))
    write_tsv(unresolved_report, [{**row, "detail": row["pathway_detail"]} for row in unresolved],
              UNRESOLVED_COLUMNS)

    watched = sorted({row["family"] for row in labels
                      if row["pathway"] not in ("C3",) or row["pathway_basis"] != "default"})
    by_family = defaultdict(Counter)
    for row in labels:
        if row["family"] in watched:
            by_family[row["family"]][row["pathway"] or "missing"] += 1
    summary = {
        "n_tips": len(labels),
        "pathway": dict(Counter(row["pathway"] or "missing" for row in labels).most_common()),
        "basis": dict(Counter(row["pathway_basis"] for row in labels).most_common()),
        "pathway_by_basis": {
            basis: dict(Counter(r["pathway"] or "missing" for r in labels
                                if r["pathway_basis"] == basis).most_common())
            for basis in sorted({r["pathway_basis"] for r in labels})},
        "unresolved_by_cause": dict(Counter(r["cause"] for r in unresolved).most_common()),
        "lineages": dict(Counter(r["pathway_lineage"] for r in labels
                                 if r["pathway_lineage"]).most_common()),
        "families": {f: dict(by_family[f].most_common()) for f in sorted(by_family)},
        "rules": {table: dict(Counter(e["status"] for e in report
                                      if e["table"] == table).most_common())
                  for table in dict.fromkeys(e["table"] for e in report)},
    }
    Path(summary_path).parent.mkdir(parents=True, exist_ok=True)
    tmp = f"{summary_path}.tmp"
    Path(tmp).write_text(json.dumps(summary, indent=2) + "\n")
    os.replace(tmp, summary_path)
    print(f"Labelled {len(labels):,} tips: {summary['pathway']}; basis {summary['basis']}",
          file=sys.stderr)
    return labels, report, summary


def main():
    parser = argparse.ArgumentParser(description="Assign photosynthetic pathway to tree tips")
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--rules-dir", required=True)
    parser.add_argument("--marker-metadata", required=True,
                        help="core marker metadata (one row per tip, sidecar order)")
    parser.add_argument("--candidates", required=True,
                        help="rbcl-metadata.tsv: every candidate with representative_id")
    parser.add_argument("--output", required=True)
    parser.add_argument("--rules-report", required=True)
    parser.add_argument("--unresolved-report", required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()
    assign(args.taxdump, args.rules_dir, args.marker_metadata, args.candidates, args.output,
           args.rules_report, args.unresolved_report, args.summary)


if __name__ == "__main__":
    main()
