#!/usr/bin/env python3
"""
Ranked taxonomy and analysis clades for every taxid in the corpus, from NCBI's taxdump.

Two subcommands:

  download  fetch new_taxdump.tar.gz, verify it against NCBI's published md5, and record
            the retrieval date. The archive is kept so the taxonomy is reproducible
            offline (lineages change between taxdump releases).

  annotate  resolve merged taxids, then report species/genus/family/order/class/phylum/
            kingdom and a coarse clade label for each taxid. Clades are assigned by taxid
            membership in the full lineage (taxidlineage.dmp), not by rank, because some
            groups are unranked (Acrogymnospermae has no rank, so rankedlineage.dmp cannot
            see it). Each configured clade taxid is asserted to carry its expected name, so
            a mistyped taxid fails loudly instead of silently mislabelling.

Usage:
    python build_taxonomy.py download --outdir data/taxonomy
    python build_taxonomy.py annotate --taxdump data/taxonomy/new_taxdump.tar.gz \
        --taxid-tables results/extract/candidates.tsv data/metadata/record-manifest.tsv \
        --clades-json '[{"taxid": 3398, "name": "Magnoliopsida", "label": "angiosperms"}]' \
        --output results/taxonomy/taxonomy.tsv
"""

import argparse
import csv
import hashlib
import json
import os
import sys
import tarfile
from datetime import datetime, timezone
from pathlib import Path

import requests

TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz"
RANKS = ["species", "genus", "family", "order", "class", "phylum", "kingdom"]
OUTPUT_COLUMNS = ["taxid", "taxid_resolved", "taxid_status", "scientific_name", "rank",
                  "species_taxid"] + RANKS + ["clade"]


def download(outdir: str):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    archive = out / "new_taxdump.tar.gz"
    md5_text = requests.get(TAXDUMP_URL + ".md5", timeout=60).text
    expected = md5_text.split()[0]
    digest = hashlib.md5()
    tmp = archive.with_name(archive.name + ".tmp")
    with requests.get(TAXDUMP_URL, stream=True, timeout=(30, 300)) as response:
        response.raise_for_status()
        with open(tmp, "wb") as handle:
            for block in response.iter_content(1 << 20):
                handle.write(block)
                digest.update(block)
    if digest.hexdigest() != expected:
        tmp.unlink()
        sys.exit(f"Error: taxdump md5 {digest.hexdigest()} != published {expected}")
    os.replace(tmp, archive)
    info = {
        "url": TAXDUMP_URL,
        "md5": expected,
        "bytes": archive.stat().st_size,
        "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    (out / "taxdump.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"Downloaded {archive} ({info['bytes']:,} bytes, md5 verified)", file=sys.stderr)


def dmp_rows(archive: str, member: str):
    """Yield the fields of each row of a .dmp member ('\\t|\\t' separated)."""
    with tarfile.open(archive, "r:gz") as tar:
        handle = tar.extractfile(member)
        if handle is None:
            sys.exit(f"Error: {member} not found in {archive}")
        for raw in handle:
            line = raw.decode("utf-8").rstrip("\n")
            if line.endswith("\t|"):
                line = line[:-2]
            yield line.split("\t|\t")


def read_taxids(tables: list) -> list:
    taxids = set()
    for path in tables:
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
                value = (row.get("taxid") or "").strip()
                if value.isdigit():
                    taxids.add(value)
    return sorted(taxids, key=int)


def assign_clade(lineage_set: set, clades: list) -> str:
    for clade in clades:
        if str(clade["taxid"]) in lineage_set:
            return clade["label"]
    return "unassigned"


def annotate(taxdump: str, tables: list, clades: list, output: str):
    taxids = read_taxids(tables)
    print(f"Annotating {len(taxids):,} taxids", file=sys.stderr)

    merged = {old: new for old, new in dmp_rows(taxdump, "merged.dmp")}
    deleted = {row[0] for row in dmp_rows(taxdump, "delnodes.dmp")}
    resolved = {}
    for taxid in taxids:
        if taxid in merged:
            resolved[taxid] = (merged[taxid], "merged")
        elif taxid in deleted:
            resolved[taxid] = ("", "deleted")
        else:
            resolved[taxid] = (taxid, "ok")

    wanted = {r for r, _ in resolved.values() if r}
    lineages = {}
    for taxid, lineage in dmp_rows(taxdump, "taxidlineage.dmp"):
        if taxid in wanted:
            lineages[taxid] = lineage.split()
    needed = set(wanted) | {str(c["taxid"]) for c in clades}
    for lineage in lineages.values():
        needed.update(lineage)

    ranks = {}
    for row in dmp_rows(taxdump, "nodes.dmp"):
        if row[0] in needed:
            ranks[row[0]] = row[2]
    names = {}
    for row in dmp_rows(taxdump, "names.dmp"):
        if row[0] in needed and row[3] == "scientific name":
            names[row[0]] = row[1]

    for clade in clades:
        actual = names.get(str(clade["taxid"]))
        if actual != clade["name"]:
            sys.exit(f"Error: clade taxid {clade['taxid']} is {actual!r} in this taxdump, "
                     f"expected {clade['name']!r}")

    rows = []
    for taxid in taxids:
        current, status = resolved[taxid]
        row = {column: "" for column in OUTPUT_COLUMNS}
        row.update({"taxid": taxid, "taxid_resolved": current})
        if not current or current not in ranks:
            row["taxid_status"] = status if status == "deleted" else "not_found"
            row["clade"] = "unassigned"
            rows.append(row)
            continue
        lineage = lineages.get(current, []) + [current]
        row["taxid_status"] = status
        row["scientific_name"] = names.get(current, "")
        row["rank"] = ranks.get(current, "")
        for ancestor in lineage:
            rank = ranks.get(ancestor, "")
            if rank in RANKS:
                row[rank] = names.get(ancestor, "")
                if rank == "species":
                    row["species_taxid"] = ancestor
        row["clade"] = assign_clade(set(lineage), clades)
        rows.append(row)

    Path(output).parent.mkdir(parents=True, exist_ok=True)
    tmp = f"{output}.tmp"
    with open(tmp, "w") as handle:
        handle.write("\t".join(OUTPUT_COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[c]) for c in OUTPUT_COLUMNS) + "\n")
    os.replace(tmp, output)
    statuses = {}
    for row in rows:
        statuses[row["taxid_status"]] = statuses.get(row["taxid_status"], 0) + 1
    print(f"Wrote {len(rows):,} taxa; status {statuses}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p_download = sub.add_parser("download")
    p_download.add_argument("--outdir", required=True)
    p_annotate = sub.add_parser("annotate")
    p_annotate.add_argument("--taxdump", required=True)
    p_annotate.add_argument("--taxid-tables", nargs="+", required=True,
                            help="TSVs with a 'taxid' column")
    p_annotate.add_argument("--clades-json", required=True,
                            help="Ordered list of {taxid, name, label}; first match wins")
    p_annotate.add_argument("--output", required=True)
    args = parser.parse_args()

    if args.command == "download":
        download(args.outdir)
    else:
        annotate(args.taxdump, args.taxid_tables, json.loads(args.clades_json), args.output)


if __name__ == "__main__":
    main()
