"""
Shared test helper: write a synthetic NCBI new_taxdump.tar.gz.

Kept out of conftest.py so the module name stays unique when both test suites run in one
pytest session (`pytest` from the repo root).
"""

import io
import tarfile


def dmp(rows):
    return "".join("\t|\t".join(row) + "\t|\n" for row in rows).encode()


def write_taxdump(path, nodes, names, merged=(), deleted=()):
    """nodes: [(taxid, parent, rank)], the root being its own parent. names: {taxid: name}
    for scientific names, or [(taxid, name, name_class)] for any classes."""
    parent = {t: p for t, p, _ in nodes}

    def lineage(taxid):
        out = []
        while parent[taxid] != taxid:
            taxid = parent[taxid]
            out.append(taxid)
        return " ".join(reversed(out)) + " "

    if isinstance(names, dict):
        names = [(t, n, "scientific name") for t, n in names.items()]
    members = {
        "nodes.dmp": dmp([(t, p, r) for t, p, r in nodes]),
        "names.dmp": dmp([(t, n, "", c) for t, n, c in names]),
        "taxidlineage.dmp": dmp([(t, lineage(t)) for t, _, _ in nodes]),
        "merged.dmp": dmp(list(merged)),
        "delnodes.dmp": dmp([(t,) for t in deleted]),
    }
    with tarfile.open(path, "w:gz") as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
