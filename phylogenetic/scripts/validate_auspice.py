#!/usr/bin/env python3
"""Validate the final rbcL nt-full Auspice JSON before anything downstream reads it.

Checks (any failure means no --ok file):

Format
  1. root_sequence.nuc is a multiple of 3; genome_annotations holds `nuc` and the CDS
     <gene> spanning 1..L on the + strand (Auspice silently drops a CDS whose span is not
     a multiple of 3).
  2. Node names are unique, the root is named, and every node has a numeric div.
  3. Every nuc mutation token matches [ACGT-]<pos>[ACGT-].
Reconstruction round-trip
  4. Every node is rebuilt from root_sequence.nuc plus cumulative branch mutations, and
     each token's ref base must equal the parent's base.
  5. Internal nodes must equal TreeTime's ancestral_sequences.fasta byte for byte.
  6. Tips must equal their row of the ASR input alignment at every position where the row
     is not N or another ambiguity code, gaps included. N marks a partial end (or an
     ambiguous base): there the tip carries its parent's reconstructed base instead.
Downstream usability
  7. Each internal node, as the parent of its branches, is scored the way the
     substitutions pipeline does (parent_orf_and_map): only all-ACGT codons count, one
     terminal stop is stripped, any internal stop makes the node unscoreable. Fails above
     --max-unscoreable-frac, or if the root has a codon that is partly gap. Also reported:
     partly-gapped codons at internal nodes, and the scoreable fraction of terminal codons
     per clade (the cost of --keep-overhangs on near-complete sequences).
  8. Raw and gzipped size, with the Nextstrain CLI's own compressor settings
     (zlib.compressobj(wbits=16+MAX_WBITS, memLevel=9)).
Reconstructed traits (--traits with --tip-metadata)
  9. Every node carries node_attrs.<trait>.value, from the states observed at tips, and
     every tip with an observed label reconstructs to that label. Tips without one ('?')
     carry an imputed state; they are counted, not failed.

Usage:
    python validate_auspice.py --auspice auspice/rubisco-nt-full_rbcL.json \
        --ancestral results/rbcL/treetime/ancestral_sequences.fasta \
        --alignment results/rbcL/aligned_for_asr.fasta --gene rbcL \
        --traits pathway --tip-metadata results/rbcL/tip_metadata.tsv \
        --output results/rbcL/qc/validate.json --ok results/rbcL/validate.ok
"""

import argparse
import json
import re
import sys
import zlib
from collections import defaultdict

TOKEN_RE = re.compile(r"^[ACGT-]\d+[ACGT-]$")
ACGT = frozenset(b"ACGT")
GAP = ord("-")
TERMINAL_CODONS = 30

BASES = "TCAG"
TABLE_11 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_AA = {a + b + c: TABLE_11[16 * i + 4 * j + k]
            for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def scoreable(seq):
    """Mirror of substitutions' parent_orf_and_map: is this parent sequence scoreable?"""
    codons = [seq[i:i + 3] for i in range(0, len(seq) - len(seq) % 3, 3)]
    kept = [c for c in codons if all(b in ACGT for b in c)]
    if not kept:
        return False
    aa = [CODON_AA[c.decode()] for c in kept]
    if aa[-1] == "*":
        aa.pop()
    return "*" not in aa


def partial_gap_codons(seq):
    out = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        gaps = seq[i:i + 3].count(GAP)
        if gaps in (1, 2):
            out.append(i // 3)
    return out


def gzipped_size(raw):
    compressor = zlib.compressobj(wbits=16 + zlib.MAX_WBITS, memLevel=9)
    return len(compressor.compress(raw) + compressor.flush())


def validate(dataset, raw_bytes, ancestral, alignment, gene, max_unscoreable_frac):
    errors, stats = [], {}
    root_seq = dataset.get("root_sequence", {}).get("nuc", "")
    length = len(root_seq)
    if not root_seq or length % 3:
        errors.append(f"root_sequence.nuc length {length} is not a positive multiple of 3")
    annotations = dataset.get("meta", {}).get("genome_annotations", {})
    if "nuc" not in annotations:
        errors.append("genome_annotations has no nuc entry")
    cds = annotations.get(gene)
    if not cds or cds.get("start") != 1 or cds.get("end") != length or cds.get("strand") != "+":
        errors.append(f"genome_annotations[{gene!r}] is not a + strand CDS spanning 1..{length}: {cds}")

    root = dataset["tree"]
    names = set()
    n_internal = n_tips = 0
    token_errors, ref_mismatches, internal_mismatches = [], 0, []
    tip_mismatches, tip_skipped_positions, missing_div = [], 0, 0
    unscoreable, partial_gap_nodes = [], 0
    terminal = defaultdict(lambda: [0, 0])     # clade -> [scoreable terminal codons, total]
    n_codons = length // 3
    terminal_idx = list(range(min(TERMINAL_CODONS, n_codons))) + \
        list(range(max(n_codons - TERMINAL_CODONS, TERMINAL_CODONS), n_codons))

    seq = bytearray(root_seq.encode())
    stack = [(root, None)]
    while stack:
        node, undo = stack.pop()
        if undo is not None:                    # leaving a node: restore the parent sequence
            for pos, old in reversed(undo):
                seq[pos] = old
            continue
        name = node.get("name")
        if not name:
            errors.append("a node has no name")
        elif name in names:
            errors.append(f"duplicate node name {name}")
        names.add(name)
        div = node.get("node_attrs", {}).get("div")
        if not isinstance(div, (int, float)):
            missing_div += 1

        applied = []
        if node is not root:
            for token in node.get("branch_attrs", {}).get("mutations", {}).get("nuc", []):
                if not TOKEN_RE.match(token):
                    token_errors.append(f"{name}:{token}")
                    continue
                pos = int(token[1:-1]) - 1
                if pos < 0 or pos >= length:
                    token_errors.append(f"{name}:{token}")
                    continue
                if seq[pos] != ord(token[0]):
                    ref_mismatches += 1
                applied.append((pos, seq[pos]))
                seq[pos] = ord(token[-1])

        children = node.get("children", [])
        if children:
            n_internal += 1
            current = bytes(seq)
            expected = ancestral.get(name)
            if expected is None or expected.encode() != current:
                internal_mismatches.append(name)
            if not scoreable(current):
                unscoreable.append(name)
            gaps = partial_gap_codons(current)
            if gaps:
                partial_gap_nodes += 1
                if node is root:
                    stats["root_partial_gap_codons"] = [g + 1 for g in gaps]
            clade = node.get("node_attrs", {}).get("clade", {}).get("value", "unknown")
            ok = sum(1 for c in terminal_idx if all(b in ACGT for b in current[3 * c:3 * c + 3]))
            terminal[clade][0] += ok
            terminal[clade][1] += len(terminal_idx)
        else:
            n_tips += 1
            row = alignment.get(name)
            if row is None or len(row) != length:
                tip_mismatches.append(name)
            else:
                for pos, char in enumerate(row.encode()):
                    if char in ACGT or char == GAP:
                        if seq[pos] != char:
                            tip_mismatches.append(name)
                            break
                    else:
                        tip_skipped_positions += 1

        stack.append((node, applied))
        for child in reversed(children):
            stack.append((child, None))

    if missing_div:
        errors.append(f"{missing_div} nodes lack a numeric div")
    if token_errors:
        errors.append(f"{len(token_errors)} malformed or out-of-range tokens, e.g. {token_errors[:3]}")
    if ref_mismatches:
        errors.append(f"{ref_mismatches} tokens whose ref base differs from the parent")
    if internal_mismatches:
        errors.append(f"{len(internal_mismatches)} internal nodes differ from TreeTime's "
                      f"reconstruction, e.g. {internal_mismatches[:3]}")
    if tip_mismatches:
        errors.append(f"{len(tip_mismatches)} tips do not round-trip to the alignment, "
                      f"e.g. {tip_mismatches[:3]}")
    if stats.get("root_partial_gap_codons"):
        errors.append(f"the root has partly-gapped codons {stats['root_partial_gap_codons'][:10]}")
    unscoreable_frac = len(unscoreable) / n_internal if n_internal else 0.0
    if unscoreable_frac > max_unscoreable_frac:
        errors.append(f"{len(unscoreable)} internal nodes ({unscoreable_frac:.3%}) are unscoreable "
                      f"downstream, above {max_unscoreable_frac:.3%}")

    stats.update({
        "tips": n_tips,
        "internal_nodes": n_internal,
        "alignment_length": length,
        "nuc_mutations": sum(len(n.get("branch_attrs", {}).get("mutations", {}).get("nuc", []))
                             for n in iter_nodes(root)),
        "aa_mutations": sum(len(n.get("branch_attrs", {}).get("mutations", {}).get(gene, []))
                            for n in iter_nodes(root)),
        "tip_positions_skipped_ambiguous": tip_skipped_positions,
        "unscoreable_internal_nodes": len(unscoreable),
        "unscoreable_internal_frac": round(unscoreable_frac, 6),
        "unscoreable_examples": unscoreable[:10],
        "internal_nodes_with_partial_gap_codons": partial_gap_nodes,
        "terminal_codon_scoreable_frac_by_clade": {
            clade: round(ok / total, 4) for clade, (ok, total) in sorted(terminal.items()) if total},
        "terminal_codons_each_end": TERMINAL_CODONS,
        "bytes_raw": len(raw_bytes),
        "bytes_gzipped_nextstrain_cli": gzipped_size(raw_bytes),
    })
    return errors, stats


def read_tip_traits(path, traits):
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        missing = [t for t in traits if t not in header]
        if missing:
            sys.exit(f"Error: {path} has no column {missing}")
        index = [header.index(t) for t in traits]
        return {fields[0]: {t: fields[i] for t, i in zip(traits, index)}
                for fields in (line.rstrip("\n").split("\t") for line in handle)}


def validate_traits(dataset, tip_traits, traits):
    errors, stats = [], {}
    nodes = list(iter_nodes(dataset["tree"]))
    for trait in traits:
        observed = {row[trait] for row in tip_traits.values()} - {"?"}
        absent, outside, mismatched, imputed = [], [], [], 0
        values = {"internal": {}, "tips": {}}
        for node in nodes:
            value = node.get("node_attrs", {}).get(trait, {}).get("value")
            kind = "tips" if not node.get("children") else "internal"
            if value is None:
                absent.append(node["name"])
                continue
            values[kind][value] = values[kind].get(value, 0) + 1
            if value not in observed:
                outside.append(f"{node['name']}={value}")
            if kind == "tips":
                label = tip_traits.get(node["name"], {}).get(trait)
                if label is None:
                    mismatched.append(f"{node['name']} not in tip metadata")
                elif label == "?":
                    imputed += 1
                elif label != value:
                    mismatched.append(f"{node['name']}: {label} -> {value}")
        if absent:
            errors.append(f"{len(absent)} nodes lack {trait}, e.g. {absent[:3]}")
        if outside:
            errors.append(f"{len(outside)} nodes carry a {trait} state never observed, "
                          f"e.g. {outside[:3]}")
        if mismatched:
            errors.append(f"{len(mismatched)} observed tips changed {trait}, e.g. {mismatched[:3]}")
        stats[trait] = {"internal": dict(sorted(values["internal"].items())),
                        "tips": dict(sorted(values["tips"].items())),
                        "tips_imputed": imputed}
    return errors, stats


def iter_nodes(root):
    stack = [root]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(node.get("children", []))


def main():
    p = argparse.ArgumentParser(description="Validate the rbcL nt-full Auspice JSON")
    p.add_argument("--auspice", required=True)
    p.add_argument("--ancestral", required=True)
    p.add_argument("--alignment", required=True)
    p.add_argument("--gene", default="rbcL")
    p.add_argument("--max-unscoreable-frac", type=float, default=0.005)
    p.add_argument("--traits", nargs="*", default=[],
                   help="reconstructed discrete traits to check (needs --tip-metadata)")
    p.add_argument("--tip-metadata", help="tip metadata given to augur traits ('?' = missing)")
    p.add_argument("--output", required=True)
    p.add_argument("--ok", required=True)
    args = p.parse_args()

    with open(args.auspice, "rb") as handle:
        raw = handle.read()
    dataset = json.loads(raw)
    errors, stats = validate(dataset, raw, read_fasta(args.ancestral), read_fasta(args.alignment),
                             args.gene, args.max_unscoreable_frac)
    if args.traits:
        if not args.tip_metadata:
            sys.exit("Error: --traits needs --tip-metadata")
        trait_errors, stats["traits"] = validate_traits(
            dataset, read_tip_traits(args.tip_metadata, args.traits), args.traits)
        errors += trait_errors
    stats["errors"] = errors
    stats["status"] = "ok" if not errors else "failed"
    with open(args.output, "w") as handle:
        json.dump(stats, handle, indent=2)
        handle.write("\n")
    print(json.dumps({k: v for k, v in stats.items() if k != "unscoreable_examples"}), file=sys.stderr)
    if errors:
        for error in errors:
            print(f"  {error}", file=sys.stderr)
        sys.exit(f"Error: {len(errors)} validation failures; see {args.output}")
    with open(args.ok, "w") as handle:
        handle.write(json.dumps({"status": "ok", "tips": stats["tips"]}) + "\n")


if __name__ == "__main__":
    main()
