#!/usr/bin/env python3
"""
Propose codon masks for frameshifting read errors, for review into defaults/sequence-masks.tsv.

A dropped or extra base in a read shifts the frame until a compensating indel or the read's end.
The codons in between translate as nonsense. They pass extraction (no stop, length a multiple of
3), but downstream they look like a burst of real substitutions. They can pull unrelated tips
together when a whole submission shares the error (KC16xxxx/KF16xxxx grasses end
...EISKQLQ for ...EIIKAAC). Real rbcL never shifts frame, so a frameshift relative to close
relatives is a read error.

Two tests, both against the consensus of the candidate's genus (family if the genus has fewer
than --min-members tree-tier sequences):
  1. Signature (protein): a window of --window codons where at most --max-matches residues
     agree with the consensus, but the bases read in a shifted frame (+1 or +2 nt) agree at
     least --min-shifted times with the consensus nearby (offset -1..+1 codons).
  2. Confirmation (nucleotide): the whole read is aligned to the consensus codons (free end
     gaps on the consensus). An indel whose length is not a multiple of 3 shifts the frame; a
     span runs from it to the indel that restores the frame, or to the read's end. Only spans
     overlapping a signature window count.

Statuses: `frameshift` (both tests, or the same bases as a confirmed span; `same_as` names it;
proposed as a mask). Never proposed: `c_terminal` (in a CDS with an annotated stop, a span
starting at or past spinach residue --c-terminal, where tails vary naturally),
`long_span` (over --max-span codons), and `signature_only` (no frameshift in the alignment).

Review: --write-masks appends `frameshift` spans not yet listed, with action `mask`. Change a
row's action to `keep` to record a reviewed span as real; it then stays listed, so a rerun
does not propose it again. Only tree tiers (core, near_complete) are scanned. Masked codons are
N in the analysis CDS, so a rerun after masking does not flag them again.

Usage:
    python3 scripts/flag_read_errors.py --metadata results/processed/rbcl-metadata.tsv \
        --analysis results/extract/rbcl-analysis.fna --protein results/extract/rbcl-analysis.faa \
        --reference defaults/reference/NP_054944.1.faa --output results/reports/read-errors.tsv \
        [--write-masks defaults/sequence-masks.tsv]
"""

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

from Bio import Align
from Bio.Data import CodonTable

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbcl_cds  # noqa: E402

FORWARD = CodonTable.unambiguous_dna_by_id[11].forward_table
STOPS = set(CodonTable.unambiguous_dna_by_id[11].stop_codons)
TREE_TIERS = ("core", "near_complete")
REPORT_COLUMNS = ["candidate_id", "status", "first_codon", "last_codon", "ref_first", "ref_last",
                  "observed", "expected", "indels", "n_sharing", "consensus", "tier",
                  "five_prime_complete", "three_prime_complete", "organism", "genus", "family",
                  "n_codons", "is_representative", "same_as"]

_ALIGNER = None
_REFERENCE = None

# Global alignment of a read region to consensus codons. The consensus may overhang the read at
# either end for free (gaps in the query); the read itself must align end to end.
NUCLEOTIDE_ALIGNER = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                                           open_gap_score=-6, extend_gap_score=-1)
NUCLEOTIDE_ALIGNER.end_deletion_score = 0.0
NUCLEOTIDE_ALIGNER.end_insertion_score = -100.0


def translate_codon(codon: str) -> str:
    return "*" if codon in STOPS else FORWARD.get(codon, "X")


def translate(sequence: str) -> str:
    return "".join(translate_codon(sequence[i:i + 3]) for i in range(0, len(sequence) - 2, 3))


def read_fasta(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name:
        yield name, "".join(chunks)


def init_worker(reference: str):
    global _ALIGNER, _REFERENCE
    _ALIGNER, _REFERENCE = rbcl_cds.make_reference_aligner(), reference


def residue_map(protein: str):
    """Reference residue (0-based) for each query residue, None inside alignment gaps.

    Residues past either end of the local alignment are extrapolated, because a frameshift
    near a read end is exactly where a local alignment stops early.
    """
    try:
        alignment = _ALIGNER.align(_REFERENCE, protein)[0]
    except (IndexError, ValueError):
        return None
    ref_blocks, qry_blocks = alignment.aligned
    if len(ref_blocks) == 0:
        return None
    mapping = [None] * len(protein)
    for (r0, r1), (q0, q1) in zip(ref_blocks, qry_blocks):
        for k in range(int(q1 - q0)):
            mapping[int(q0) + k] = int(r0) + k
    head = int(ref_blocks[0][0] - qry_blocks[0][0])
    tail = int(ref_blocks[-1][1] - qry_blocks[-1][1])
    for q in range(int(qry_blocks[0][0])):
        mapping[q] = q + head
    for q in range(int(qry_blocks[-1][1]), len(protein)):
        mapping[q] = q + tail
    return tuple(mapping)


def build_consensus(members, sequences, maps, min_count):
    """Most common residue and codon at each reference residue, across one taxon's members."""
    residues, codons = defaultdict(Counter), defaultdict(Counter)
    for name in members:
        sequence = sequences[name]
        mapping = maps.get(translate(sequence))
        if not mapping:
            continue
        for q, r in enumerate(mapping):
            codon = sequence[3 * q:3 * q + 3]
            if r is not None and all(base in "ACGT" for base in codon):
                residues[r][translate_codon(codon)] += 1
                codons[r][codon] += 1
    return ({r: c.most_common(1)[0][0] for r, c in residues.items() if sum(c.values()) >= min_count},
            {r: c.most_common(1)[0][0] for r, c in codons.items() if sum(c.values()) >= min_count})


def signature_windows(sequence, protein, mapping, consensus, window, max_matches, min_shifted):
    """Codon indices (0-based) inside windows that look out of frame."""
    n = len(protein)
    mapped, agree = [0], [0]                                  # prefix sums
    for q in range(n):
        ok = mapping[q] is not None and mapping[q] in consensus
        mapped.append(mapped[-1] + ok)
        agree.append(agree[-1] + (ok and protein[q] == consensus[mapping[q]]))
    flagged = set()
    for start in range(0, n - window + 1):
        end = start + window
        if mapped[end] - mapped[start] < window or agree[end] - agree[start] > max_matches:
            continue
        span = range(start, end)
        best = 0
        for shift in (1, 2):
            for offset in (-1, 0, 1):
                hits = 0
                for q in span:
                    codon = sequence[3 * q + shift:3 * q + shift + 3]
                    if len(codon) == 3 and consensus.get(mapping[q] + offset) == translate_codon(codon):
                        hits += 1
                best = max(best, hits)
        if best >= min_shifted:
            flagged.update(span)
    return flagged


def frameshift_spans(sequence, mapping, codons):
    """Codon spans (0-based, inclusive) read out of frame, from a whole-read alignment.

    The read is aligned end to end against the consensus codons of the residues it covers, so
    both sequences have codon boundaries at multiples of 3. An aligned block is in frame when
    its target and query starts differ by a multiple of 3. A span covers consecutive
    out-of-frame blocks, from the codon where the frame breaks (codon 0 if the read starts out
    of frame) to the codon before it is restored (the last codon if it never is). Codon indels
    (multiples of 3) keep the frame. Returns [(first, last, [(codon, signed_length), ...])],
    with the non-triplet indels in each span, positive for bases the read has extra.
    """
    mapped = [r for r in mapping if r is not None]
    if not mapped:
        return []
    target = "".join(codons.get(r, "") for r in range(min(mapped) - 3, max(mapped) + 4))
    if not target:
        return []
    t_blocks, q_blocks = NUCLEOTIDE_ALIGNER.align(target, sequence)[0].aligned
    blocks = [(int(t0), int(t1), int(q0), int(q1)) for (t0, t1), (q0, q1) in zip(t_blocks, q_blocks)]
    spans, first, indels = [], None, []
    for k, (t0, _, q0, _) in enumerate(blocks):
        indel = None
        if k:
            previous_t1, previous_q1 = blocks[k - 1][1], blocks[k - 1][3]
            length = (q0 - previous_q1) - (t0 - previous_t1)
            if length % 3:
                indel = (previous_q1 // 3, length)
        out_of_frame = (t0 - q0) % 3 != 0
        if out_of_frame and first is None:
            first, indels = (blocks[k - 1][3] // 3 if k else 0), []
        if first is not None and indel:
            indels.append(indel)
        if not out_of_frame and first is not None:
            spans.append((first, max(blocks[k - 1][3], q0 - 1) // 3, indels))
            first = None
    if first is not None:
        spans.append((first, len(sequence) // 3 - 1, indels))
    return spans


def scan(args):
    candidates = {}
    with open(args.metadata, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["tier"] in TREE_TIERS:
                candidates[row["candidate_id"]] = row
    sequences = {name: seq for name, seq in read_fasta(args.analysis) if name in candidates}
    # `observed` must match what extraction checks: its own translation, which reads an
    # alternative start as M and resolves some ambiguity codes.
    extracted = {name: seq for name, seq in read_fasta(args.protein) if name in sequences}
    proteins = sorted({translate(seq) for seq in sequences.values()})
    reference = "".join(line.strip() for line in open(args.reference) if not line.startswith(">"))
    with Pool(args.threads, initializer=init_worker, initargs=(reference,)) as pool:
        maps = dict(zip(proteins, pool.map(residue_map, proteins, chunksize=200)))
    print(f"mapped {len(proteins):,} distinct proteins of {len(sequences):,} tree-tier sequences",
          file=sys.stderr)

    members = {"genus": defaultdict(list), "family": defaultdict(list)}
    for name, row in candidates.items():
        for level in members:
            if row[level] and name in sequences:
                members[level][row[level]].append(name)
    consensus_cache = {}

    def consensus_for(row):
        for level in ("genus", "family"):
            taxon = row[level]
            if taxon and len(members[level][taxon]) >= args.min_members:
                key = (level, taxon)
                if key not in consensus_cache:
                    consensus_cache[key] = build_consensus(members[level][taxon], sequences, maps,
                                                           args.min_count)
                return key, consensus_cache[key]
        return None, None

    def test(sequence, residues, codons):
        protein = translate(sequence)
        mapping = maps.get(protein)
        if not mapping:
            return None
        flagged = signature_windows(sequence, protein, mapping, residues, args.window,
                                    args.max_matches, args.min_shifted)
        if not flagged:
            return None
        spans = [span for span in frameshift_spans(sequence, mapping, codons)
                 if flagged.intersection(range(span[0], span[1] + 1))]
        if not spans:
            bad = sorted(q for q in flagged if protein[q] != residues.get(mapping[q]))
            first, last = (bad[0], bad[-1]) if bad else (min(flagged), max(flagged))
            spans = [(first, last, None)]
        return protein, mapping, spans

    def residue(mapping, q):
        return "" if mapping[q] is None else mapping[q] + 1

    rows, cache = [], {}
    for name, sequence in sequences.items():
        row = candidates[name]
        key, tables = consensus_for(row)
        if not key:
            continue
        if (sequence, key) not in cache:
            cache[(sequence, key)] = test(sequence, *tables)
        if cache[(sequence, key)] is None:
            continue
        protein, mapping, spans = cache[(sequence, key)]
        residues = tables[0]
        for first, last, indels in spans:
            ref_first = residue(mapping, first)
            c_terminal = ref_first and ref_first >= args.c_terminal \
                and row["three_prime_complete"] == "true"
            status = ("signature_only" if indels is None else "c_terminal" if c_terminal else
                      "long_span" if last - first + 1 > args.max_span else "frameshift")
            rows.append({
                "candidate_id": name, "status": status, "first_codon": first + 1,
                "last_codon": last + 1, "ref_first": ref_first, "ref_last": residue(mapping, last),
                "observed": extracted[name][first:last + 1],
                "expected": "".join("?" if mapping[q] is None else residues.get(mapping[q], "?")
                                    for q in range(first, last + 1)),
                "indels": ";".join(f"{'ins' if n > 0 else 'del'}{abs(n)}@codon{c + 1}"
                                   for c, n in indels or []),
                "consensus": f"{key[0]}:{key[1]}", "tier": row["tier"],
                "five_prime_complete": row["five_prime_complete"],
                "three_prime_complete": row["three_prime_complete"],
                "organism": row["organism"], "genus": row["genus"], "family": row["family"],
                "n_codons": len(protein), "is_representative": row["is_representative"],
                "same_as": "",
            })
    rows.extend(shared_artifacts(rows, sequences, extracted, candidates, maps))
    shared = Counter((r["ref_first"], r["observed"]) for r in rows)
    for r in rows:
        r["n_sharing"] = shared[(r["ref_first"], r["observed"])]
    return rows


def shared_artifacts(rows, sequences, extracted, candidates, maps):
    """Confirmed spans repeated, base for base, in reads the consensus test missed.

    A submission-wide artifact can dominate a small genus's consensus (Eriochloa villosa has
    only KC16xxxx/KF16xxxx reads) and so hide from the test. A read carrying the identical bases
    at the same reference residue (and, when the confirmed span runs off its read's end, also
    ending there) has the same frameshift.
    """
    patterns = defaultdict(dict)
    for r in rows:
        if r["status"] == "frameshift" and r["ref_first"] and not r["same_as"]:
            first, last = r["first_codon"] - 1, r["last_codon"] - 1
            bases = sequences[r["candidate_id"]][3 * first:3 * last + 3]
            patterns[r["ref_first"] - 1].setdefault((bases, last == r["n_codons"] - 1), r)
    taken = defaultdict(set)
    for r in rows:
        taken[r["candidate_id"]].update(range(r["first_codon"], r["last_codon"] + 1))
    found, cache = [], {}
    for name, sequence in sequences.items():
        if sequence not in cache:
            protein = translate(sequence)
            mapping = maps.get(protein) or ()
            cache[sequence] = [(q, source) for q, residue in enumerate(mapping)
                               if residue in patterns
                               for (bases, to_end), source in patterns[residue].items()
                               if sequence[3 * q:3 * q + len(bases)] == bases
                               and (not to_end or 3 * q + len(bases) == len(sequence))]
        for q, source in cache[sequence]:
            n = int(source["last_codon"]) - int(source["first_codon"]) + 1
            if taken[name].intersection(range(q + 1, q + n + 1)):
                continue
            taken[name].update(range(q + 1, q + n + 1))
            row = candidates[name]
            found.append({**source, "candidate_id": name, "first_codon": q + 1,
                          "last_codon": q + n, "observed": extracted[name][q:q + n],
                          "tier": row["tier"],
                          "five_prime_complete": row["five_prime_complete"],
                          "three_prime_complete": row["three_prime_complete"],
                          "organism": row["organism"], "genus": row["genus"],
                          "family": row["family"], "n_codons": len(sequence) // 3,
                          "is_representative": row["is_representative"],
                          "same_as": source["candidate_id"]})
    return found


def write_masks(path, rows):
    listed = {(name, first) for name, spans in rbcl_cds.read_masks(path).items()
              for first, _, _, _ in spans}
    new = [r for r in rows if r["status"] == "frameshift"
           and (r["candidate_id"], r["first_codon"]) not in listed]
    with open(path, "a") as handle:
        for r in new:
            handle.write("\t".join([r["candidate_id"], str(r["first_codon"]), str(r["last_codon"]),
                                    r["observed"], "mask",
                                    (f"same bases as {r['same_as']}: " if r["same_as"] else "")
                                    + f"{r['indels']} vs {r['consensus']} consensus "
                                    f"{r['expected']}"]) + "\n")
    return len(new)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--metadata", required=True, help="results/processed/rbcl-metadata.tsv")
    parser.add_argument("--analysis", required=True, help="results/extract/rbcl-analysis.fna")
    parser.add_argument("--protein", required=True, help="results/extract/rbcl-analysis.faa")
    parser.add_argument("--reference", required=True, help="reference rbcL protein FASTA")
    parser.add_argument("--output", required=True)
    parser.add_argument("--write-masks", metavar="TSV",
                        help="append confirmed frameshifts not already listed")
    parser.add_argument("--window", type=int, default=6)
    parser.add_argument("--max-matches", type=int, default=2)
    parser.add_argument("--min-shifted", type=int, default=4)
    parser.add_argument("--min-members", type=int, default=5)
    parser.add_argument("--min-count", type=int, default=3)
    parser.add_argument("--max-span", type=int, default=60,
                        help="report but never propose longer spans (codons)")
    parser.add_argument("--c-terminal", type=int, default=460,
                        help="in a CDS with an annotated stop, report but never propose spans "
                             "starting at or past this spinach residue: tails vary naturally")
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    args = parser.parse_args()

    rows = scan(args)
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, REPORT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    status = Counter(r["status"] for r in rows)
    print(f"{len(rows)} candidates flagged: {dict(status)}", file=sys.stderr)
    if args.write_masks:
        print(f"{write_masks(args.write_masks, rows)} masks appended to {args.write_masks}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
