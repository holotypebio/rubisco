#!/usr/bin/env python3
"""Attach the two derived annotations that Auspice needs, as a pipeline step.

Copied verbatim from odb phylogenetic/scripts/annotate_auspice.py (odb commit ccde49c), so the
ported tests in tests/test_annotate_auspice.py still apply. rbcL uses change 1 only.

Run after `augur export v2` (Snakefile.export `rule export`) and before the
dataset is published.  Both changes are strictly ADDITIVE: nothing already in
the exported dataset is altered, reordered or removed.

Change 1 -- amino-acid mutations, DERIVED from this dataset's own nucleotides
------------------------------------------------------------------------------
An nt-full export declares ``genome_annotations`` = ``{"nuc": {...}}`` only, and
carries ``branch_attrs.mutations.nuc``.  Auspice never translates; it renders
``branch_attrs.mutations[<gene>]`` verbatim, so with no CDS there is nothing to
show.  This step reconstructs each node's nucleotide sequence
(``root_sequence.nuc`` + cumulative branch ``nuc`` mutations), translates it in
frame 0 and diffs parent against child, adding:

    meta.genome_annotations[<gene>]     the CDS, in NUCLEOTIDE coordinates
    root_sequence[<gene>]               the root protein
    branch_attrs.mutations[<gene>]      per branch, where the protein changes

⚠ The mutations are DERIVED here, never imported from the matching ``*-aa-full``
collection.  nt-full and aa-full are independent ancestral reconstructions over
a shared topology and disagree on roughly a fifth of branch placements; putting
the aa-full track into an nt-full file would make one dataset self-contradictory.
Deriving guarantees the two tracks in one file agree by construction.

⚠ The CDS ``start``/``end`` MUST be in nucleotide space (1..3L).  Auspice's
``cdsFromAnnotation()`` computes ``length = end - start + 1``, and when
``length % 3 != 0`` it logs a console error and SILENTLY DROPS the CDS -- the
dataset loads and renders nothing.  ``type`` is never read (Auspice's parser is
positional: ``key === 'nuc'`` is the genome, everything else is a CDS); ``strand``
is required.

Translation is faithful to ``augur/translate.py``: ``safe_translate()`` maps
``---`` to ``-`` and any other untranslatable codon (partial gap, ambiguity
outside the ambiguous-codon table) to ``X``; ``assign_aa_fasta()`` emits a
mutation at EVERY position where parent differs from child, with no filtering on
``X`` or ``-``.  The root emits no AA mutations -- augur diffs the root against a
separate *reference* translation, and here ``root_sequence`` IS the reference.

Change 2 -- MLM selection labels on leaves
------------------------------------------------------------------------------
``mlm_species`` / ``mlm_eps0.1`` / ``mlm_eps0.3`` boolean ``node_attrs`` plus
matching ``"type": "boolean"`` entries in ``meta.colorings``, read from a
declared per-analysis selection mask (see ``prepare_selection_masks.py``).

⚠ LEAVES ONLY.  An internal node is not a candidate MLM example, so writing
``false`` there would wrongly assert it had been considered and rejected.  A leaf
that the mask does not mention gets no ``mlm_*`` key at all, for the same reason.

⚠ FAIL CLOSED ON AN INVALIDATED MASK.  The published masks are derived from the
leaf sets of the published trees, so a regeneration that changes a leaf set
invalidates them.  This step takes the mask as a declared input and keys it BY
LEAF NAME, so it cannot frame-shift; and if any leaf the mask names is absent
from the tree it raises, rather than emitting silently mislabelled data.  Silent
mislabelling here is undetectable downstream.
"""
import argparse
import gzip
import json
import os
import re
import sys

# Attribute name -> (mask column, Auspice coloring title).  Order is significant:
# it is the order the attributes are written and the colorings appended.
MASKS = [
    ('mlm_species', 'species',  'MLM: one per species'),
    ('mlm_eps0.1',  'eps0.1',   'MLM: thinned ε=0.1'),
    ('mlm_eps0.3',  'eps0.3',   'MLM: thinned ε=0.3'),
]

MUT_RE = re.compile(r'^([ACGTUNRYSWKMBDHVacgtu\-])(\d+)([ACGTUNRYSWKMBDHVacgtu\-])$')


# --------------------------------------------------------------- translation
def _load_safe_translate():
    try:
        from augur.translate import safe_translate
    except ImportError:  # pragma: no cover - augur is a hard pipeline dep
        raise SystemExit('augur is required (augur.translate.safe_translate)')
    return safe_translate


class Translator:
    """Memoised codon -> residue, using augur's own rule."""

    def __init__(self, safe_translate=None):
        self._fn = safe_translate or _load_safe_translate()
        self._cache = {}

    def __call__(self, codon):
        aa = self._cache.get(codon)
        if aa is None:
            aa = self._fn(codon)
            if len(aa) != 1:
                raise ValueError('safe_translate(%r) returned %r' % (codon, aa))
            self._cache[codon] = aa
        return aa


# ----------------------------------------------------------------- tree walk
def root_of(dataset):
    tree = dataset['tree']
    if isinstance(tree, list):
        if len(tree) != 1:
            raise ValueError('tree is a list of length %d' % len(tree))
        return tree[0]
    return tree


def iter_nodes(root):
    stack = [root]
    while stack:
        node = stack.pop()
        yield node
        children = node.get('children')
        if children:
            stack.extend(reversed(children))


# ------------------------------------------------------------------ change 1
def derive_aa_mutations(dataset, gene, stats=None, translate=None):
    """Add the CDS, the root protein and per-branch AA mutations, in place.

    Walks the tree maintaining the current node's nucleotide and protein
    sequence, undoing each branch's edits on the way back up: O(total
    mutations) time and O(sequence length + tree depth) memory, so it is not
    sensitive to tree size the way a per-node full reconstruction would be.
    """
    stats = {} if stats is None else stats
    tr = translate or Translator()

    root_sequence = dataset.get('root_sequence')
    if not isinstance(root_sequence, dict) or 'nuc' not in root_sequence:
        raise ValueError('no root_sequence.nuc -- export with '
                         '--include-root-sequence-inline')
    root_nuc = root_sequence['nuc']
    n_nuc = len(root_nuc)
    if n_nuc % 3 != 0:
        raise ValueError('root_sequence.nuc length %d is not a multiple of 3'
                         % n_nuc)
    n_aa = n_nuc // 3

    nuc = list(root_nuc)
    aa = [tr(root_nuc[3 * j:3 * j + 3]) for j in range(n_aa)]
    root_aa = ''.join(aa)

    root = root_of(dataset)
    n_branches = n_muts = 0

    # stack entries: ('d', node) to descend, ('u', undo_nuc, undo_aa) to ascend
    stack = [('d', root)]
    while stack:
        op = stack.pop()
        if op[0] == 'u':
            _, undo_nuc, undo_aa = op
            for i, base in undo_nuc:
                nuc[i] = base
            for j, res in undo_aa:
                aa[j] = res
            continue

        node = op[1]
        branch_attrs = node.get('branch_attrs') or {}
        muts = (branch_attrs.get('mutations') or {}).get('nuc') or []

        undo_nuc = []
        touched = set()
        for mut in muts:
            m = MUT_RE.match(mut)
            if not m:
                raise ValueError('unparseable nuc mutation %r on node %r'
                                 % (mut, node.get('name')))
            frm, pos, to = m.group(1), int(m.group(2)), m.group(3)
            i = pos - 1
            if not 0 <= i < n_nuc:
                raise ValueError('nuc mutation %r out of range 1..%d on %r'
                                 % (mut, n_nuc, node.get('name')))
            if nuc[i] != frm:
                raise ValueError('nuc mutation %r disagrees with the '
                                 'reconstructed base %r at %d on node %r'
                                 % (mut, nuc[i], pos, node.get('name')))
            undo_nuc.append((i, nuc[i]))
            nuc[i] = to
            touched.add(i // 3)

        undo_aa = []
        aa_muts = []
        is_root = node is root
        for j in sorted(touched):
            new = tr(nuc[3 * j] + nuc[3 * j + 1] + nuc[3 * j + 2])
            old = aa[j]
            if new == old:
                continue
            if not is_root:
                aa_muts.append('%s%d%s' % (old, j + 1, new))
            undo_aa.append((j, old))
            aa[j] = new
        if is_root:
            # The root's own nuc mutations (if any) are folded into the
            # reference protein rather than emitted as a branch.
            if undo_nuc:
                stats['root_had_nuc_muts'] = len(undo_nuc)
                root_aa = ''.join(aa)

        if aa_muts:
            mutations = node.setdefault('branch_attrs', {}).setdefault('mutations', {})
            mutations[gene] = aa_muts
            n_branches += 1
            n_muts += len(aa_muts)

        stack.append(('u', undo_nuc, undo_aa))
        children = node.get('children')
        if children:
            for child in reversed(children):
                stack.append(('d', child))

    # NUCLEOTIDE coordinates -- see the module docstring.
    dataset['meta'].setdefault('genome_annotations', {})[gene] = {
        'start': 1, 'end': n_nuc, 'strand': '+', 'type': 'CDS'}
    dataset['root_sequence'][gene] = root_aa

    stats.update(gene=gene, nuc_len=n_nuc, aa_len=n_aa,
                 aa_branches=n_branches, aa_muts=n_muts,
                 root_aa_stops=root_aa.count('*'),
                 root_aa_X=root_aa.count('X'),
                 root_aa_gap=root_aa.count('-'))
    return stats


# ------------------------------------------------------------------ change 2
class MaskInvalidated(Exception):
    """The declared mask does not describe this tree."""


def read_mask(path):
    """Read a per-analysis selection mask.

    Format (tab-separated, gzip or plain, one header line)::

        leaf_name	species	eps0.1	eps0.3

    with 0/1 in each selection column.  Name-keyed on purpose: a bit-packed
    vector would have to be keyed on a leaf ORDER, and an order taken from the
    wrong tree frame-shifts the whole mask silently.
    """
    opener = gzip.open if path.endswith('.gz') else open
    names = []
    columns = {}
    with opener(path, 'rt') as handle:
        header = handle.readline().rstrip('\n').split('\t')
        if not header or header[0] != 'leaf_name':
            raise ValueError('%s: first column must be leaf_name, got %r'
                             % (path, header[:1]))
        wanted = [c for _, c, _ in MASKS]
        missing = [c for c in wanted if c not in header]
        if missing:
            raise ValueError('%s: missing selection columns %s'
                             % (path, missing))
        idx = {c: header.index(c) for c in wanted}
        for c in wanted:
            columns[c] = []
        for lineno, line in enumerate(handle, start=2):
            if not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            names.append(parts[0])
            for c in wanted:
                v = parts[idx[c]]
                if v not in ('0', '1'):
                    raise ValueError('%s:%d: %s is %r, expected 0 or 1'
                                     % (path, lineno, c, v))
                columns[c].append(v == '1')
    if len(set(names)) != len(names):
        raise ValueError('%s: duplicate leaf names' % path)
    return names, columns


def apply_selection_labels(dataset, mask_names, mask_columns, stats=None):
    """Attach mlm_* booleans to leaves, and the matching colorings.

    Raises ``MaskInvalidated`` if the mask names a leaf this tree does not have
    -- the signal that the tree was regenerated with a different leaf set.  A
    tree that has EXTRA leaves is fine: the mask is keyed by name, so the extra
    leaves simply get no ``mlm_*`` key (they were never MLM candidates).
    """
    stats = {} if stats is None else stats
    root = root_of(dataset)
    leaves = [n for n in iter_nodes(root) if not n.get('children')]
    tree_names = {n['name'] for n in leaves}
    if len(tree_names) != len(leaves):
        raise ValueError('duplicate leaf names: %d leaves, %d distinct'
                         % (len(leaves), len(tree_names)))

    absent = [n for n in mask_names if n not in tree_names]
    if absent:
        raise MaskInvalidated(
            'selection mask is stale: %d of its %d leaves are absent from this '
            'tree (e.g. %s). The mask was built from a published tree with a '
            'different leaf set; regenerate the masks for this tree before '
            'publishing, or the mlm_* labels would be silently wrong.'
            % (len(absent), len(mask_names), ', '.join(sorted(absent)[:3])))

    position = {name: i for i, name in enumerate(mask_names)}
    kept = {}
    for attr, column, _title in MASKS:
        bits = mask_columns[column]
        if len(bits) != len(mask_names):
            raise ValueError('mask column %s has %d rows, expected %d'
                             % (column, len(bits), len(mask_names)))
        kept[attr] = sum(bits)
        for leaf in leaves:
            i = position.get(leaf['name'])
            if i is not None:
                leaf.setdefault('node_attrs', {})[attr] = {'value': bool(bits[i])}

    colorings = dataset['meta'].setdefault('colorings', [])
    present = {c['key'] for c in colorings}
    for attr, _column, title in MASKS:
        if attr not in present:
            colorings.append({'key': attr, 'title': title, 'type': 'boolean'})

    stats.update(n_leaves=len(leaves), n_masked_leaves=len(mask_names),
                 n_unmasked_leaves=len(leaves) - len(mask_names),
                 mlm_kept=kept)
    return stats


# ----------------------------------------------------------------------- CLI
def annotate(src, dst, gene, mask_path=None, derive_aa=True, stats=None):
    stats = {} if stats is None else stats
    with open(src) as handle:
        dataset = json.load(handle)
    if 'meta' not in dataset or 'tree' not in dataset:
        raise ValueError('%s: not an auspice v2 dataset' % src)

    if derive_aa:
        annotations = dataset['meta'].get('genome_annotations') or {}
        if gene in annotations:
            raise ValueError('%s: genome_annotations already has %r -- refusing '
                             'to annotate an already-annotated dataset' % (src, gene))
        derive_aa_mutations(dataset, gene, stats)
    stats['aa'] = bool(derive_aa)

    if mask_path:
        names, columns = read_mask(mask_path)
        apply_selection_labels(dataset, names, columns, stats)
        stats['mlm'] = True
    else:
        stats['mlm'] = False

    with open(dst, 'w') as handle:
        json.dump(dataset, handle, separators=(',', ':'))
    return stats


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--auspice', required=True, help='exported auspice v2 JSON')
    p.add_argument('--output', required=True)
    p.add_argument('--gene', required=True,
                   help='CDS / gene name, normally the marker')
    p.add_argument('--selection-mask', default=None,
                   help='per-analysis mask from prepare_selection_masks.py; '
                        'omit to skip the mlm_* labels')
    p.add_argument('--no-aa', action='store_true',
                   help='skip the derived amino-acid mutations')
    p.add_argument('--stats', default=None, help='write run stats as JSON here')
    args = p.parse_args(argv)

    mask = args.selection_mask
    if mask in ('', 'None'):
        mask = None
    if mask and not os.path.exists(mask):
        raise SystemExit('selection mask not found: %s' % mask)

    try:
        stats = annotate(args.auspice, args.output, args.gene,
                         mask_path=mask, derive_aa=not args.no_aa)
    except MaskInvalidated as exc:
        # Not a crash: a deliberate refusal. The tree this export produced is
        # not the tree the declared mask describes, and labelling it anyway
        # would be wrong in a way nothing downstream can detect.
        raise SystemExit('ERROR: %s\n  mask:    %s\n  auspice: %s'
                         % (exc, mask, args.auspice))
    if args.stats:
        with open(args.stats, 'w') as handle:
            json.dump(stats, handle, indent=1, sort_keys=True)
    print(json.dumps(stats, sort_keys=True), file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
