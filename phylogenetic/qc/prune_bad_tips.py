#!/usr/bin/env python3
"""Prune long-branch bad-tip leaves from bac120 auspice JSON datasets.

For each auspice JSON: remove leaf nodes whose name appears in the
per-phylum bad-tips list, then collapse any internal node left with a
single child (splicing it out and composing the two branches' mutations
so root-to-tip sequence reconstruction stays correct). Ancestral states
on surviving nodes are unaffected — pruning a tip does not change inferred
states elsewhere — so no re-inference is needed.

Single file:
  prune_bad_tips.py --input X.json --bad-tips cyanobacteriota-bad-tips.txt --output X.pruned.json

Whole directory (one phylum):
  prune_bad_tips.py --indir auspice/ --bad-tips cyanobacteriota-bad-tips.txt \
      --outdir auspice_pruned/ --workers 8
"""
import argparse, glob, json, os, sys
from concurrent.futures import ProcessPoolExecutor

def load_bad_tips(path):
    tips = set()
    with open(path) as f:
        for line in f:
            name = line.split("#", 1)[0].strip()  # comment-aware
            if name:
                tips.add(name)
    return tips

def compose_mutations(parent_muts, child_muts):
    """Compose two per-branch mutation dicts (parent branch THEN child branch).

    Mutations are strings like 'A123T' (old base, 1-indexed pos, new base),
    keyed by feature ('nuc', gene names). Composing A123T then T123G -> A123G;
    a mutation that reverts (A123T, T123A) collapses to nothing.
    """
    merged = {}
    for key in set(parent_muts) | set(child_muts):
        state = {}  # pos(str) -> [original_base, current_base]
        for mut in list(parent_muts.get(key, [])) + list(child_muts.get(key, [])):
            old, pos, new = mut[0], mut[1:-1], mut[-1]
            if pos in state:
                state[pos][1] = new
            else:
                state[pos] = [old, new]
        out = [f"{o}{pos}{n}" for pos, (o, n) in
               sorted(state.items(), key=lambda kv: int(kv[0])) if o != n]
        if out:
            merged[key] = out
    return merged

def prune(node, bad_tips, stats):
    """Return the pruned node, or None if the whole subtree was removed."""
    children = node.get("children")
    if not children:                       # leaf
        if node.get("name") in bad_tips:
            stats["tips_removed"] += 1
            return None
        stats["tips_kept"] += 1
        return node

    kept = []
    for ch in children:
        pruned_ch = prune(ch, bad_tips, stats)
        if pruned_ch is not None:
            kept.append(pruned_ch)

    if not kept:
        return None
    if len(kept) == 1:                     # collapse unary node
        child = kept[0]
        stats["nodes_collapsed"] += 1
        node_muts = node.get("branch_attrs", {}).get("mutations", {})
        child_muts = child.get("branch_attrs", {}).get("mutations", {})
        if node_muts or child_muts:
            child.setdefault("branch_attrs", {})["mutations"] = \
                compose_mutations(node_muts, child_muts)
        return child
    node["children"] = kept
    return node

def find_bl_outlier_tips(tree, abs_threshold=None, factor=None):
    """Return the set of tip names whose terminal branch length exceeds a
    threshold.

    Terminal branch length = tip.div - parent.div (auspice stores cumulative
    divergence in node_attrs.div), in substitutions/site.

    With abs_threshold: drop tips with terminal bl > abs_threshold. This is
    the recommended mode — a terminal branch > ~1 subs/site on a conserved
    marker gene is a broken gene call regardless of tree density, so an
    absolute cut behaves consistently across phyla.

    With factor (relative): threshold = factor x median terminal bl. NOT
    recommended — in dense trees the median collapses to ~0 and this flags
    ordinary divergent lineages. Kept only for diagnostics.
    """
    term_bls = []  # (tip_name, terminal_bl)

    def walk(node, parent_div):
        div = node.get("node_attrs", {}).get("div", parent_div)
        children = node.get("children")
        if not children:
            term_bls.append((node.get("name"), div - parent_div))
        else:
            for ch in children:
                walk(ch, div)

    walk(tree, 0.0)
    if abs_threshold is not None:
        threshold = abs_threshold
    elif factor is not None:
        nonzero = sorted(b for _, b in term_bls if b > 0)
        if not nonzero:
            return set()
        median = nonzero[len(nonzero) // 2]
        if median <= 0:
            median = max(nonzero[int(len(nonzero) * 0.01)], 1e-5)
        threshold = median * factor
    else:
        return set()
    return {name for name, bl in term_bls if bl > threshold}

def _subtree_tips(node):
    children = node.get("children")
    if not children:
        return [node.get("name")]
    out = []
    for ch in children:
        out.extend(_subtree_tips(ch))
    return out

def find_long_internal_subtrees(tree, threshold, max_subtree_tips=None):
    """Find internal branches longer than `threshold` subs/site and return
    every tip below them.

    A long internal branch means the clade hanging off it is attached to the
    rest of the tree by an implausible stem. For a SMALL clade that is a
    shared sequence artifact (bad-gene-call batch) — drop it. For a LARGE
    clade it is almost always a real divergent lineage where the marker is
    saturated against the rest of the tree (the stem hits the tree builder's
    branch-length cap); dropping it would delete real data.

    `max_subtree_tips`: subtrees with MORE than this many tips are KEPT (just
    flagged), not removed. Recursion continues inside a kept clade so smaller
    bad sub-clades within it are still caught.

    Returns (tips_to_remove, subtrees) where subtrees is a list of
    (node_name, branch_len, n_tips, removed_bool).
    """
    remove = set()
    subtrees = []

    def walk(node, parent_div):
        div = node.get("node_attrs", {}).get("div", parent_div)
        children = node.get("children")
        if not children:
            return  # leaf — terminal branches handled by find_bl_outlier_tips
        branch = div - parent_div
        if branch > threshold:
            tips = _subtree_tips(node)
            n = len(tips)
            if max_subtree_tips is not None and n > max_subtree_tips:
                # too big to be an artifact batch — keep it, flag it, and
                # keep looking inside for smaller bad sub-clades
                subtrees.append((node.get("name"), branch, n, False))
                for ch in children:
                    walk(ch, div)
                return
            remove.update(tips)
            subtrees.append((node.get("name"), branch, n, True))
            return  # removed maximal subtree — do not recurse further
        for ch in children:
            walk(ch, div)

    walk(tree, 0.0)
    return remove, subtrees

def prune_json(in_path, out_path, bad_tips, max_bl_abs=None, max_bl_factor=None,
               max_internal_bl=None, max_internal_subtree_tips=None):
    """Prune one auspice JSON. Returns a stats dict."""
    with open(in_path) as f:
        data = json.load(f)
    tree = data.get("tree")
    if tree is None:
        return {"file": os.path.basename(in_path), "error": "no 'tree' field"}

    # Per-marker extreme-outlier tips (long terminal branch) on top of the
    # global bad-tips list.
    outlier_tips = set()
    if max_bl_abs is not None or max_bl_factor is not None:
        outlier_tips = find_bl_outlier_tips(tree, abs_threshold=max_bl_abs,
                                            factor=max_bl_factor)
    # Whole clades hanging off an implausibly long internal branch.
    internal_tips = set()
    long_subtrees = []
    if max_internal_bl is not None:
        internal_tips, long_subtrees = find_long_internal_subtrees(
            tree, max_internal_bl, max_internal_subtree_tips)

    remove = bad_tips | outlier_tips | internal_tips

    stats = {"tips_removed": 0, "tips_kept": 0, "nodes_collapsed": 0,
             "outliers_flagged": len(outlier_tips),
             "internal_tips_removed": len(internal_tips),
             "long_subtrees": long_subtrees}
    pruned = prune(tree, remove, stats)
    if pruned is None:
        return {"file": os.path.basename(in_path),
                "error": "entire tree pruned away (bad-tips list too broad?)"}
    data["tree"] = pruned

    with open(out_path, "w") as f:
        json.dump(data, f, separators=(",", ":"))
    stats["file"] = os.path.basename(in_path)
    return stats

def _worker(args):
    (in_path, out_path, bad_tips, max_bl_abs, max_bl_factor,
     max_internal_bl, max_internal_subtree_tips) = args
    try:
        return prune_json(in_path, out_path, bad_tips, max_bl_abs,
                          max_bl_factor, max_internal_bl,
                          max_internal_subtree_tips)
    except Exception as e:
        return {"file": os.path.basename(in_path), "error": repr(e)}

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bad-tips", required=True, help="per-phylum bad-tips list")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--input", help="single auspice JSON")
    g.add_argument("--indir", help="directory of auspice JSONs (*.json)")
    ap.add_argument("--output", help="output path (with --input)")
    ap.add_argument("--outdir", help="output directory (with --indir)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--max-terminal-bl", type=float, default=None,
                    help="also drop any tip whose terminal branch length "
                         "exceeds this ABSOLUTE value in subs/site (e.g. 1.0). "
                         "Recommended — a terminal branch > ~1 on a conserved "
                         "marker gene is a broken gene call; an absolute cut "
                         "behaves consistently across phyla. Disabled if unset.")
    ap.add_argument("--max-terminal-bl-factor", type=float, default=None,
                    help="relative variant: drop tips with terminal bl > "
                         "factor x the tree's median terminal bl. NOT "
                         "recommended (density-dependent — over-prunes dense "
                         "trees). Prefer --max-terminal-bl.")
    ap.add_argument("--max-internal-bl", type=float, default=None,
                    help="drop the subtree below any internal branch longer "
                         "than this (subs/site, e.g. 5.0). Catches small "
                         "clades attached by an implausible stem — a shared "
                         "sequence artifact across the clade. Disabled if unset.")
    ap.add_argument("--max-internal-subtree-tips", type=int, default=None,
                    help="with --max-internal-bl: only auto-remove a "
                         "long-branch subtree if it has <= this many tips. "
                         "Larger clades are real divergent lineages (the stem "
                         "hits the tree builder's bl cap) — kept and flagged, "
                         "not removed. E.g. 20.")
    ap.add_argument("--warn-subtree-tips", type=int, default=10,
                    help="report any internal-branch subtree (removed or "
                         "kept) with more than this many tips (default 10).")
    args = ap.parse_args()
    if args.max_terminal_bl is not None and args.max_terminal_bl_factor is not None:
        ap.error("use --max-terminal-bl OR --max-terminal-bl-factor, not both")

    bad_tips = load_bad_tips(args.bad_tips)
    print(f"bad-tips list: {len(bad_tips)} genome IDs", file=sys.stderr)
    if args.max_terminal_bl is not None:
        print(f"per-marker outlier cut: terminal bl > {args.max_terminal_bl} "
              f"subs/site (absolute)", file=sys.stderr)
    if args.max_terminal_bl_factor is not None:
        print(f"per-marker outlier cut: terminal bl > "
              f"{args.max_terminal_bl_factor}x marker median (relative)",
              file=sys.stderr)
    if args.max_internal_bl is not None:
        cap = args.max_internal_subtree_tips
        print(f"internal-branch cut: drop subtree below any internal branch "
              f"> {args.max_internal_bl} subs/site"
              + (f" (only if <= {cap} tips; bigger clades kept)" if cap else ""),
              file=sys.stderr)
    warn_subtree_tips = args.warn_subtree_tips

    if args.input:
        if not args.output:
            ap.error("--output required with --input")
        stats = prune_json(args.input, args.output, bad_tips,
                           args.max_terminal_bl, args.max_terminal_bl_factor,
                           args.max_internal_bl, args.max_internal_subtree_tips)
        print(stats)
        return

    if not args.outdir:
        ap.error("--outdir required with --indir")
    os.makedirs(args.outdir, exist_ok=True)
    jsons = sorted(glob.glob(os.path.join(args.indir, "*.json")))
    tasks = [(p, os.path.join(args.outdir, os.path.basename(p)), bad_tips,
              args.max_terminal_bl, args.max_terminal_bl_factor,
              args.max_internal_bl, args.max_internal_subtree_tips)
             for p in jsons]
    print(f"pruning {len(tasks)} JSONs with {args.workers} workers...", file=sys.stderr)

    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(_worker, tasks):
            results.append(r)
            if "error" in r:
                print(f"  ERROR {r['file']}: {r['error']}", file=sys.stderr)

    ok = [r for r in results if "error" not in r]
    err = [r for r in results if "error" in r]
    tot_removed = sum(r["tips_removed"] for r in ok)
    tot_kept = sum(r["tips_kept"] for r in ok)
    tot_collapsed = sum(r["nodes_collapsed"] for r in ok)
    tot_outliers = sum(r.get("outliers_flagged", 0) for r in ok)
    tot_internal = sum(r.get("internal_tips_removed", 0) for r in ok)
    all_subtrees = [(r["file"], node, bl, n, removed)
                    for r in ok
                    for node, bl, n, removed in r.get("long_subtrees", [])]
    n_removed_st = sum(1 for *_, removed in all_subtrees if removed)
    n_kept_st = sum(1 for *_, removed in all_subtrees if not removed)
    print(f"\ndone: {len(ok)} JSONs pruned, {len(err)} errors")
    print(f"  total tips removed:           {tot_removed}")
    print(f"  total tips kept:              {tot_kept}")
    print(f"  total nodes collapsed:        {tot_collapsed}")
    print(f"  per-marker terminal-bl outliers: {tot_outliers}")
    print(f"  long-internal-branch subtrees:   {n_removed_st} removed "
          f"({tot_internal} tips), {n_kept_st} kept (too big — flagged below)")
    if ok:
        zero = [r["file"] for r in ok if r["tips_removed"] == 0]
        if zero:
            print(f"  NOTE: {len(zero)} JSONs had 0 bad tips removed "
                  f"(none of the bad-tip IDs were present)")

    # Surface subtrees over the warn threshold (removed and kept) for review.
    big = [s for s in all_subtrees if s[3] > warn_subtree_tips]
    if big:
        print(f"\n  long-internal-branch subtrees with > {warn_subtree_tips} "
              f"tips:")
        for f, node, bl, n, removed in sorted(big, key=lambda x: -x[3]):
            tag = "REMOVED" if removed else "KEPT   "
            print(f"    [{tag}] {f:<16} {node:<18} branch={bl:8.3f}  {n} tips")

if __name__ == "__main__":
    main()
