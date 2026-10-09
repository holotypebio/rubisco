#!/usr/bin/env python3
"""Distance-thin one tree over a grid of epsilon, in a single O(n) pass per epsilon.

Method: MAX-DIAMETER SUBTREE COLLAPSE.
  Patristic distance d(a,b) = div(a) + div(b) - 2*div(LCA(a,b)), from the `div`
  node attribute already in the auspice JSON.
  Post-order gives, for every node v:
      h(v)    = max over leaves l in subtree(v) of d(v,l)
      diam(v) = max over leaf pairs in subtree(v) of d(.,.)
              = max( max_c diam(c), top-two of (bl(c) + h(c)) summed )
  Top-down from the root: at the FIRST (highest) node whose diam(v) <= eps,
  collapse the whole subtree to one representative. Otherwise recurse.
  => every cluster has patristic diameter <= eps, and is maximal (its parent
  exceeds eps). O(n) per epsilon, no pairwise scan, fully deterministic.

  Stage 2: the collapse alone does NOT give a pairwise guarantee -- two
  representatives on opposite sides of a cut can be closer than eps. A
  refinement loop then drops, deterministically, the lexicographically larger
  member of every conflicting pair until no kept pair is within eps. Each
  iteration is an O(n) up/down DP carrying (distance, name) of the nearest kept
  leaf, so the result IS a true eps-separated set, and `viol_below_eps` in the
  stats is the audited proof (it must be 0).

Representative within a cluster: prefer a leaf the SPECIES rule already keeps
(lexicographically smallest such); else the lexicographically smallest leaf name.
So the two artifacts agree wherever they can.

Also computes, per epsilon, each kept leaf's distance to its NEAREST OTHER kept
leaf (two-pass up/down DP, O(n)) so the guarantee can be checked rather than assumed.
"""
import sys, json, gzip, os, subprocess, pickle, collections

EPS = [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]
INF = float('inf')

def main():
    analysis, coll, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    dest = os.path.join(outdir, analysis + '.tsv.gz')
    if os.path.exists(dest) and os.path.getsize(dest) > 0: return 0
    p = subprocess.run(['aws', 's3', 'cp',
        f's3://pegasus-training-data/trajectories/{analysis}/auspice.json', '-'],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode != 0:
        sys.stderr.write(f'FAIL_DL\t{analysis}\n'); return 1
    tree = json.loads(p.stdout)['tree']
    if isinstance(tree, list): tree = tree[0]

    # --- flatten to arrays (iterative; these trees are deep) -----------------
    name = []; div = []; par = []; kids = []
    stack = [(tree, -1)]
    while stack:
        n, pi = stack.pop()
        i = len(name)
        name.append(n['name']); div.append(float(n.get('node_attrs', {}).get('div', 0.0) or 0.0))
        par.append(pi); kids.append([])
        if pi >= 0: kids[pi].append(i)
        for c in n.get('children', ()): stack.append((c, i))
    N = len(name)
    order = sorted(range(N), key=lambda i: -div[i])   # not a valid post-order
    # proper post-order via child-count peeling
    post = []; deg = [len(k) for k in kids]; ready = [i for i in range(N) if deg[i] == 0]
    while ready:
        i = ready.pop(); post.append(i)
        p_ = par[i]
        if p_ >= 0:
            deg[p_] -= 1
            if deg[p_] == 0: ready.append(p_)
    leaves = [i for i in range(N) if not kids[i]]
    leafset = set(leaves)
    bl = [0.0]*N
    for i in range(N):
        if par[i] >= 0: bl[i] = max(0.0, div[i] - div[par[i]])

    # --- species-rule keep set ---------------------------------------------
    kp = f'/mnt/raid/derep_bitvectors/keepsets/{coll}/{analysis}.txt.gz'
    spkeep = set()
    if os.path.exists(kp):
        with gzip.open(kp, 'rt') as fh: spkeep = set(l.strip() for l in fh if l.strip())

    # --- post-order h and diam ---------------------------------------------
    h = [0.0]*N; diam = [0.0]*N
    for v in post:
        if not kids[v]: h[v] = 0.0; diam[v] = 0.0; continue
        a = b = -INF; dm = 0.0
        for c in kids[v]:
            r = bl[c] + h[c]
            if r > a: a, b = r, a
            elif r > b: b = r
            if diam[c] > dm: dm = diam[c]
        h[v] = a if a > -INF else 0.0
        cross = (a + b) if b > -INF else 0.0
        diam[v] = max(dm, cross)

    rows = {l: [] for l in leaves}
    stats = {}
    for eps in EPS:
        # --- top-down collapse ---------------------------------------------
        kept = set(); stack = [post[-1]]
        while stack:
            v = stack.pop()
            if diam[v] <= eps:
                # collapse: gather this subtree's leaves
                sub = []; st2 = [v]
                while st2:
                    u = st2.pop()
                    if not kids[u]: sub.append(u)
                    else: st2.extend(kids[u])
                pref = [u for u in sub if name[u] in spkeep]
                kept.add(min(pref, key=lambda u: name[u]) if pref
                         else min(sub, key=lambda u: name[u]))
            else:
                for c in kids[v]: stack.append(c)
        # --- deterministic refinement to a TRUE eps-separated set -----------
        # up/down DP carrying (distance, leaf_name) of the nearest kept leaf.
        # A kept leaf is dropped only if its nearest kept neighbour is closer
        # than eps AND has a lexicographically smaller name -- so exactly one
        # member of each conflicting pair goes, and the choice is deterministic.
        BIG = (INF, '')
        def nearest(keptset):
            up = [BIG]*N
            for v in post:
                if not kids[v]:
                    up[v] = (0.0, name[v]) if v in keptset else BIG
                else:
                    best = BIG
                    for c in kids[v]:
                        d, nm = up[c]
                        if d < INF:
                            cand = (d + bl[c], nm)
                            if cand < best: best = cand
                    up[v] = best
            down = [BIG]*N
            for v in reversed(post):
                ks = kids[v]
                if not ks: continue
                vals = []
                for c in ks:
                    d, nm = up[c]
                    vals.append((d + bl[c], nm) if d < INF else BIG)
                a = b = BIG
                for x in vals:
                    if x < a: a, b = x, a
                    elif x < b: b = x
                for c, x in zip(ks, vals):
                    sib = b if x == a else a
                    best = down[v] if down[v] < sib else sib
                    down[c] = (best[0] + bl[c], best[1]) if best[0] < INF else BIG
            return down
        iters = 0
        while iters < 40:
            down = nearest(kept)
            drop = set()
            for l in kept:
                d, nm = down[l]
                if d < eps - 1e-12 and nm and nm < name[l]: drop.add(l)
            if not drop: break
            kept -= drop; iters += 1
        down = nearest(kept)
        viol = sum(1 for l in kept if down[l][0] < eps - 1e-12)
        nn = sorted(down[l][0] for l in kept if down[l][0] < INF)
        stats[str(eps)] = dict(n_keep=len(kept), n_leaves=len(leaves),
                               refine_iters=iters, viol_below_eps=viol,
                               nn_median=(nn[len(nn)//2] if nn else None))
        for l in leaves: rows[l].append(1 if l in kept else 0)

    with gzip.open(dest, 'wt') as fh:
        fh.write('leaf_name\tkeep_species\t' + '\t'.join('e' + str(e) for e in EPS) + '\n')
        for l in sorted(leaves, key=lambda u: name[u]):
            fh.write(name[l] + '\t' + ('1' if name[l] in spkeep else '0') + '\t' +
                     '\t'.join(map(str, rows[l])) + '\n')
    json.dump(stats, open(os.path.join(outdir, analysis + '.stats.json'), 'w'))
    print(f'{analysis}\t{len(leaves)}\t' + '\t'.join(str(stats[str(e)]["n_keep"]) for e in EPS))
    return 0

sys.exit(main())
