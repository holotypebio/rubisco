# nt-full vs nt-core: frame, stop codons, and where the breakage comes from

Moved out of `CLAUDE.md` on 2026-08-29 to keep that file loadable. This is the
detailed record behind PR #11 (bac120 configs -> bac120-nt-full, **merged
2026-08-09**) and the counting-unit warnings that go with it.

⚠ Read alongside `phylogenetic/docs/ANCESTRAL_ASR_NOTES.md` (the NT
nonsense/frameshift audit) and the 2026-08-29 entry in `CLAUDE.md` (the published
odb nt-full trajectories measured at 59-66% off-frame).

## Trevor's plan — replace bac120 with bac120-nt-full everywhere (PR #11) + DELETE the old S3 trajectory data
**Trevor's message (verbatim intent, received 2026-08-06):** he is trialling bac120 data with **contour**, and
found the **bac120-nt-full phylogenies far better than the original bac120 (nt-core) ones on frame and stop
codons**. Plan: (1) swap the old bac120 Nextstrain URLs out of the trajectories configs and **fully replace
them with bac120-nt-full URLs** — done in **PR #11** (`bac120-nt-full` → main, 14 files, +2115/-2159, ⚠ **MERGED 2026-08-09**,
"Switch bac120 configs to frame-respecting bac120-nt-full data"); (2) do the **same swap for other configs**;
(3) **delete the original bac120 S3 trajectory data**, reasoning that keeping both risks **train/test
contamination** and that nt-full is *strictly better*. **He explicitly asked for opinions**, and had NOT yet
done the S3 swap — planned for the following day. He also noted two ingest fixes he made: handling **branches
that completely lack a `mutations` attr**, and **naming the unnamed root node `NODE_0000000`**.
- ⚠ **His `mutations`-attr fix DUPLICATES our PR #9's `alignment.py` `.get('mutations', {})` guard** — same
  bug, two fixes. Reconcile before merging #9 or one will conflict/regress the other.
- ⚠ **`NODE_0000000` root renaming changes `node_id`** (`sha256("{analysis}|{name}")` includes the node name),
  so it perturbs the provenance registry on top of the #10 key rename. Compounding, not independent.
- ⚠ **Marker-coverage go/no-go for PR #11:** bac120 nt-full produced **625** exported markers but only
  **530 went to Nextstrain — 95 oversize ones went to S3 instead** (`phylogenetic_backup/bac120/
  nt_full_oversize/{phylum}/`). The old bac120 trajectory set covers **608** markers. A Nextstrain-URL-only
  swap therefore risks **losing up to ~95 markers** of training data. Must be checked against #11's actual
  per-phylum entry counts.
- ⚠ **The swap changes the TREE, not just the sequences.** nt-full is the codon back-translation of the
  aa-full protein alignment and therefore **sits on the aa-core topology**; the original bac120 NT production
  trees were built from nucleotide alignments (an *independent* topology — odb measured RF 0.587 nt-core vs
  aa-core; bac120 aa-vs-NT shared only 67–80% of bipartitions). So "strictly better" is true for frame/stops
  but is **not** a pure improvement — it is also a different phylogeny.
- ⚠ **On deletion:** the old bac120 trajectories are the only artifact tied to the **67.5M bac120 provenance
  records**; deleting them strands that half of `provenance.ndjson.zst` (already off-contract after #10).
  Train/test-contamination concern is legitimate (same genomes, per-analysis splits → a genome can be train in
  one dataset and test in the other), but deletion is irreversible and only *some* phyla have a
  `trajectories_backup/` tarball. **Recommend: archive to `s3://pegasus-rayan/archive/` before deleting, and
  do the registry rebuild in the same change window.** Good news: the **derep weight table still applies
  unchanged** (it is genome-keyed, and nt-full covers the same genomes), and nt-full auspice was already
  `prune_bad_tips.py`-pruned on 2026-07-03, so the long-branch QC carries over.
- **VERIFICATION DONE (2026-08-06, agent, read-only; method reproduces PR #11's indel counts exactly, so
  same metric). PR #11's ARITHMETIC IS CORRECT — but "strictly better" is NOT supported, for five reasons:**
  1. **⚠⚠ THE BENEFIT DOES NOT REACH THE TRAINING RECORDS — the single most important finding.**
     `trajectory.py::trim_path_gaps` (and `pairwise_trajectory.py::trim_pair_gaps`) drop, **per trajectory**,
     every column where all nodes on that path are `-`/`N` — an arbitrary, generally non-×3 column set,
     including interior ones (verified by reading the code). That **destroys the codon phase nt-full
     establishes.** Measured by running the REAL pipeline on real data: actino PF00380.20 (PR's headline
     marker) is **0.02 % out of frame at the alignment stage → 42.02 % in the EMITTED records**
     (2.32 M records / 47,718 trajectories). On cyano PF00380.20 **nt-full is WORSE than nt-core after
     trimming (50.07 % vs 34.40 %)**. PR #11 verified "on the real `alignment.py` output", which is the
     PRE-trim stage — not what lands in the shards. **Fix the trimmers to drop whole codons only, then
     re-measure**; expected emitted rate then ≈ the alignment-level rate (~0.2 %).
  2. **The causal story is wrong: ancestral reconstruction never was the culprit.** Source CDS
     `sequences.fasta` = **0.00–0.01 %** affected and 100 % ×3; the entire effect appears at the **nt MSA +
     column-trim** step; observed leaf rows are affected at *exactly* the reconstruction rate (24.92 vs
     24.93 %; 98.02 vs 98.02 %) and **internal nodes are consistently CLEANER than tips** (22.80 vs 24.93;
     87.97 vs 98.02). Confirms `ANCESTRAL_ASR_NOTES.md`. Also: pseudo PF00410.20's headline 98 % collapses to
     **1.28 %** once gaps are stripped — it is a property of the alignment coordinate system, not the sequence.
  3. **nt-full is not uniformly clean** — the "~0.4 %" is a two-marker result. Full 123-marker cyano sweep:
     median **3.75 % tips / 5.24 % internal**, but **44 of 119 markers still have >10 % of internal nodes
     flagged**, worst TIGR00468 at **88 %** (caused by single-base gaps at the 5′ end of the exported nt-full
     root sequence — TreeTime's per-site gap inference breaks phase locally even on a codon-phased alignment).
     bacteroidota worse (~13 %/17 % median, worst 65 %). What IS uniformly better: **severity** — stops per
     affected sequence median **11.1 → 1.06**; frameshifting indel events 92 % → 16–28 %; and 625/625 nt-full
     alignment widths are ×3 vs **82/123 cyano nt-core NOT ×3**.
  4. **Node-level vs trajectory-level differ by 2–34×**, and where the root is flagged trajectory
     contamination is 100 % by construction (nt-core cyano PF00380.20 + TIGR00006, pseudo PF00410.20 all have
     flagged roots → 100 %). Divergence truncation removes almost nothing. Reconciles with the prior audit's
     "<1 % of nodes": that counted Sanjay's stricter hard flags; PR #11's "any internal stop in frame 0" is
     the broader ~58 % complement. **Both are right; always quote the metric definition.**
  5. **The swap changes the TREE and costs internal nodes.** Verified: nt-full topology is **byte-identical to
     aa-core** (RF_norm 0.000). nt-core vs nt-full **RF_norm 0.445–0.672** (49–58 % shared bipartitions —
     consistent with odb's 0.587; the old "67–80 % shared" used a different normalisation). And aa-core is
     markedly **less resolved**: actino PF00380.20 internal nodes **24,706 → 9,480 (−62 %)**. Since ancestral
     nodes *are* the forwards records, that is a direct cut in per-tree training content.
- **⚠ COVERAGE — 87 of the 136 "dropped" markers did NOT need to be dropped.** PR #11 config counts verified:
  599 → 530 entries, **−136 markers / +67**, with **pseudo collapsing 108 → 29** (≈ **−36 % of all forwards
  trajectories**, ~50.9 M → ~32.8 M). But **87 of the 98 dropped pseudo markers DO have nt-full data** — they
  are the oversize exports sitting in `s3://pegasus-rayan/archive/phylogenetic_backup/bac120/
  nt_full_oversize/pseudo/` (94 files) instead of Nextstrain. Only **49 markers are genuinely absent**
  (11 pseudo + 6 actino + 32 bacillota). Publish those 94 (or point configs at S3) and most of the loss goes away.
- **RECOMMENDED ORDER (what to tell Trevor): do NOT delete the nt-core S3 data yet.** (a) make
  `trim_path_gaps`/`trim_pair_gaps` codon-aware and re-measure the *emitted* records — otherwise the swap
  trades one out-of-frame corpus for another; (b) publish the 94 oversize nt-full datasets so pseudo coverage
  is restored; (c) then reassess deletion — and archive to `s3://pegasus-rayan/archive/` first regardless,
  since nt-core carries an independently-inferred NT topology that nt-full does not reproduce.
- **WHERE THE FRAME BREAKAGE COMES FROM — decomposed (2026-08-06, same agent, stage-by-stage):**
  > **In nt-core, 93–100 % of the frame breakage is already present in TreeTime's INPUT — the nucleotide
  > MAFFT alignment, of which only 10–37 % of gap runs are codon-clean — and 0–7 % is added by ancestral
  > inference. In nt-full it is the reverse: the alignment is codon-phased by construction and ~100 % of the
  > residual comes from ancestral inference, specifically from non-×3 gap runs in the INFERRED ROOT.**
  > Unit throughout: % of sequences carrying ≥1 internal stop.
  - **nt-core stage table** (% sequences flagged): source CDS **0.00 %** → **MAFFT MSA 54–100 %** → +0.001-trim
    → TreeTime. MAFFT has no codon model: only **10.0–37.0 %** of its gap runs are codon-clean (length ×3 AND
    start on a boundary); **length-1 gap runs are among the most frequent** (4,450 in cyano PF00380.20; 25,977
    in a 3,000-row actino sample). **The nucleotide MSA is the whole story.**
  - **Column trimming is a secondary term and usually a net IMPROVER** (−45 to +14 points; net negative in 4 of
    6 measurable markers) — dropping a rare non-×3 insertion column often *restores* phase for rows that
    lacked it. It does break the global width (×3 → mod3 ≠ 0) and leaves **6.98 %** of actino rows with a
    non-×3 ungapped length, but it is not the driver.
  - **TreeTime adds 0.0 to +6.8 points in nt-core**, paired same-taxon; direction is *always* clean→bad, never
    bad→clean. Counter-intuitively nt-core carries **10–270× MORE gap mutations** than nt-full (actino
    PF00380.20: **51.75 %** of all 443,112 branch mutations involve a gap) — but suppressing every one of them
    barely moves the rate (24.93 → 22.71), because the sequences were **already out of frame before TreeTime
    ran**. Gap mutations are uniform across codon positions in BOTH datasets — TreeTime's gap inference is
    codon-blind either way; it just has far less to work with when the input is already broken.
  - **Within nt-full's residual, the ROOT channel dominates, not branch mutations.** 123-marker cyano sweep:
    markers whose **inferred root is itself flagged** → median **50.72 %** of internal nodes flagged; root
    clean → median **5.19 %**. Root has ≥1 non-×3 gap run (63/74) → median 8.78 %; all root runs ×3 (11/74) →
    3.30 %. Suppressing *branch* gap-mutations changes the internal rate by a median of only **−0.45 points**
    and makes it **worse in 19 of 74 markers** (branch gap-muts are net phase-*repairing* the root).
    ⇒ **The targeted fix is to force TreeTime's inferred ROOT gaps to whole codons.**
- **⚠ COUNTING UNITS — the same marker is "24.93 % of sequences" AND "0.041 % of bases" (~600× apart).**
  Never quote a rate without its denominator. For nt-core actino PF00380.20 (PR #11's headline marker):
  | unit | value |
  |---|---|
  | per **sequence** (tips) — *the unit PR #11 uses* | **24.93 %** of 53,229 |
  | per **codon** | 0.132 % of 12.9 M scored codons |
  | per **aligned base** | **0.041 %** of 123.9 M bases |
  | per **indel event** | 142,287 events, 91.85 % not ×3 (**an event = one contiguous gap-state run on ONE branch; a 7-base deletion is 1 event, not 7**) |
  | per **indel base** | 229,298 base changes, 81.13 % in non-×3 events, mean event length **1.61 bases** |
  | severity | **77 %** of affected sequences carry exactly **1** stop (max 8) |
  Stop percentages are **per-sequence and BINARY** — 30 stops counts the same as 1. pseudo PF00410.20 for
  comparison: 98.02 % of sequences but **1.245 %** of aligned bases.
- **PR #11 REVISED (2026-08-09) — Trevor added tip QC: `scripts/prune_tree.py`, now 15 files** (was 5,
  config-only). Cuts tips/clades whose **per-branch divergence (`child.div − parent.div`) > 1.0**, guarded by
  **`max_outlier_clade_size: 20`** so large divergent lineages are kept; removes them from alignment,
  branches, trajectories, metadata AND labeled auspice. Opt-in per analysis
  (`max_branch_divergence` / `max_outlier_clade_size`, per-analysis or top-level).
  - **"Didn't we already do this?" — YES, but with a DIFFERENT metric, and it is complementary, not redundant:**
    | | ours (`make_exclude.py` + `prune_bad_tips.py`, May 2026) | Trevor's `prune_tree.py` |
    |---|---|---|
    | metric | terminal branch length > **50× the marker median** (relative) | per-branch div > **1.0** (absolute) |
    | scope | terminal branches only | any branch + subtree-size guard |
    | evidence | consensus across **≥50 markers** | per-marker, per-branch |
    | applied | upstream on auspice, **bac120 repo** | inside the trajectories pipeline |
    ⚠ **The production auspice are ALREADY bad-tip-pruned** (both the NT regen and the 2026-07-03 nt-full
    export), so his pass is a SECOND pass over trees the 2,039 listed tips have already left.
    His **clade-size guard is an improvement on ours** — we had nothing protecting divergent lineages.
  - **✅ MEASURED (2026-08-09, 342 markers, simulating the exact prune incl. the guard): the 1.0 threshold is
    SAFE — conservative, not dangerous.** I had initially warned it would repeat the odb flat-threshold
    disaster (marker 100952 gutted to 3 tips by a flat `div>20`); **that warning was WRONG for bac120** —
    odb fungal trees are deep/saturated, bac120 trees are shallow, exactly as the 2026-07-03 scan already said.
    | dataset | median per-branch div | p99 | median tips lost | max | markers losing >5 % |
    |---|---|---|---|---|---|
    | nt-core cyano (119 mk) | **0.00415** | 0.30–0.55 | **0.37 %** | 1.72 % | **0** |
    | nt-full cyano (119 mk) | **0.00055** | 0.32–0.60 | **0.25 %** | 1.49 % | **0** |
    | nt-full pseudo (104 mk) | **~0.00000** | 0.10–0.30 | **0.03 %** | 13.46 % | **1** |
    The threshold sits **~240–1800× above a typical branch**; even the p99 branch is well under 1.0, so it
    only reaches genuine outliers (max branch divs 2–12). For scale, **our own bad-tips QC removed ~3.8 % of
    cyano genomes — an order of magnitude more aggressive.**
  - **One genuine flag: pseudo `PF00687.22` loses 13.46 %** (35 of 260 tips) — its **p99 is 1.002**, sitting
    exactly on the threshold, with median branch div 0.0249 (~50× the phylum norm). That is the
    absolute-vs-relative pathology, but it is **1 marker in 104 and a small one**. Worth a per-marker log line
    so such a case surfaces; not worth redesigning the threshold.
  - **The guard is doing real work:** pseudo TIGR00362 has **230 branches over threshold but only 163 cut —
    67 blocked** by the ≤20-tip guard. That is what makes a flat threshold viable here.
  - ⚠ **Naming collision: `1.0` now means two unrelated things in bac120 configs.** PR #1's
    `--max-divergence 1.0` = *cumulative* divergence from the tip backwards (trajectory truncation depth);
    PR #11's `max_branch_divergence: 1.0` = a *single-branch* cut threshold. Rename one.
  - ⚠ **PR #11 now OVERLAPS all four of our PRs** (grew from 5 config files to 15): it touches `Snakefile`,
    `branches.py`, `trajectory.py`, `alignment.py`, `label_auspice_json.py`. Ours touch `trajectory.py`
    (#7/#8/#1), `Snakefile`+`branches.py` (#8/#1), `alignment.py`+`label_auspice_json.py` (#9). The clean
    test-merges from 2026-08-06 are **no longer valid** — re-test before landing anything. His `alignment.py`
    change is almost certainly the missing-`mutations`-attr fix = **duplicate of our #9 guard**.
  - Measurement script: `/tmp/claude-.../scratchpad/divcheck.py` (disposable; re-derivable from the auspice).
- **SAME UNIT TABLE FOR nt-full — and it cuts BOTH ways (2026-08-06):**
  - **⚠ At the alignment/auspice stage PR #11 UNDERSELLS nt-full**, because per-sequence is the *least*
    flattering unit for it. actino PF00380.20: per sequence 24.93 % → **0.02 %** (1,247×), per codon
    0.1321 % → **0.0001 %** (~1,300×), premature stops **17,069 → 10**. Across all six markers nt-full's
    affected sequences carry mean **1.00–1.49** stops (max 1–3) vs nt-core's **1.01–11.83** (max ≥20).
    On content units nt-full is **6–1,300× cleaner** — invisible in the per-sequence number.
    The clearest case is **cyano TIGR00468**: per sequence the two look comparable (**100 % vs 87.66 %**),
    but per codon nt-full is **10× cleaner** (3.28 % → 0.335 %) and carries **1 stop per affected sequence
    vs ~12**. Quoting per-sequence alone hides nt-full's real advantage.
  - **⚠⚠ At the EMITTED-record stage the 1,300× collapses to 1.9×.** Real pipeline, seed 42, forwards train:
    | marker | nt-core: % recs / % codons / median stops | nt-full: % recs / % codons / median stops |
    |---|---|---|
    | **actino PF00380.20** | 62.07 % / 0.726 % / 2 | **42.02 % / 0.390 % / 1** |
    | cyano PF00380.20 | 34.40 % / 1.928 % / 8 | **50.07 % / 2.393 % / 6** ← *worse* |
    | cyano PF00410.20 | 99.69 % / 6.208 % / 9 | 49.93 % / 1.907 % / 5 |
    | cyano TIGR00006 | 98.80 % / 6.136 % / 22 | **97.65 % / 7.317 % / 28** ← *worse* |
    | cyano TIGR03625 | 88.30 % / 4.007 % / 11 | **88.26 % / 4.976 % / 15** ← *worse* |
    nt-full is **worse than nt-core on 3 of 4 cyano markers per codon**, better on the PR's own actino marker
    by only ~1.9×. **Mechanism confirmed:** % of trajectories whose emitted length is ×3 collapses to
    **4–73 %**, and within an affected trajectory **65–100 % of its records are affected** — path-wide and
    correlated, the signature of one arbitrary column-set deletion per trajectory, not scattered biology.
  - **Answer to "is 42 % of records mild or severe?"** For actino nt-full it is **mild** — 42 % of records but
    only **0.39 % of codons**, median **1** stop, 58 % of affected records carrying exactly one (≈ one bad
    codon in a ~500-codon record). But on cyano it is **severe**: 1.9–7.3 % of codons, median **5–28** stops
    per affected record. So "mild" does not generalise.
  - **⇒ The codon-aware trimmer fix is what UNLOCKS nt-full's value, not a nicety.** Fixing
    `trim_path_gaps`/`trim_pair_gaps` to drop whole codons should take emitted nt-full from 0.39–7.3 % bad
    codons down to roughly its alignment-stage rate (**0.0001–0.33 %**). Until then the swap buys ~1.9× on one
    marker and is negative on three — **the enormous win lives entirely upstream of the step that discards it.**
  - ⚠ Caveat on the actino nt-core emitted row: built from synthesized pipeline inputs (no local nt-core
    auspice for actino), **validated on cyano as byte-identical to `alignment.py`/`branches.py` output**, but
    the train/test split differs (47,901 vs 47,718 trajectories) so the two actino rows are not an identical
    split. nt-core severity medians come from a histogram capped at 20 → those medians are **floors**.
- **⚠ Weakest cell in the table:** nt-full's "~0 % from alignment" is **inferred from construction** (codon
  back-translation + all 625 widths ×3), NOT directly measured — the nt-full observed alignment is not in the
  auspice tarballs, has no S3 alignment tarball, and `/mnt/raid/{bac120_ntfull,fullcds_rebuild}` are gone.
  Also: pseudo's pre-trim alignment could not be extracted, so the MAFFT-vs-trim split rests on cyano (5
  markers, all 3 stages) + actino (2 stages).
- **Disk:** the audit created `/data/frameaudit/` (**39 GB, reclaimable**). Note `/data/actino_nt.tar.zst` and
  `/data/bac120_aacore_alignments_jul2026.tar.zst` are **already gone** from local disk (re-pull from S3 if needed).

