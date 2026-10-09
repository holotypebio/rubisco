> # ⛔ RETIRED 2026-09-17 — DO NOT ACT ON THIS FILE, AND DO NOT READ ITS DEFECT LETTERS
>
> This handover was written **2026-08-29**, before the September campaign. Everything it proposes
> has since been done, decided, or superseded. It is kept only as the record of what was known and
> planned at that moment.
>
> ⚠⚠ **Its defect lettering is INCOMPATIBLE with the current lettering and reading it will mislead
> you.** In this file, "defect A" is the aa-core **ACGT occupancy predicate** and "defect B" is the
> **codon-blind trimmer**. In current use (`CLAUDE.md`, `phylogenetic/docs/DEFECTS_ABC.md`) the
> letters mean:
>
> | letter | here (2026-08-29) | current |
> |---|---|---|
> | **A** | ACGT trim predicate on protein | `trim_path_gaps` drops a non-×3 column set (this file's **B**) |
> | **B** | codon-blind trimmer | TreeTime's imputed terminal flank (**not discussed in this file**) |
> | **C** | — | odb picks the wrong gene model (**not discussed in this file**) |
>
> The ACGT trim bug has no letter any more; it is `phylogenetic/docs/AA_TRIM_ACGT_BUG.md`.
>
> **Live replacements:** `CLAUDE.md` (current state and open items) ·
> `phylogenetic/docs/DEFECTS_ABC.md` (the three defects) · `DIARY.md` (what actually happened).

---

# NEXT STEPS — written 2026-08-29, end of the aa-trim / off-frame session

Two independent defects were found and characterised. **Nothing is deployed and nothing
is pushed.** This file is the handover: what exists, what is decided, what is not.

Background detail: `phylogenetic/docs/AA_TRIM_ACGT_BUG.md` (defect A),
`phylogenetic/docs/NT_FULL_FRAME_NOTES.md` + the 2026-08-29 entry in `CLAUDE.md`
(defect B). Build history: `DIARY.md`.

---


## ⚠ 2026-08-30 — THE OBJECTIVE CHANGES THE PRIORITIES

The user confirmed the trajectories serve **next-mutation prediction** (nucleotide-level,
position-wise). **It does not read codons.** Consequences:

- **The frame defect does not reach the objective.** Verified in code: the trimmer drops only
  columns where every node on the path is a gap, so no event is lost, Hamming is unchanged,
  and gap-as-predicted-outcome survives. The 76.2 % bac120 / ~87 % odb corruption figures
  measure a property nothing consumes.
- **The aa-core alphabet bug IS the one that matters** — the tree decides which parent→child
  transitions become training examples, so trees built on ~57 % of columns mean a different
  training set. This reverses the earlier "if only one thing, do the frame fix" advice.
- **Regenerating the 608 bac120 nt-core datasets is DROPPED.** They carry an independently
  inferred topology (not the aa-core tree), so the alphabet bug misses them, and the frame
  defect does not reach the objective. They look fit for purpose. The ~57 CPU-hour estimate
  stands but buys nothing.
- ✅ **ANSWERED 2026-08-30:** nt-full is **also for nucleotide work**; codons are a
  nice-to-have. **Amino-acid work is served by aa-core / aa-full.** ⇒ frame alone justifies
  no regeneration; the **aa-core rebuild is the priority** and fixes two channels at once:
  the protein reconstructions read directly by AA work (43.7 % of ancestral protein absent),
  and the topology under the odb nt-full trajectories (nt-full copies the aa-core tree).
  ⚠ Verified: all 14,014 published trajectory prefixes are nucleotide, **zero AA
  trajectories** — so "no training data affected by the alphabet bug" is true of
  trajectories only, never of the protein products.
- **Plan:** rebuild aa-core (odb-fungi 1,121, bac120 625; mammalia already done) → re-export
  downstream → regenerate the 13,395 odb nt-full trajectories once, with `codon_trim` on
  since it is free at that point → one registry rebuild at the end. bac120 nt-core 608: no
  action.

Memo rewritten 854 → 219 lines around this: `~/card/docs/JOINT_MEMO.md`
(full prior draft preserved at `docs/JOINT_MEMO_v1_long.md`).


## ✅ 2026-08-31 — bac120 aa-core REBUILT (not deployed)

**650 markers across all 5 phyla, +27.7 % alignment columns (50,292 recovered), in
`/mnt/raid/aacore_rebuild/wf_{phylum}`.** Nothing uploaded, nothing wired, nothing published.
Per-phylum table and the three resource traps: see the 2026-08-30/31 entry in `CLAUDE.md`.

**Decision confirmed by the user: analysis naming uses the `-xs`/`-sm`/`-md` tier suffixes**
(matching `tests/test_provenance.py`), so the registry rebuild targets the suffixed form.

**Next, in order:**
1. Decide whether to publish the 650 to Nextstrain **`bac120-aa-core/{phylum}/{marker}`**
   (⚠ NOT `bac120-aa/` — that 404s; phylum segment is short-form, e.g. `actino`) — this
   OVERWRITES what amino-acid work currently reads, and is the one-way step.
2. ⚠ The rebuild is a **superset** (+25 markers over the shipped 625). Decide whether the
   extras ship (they are new datasets, not corrections; quality checks out — median width 434
   vs 202 shipped, ~122k tips, clean on VFT first try).
3. Rebuild the provenance registry in the SAME window as any publish, so auspice and registry
   never disagree. `build_provenance.py` refuses to shrink → needs `--force` with the
   expected count computed in advance.
4. odb-fungi aa-core still NOT rebuilt, and ⚠ **not rebuildable from the archive** — the odb
   alignments tarball holds only the already-trimmed `aligned.fasta`; needs an hmmalign rerun
   from ingest markers, of which **959 of 1,122** survive at `~/odb/ingest/results/markers`.
5. 5 pseudomonadota + 3 bacillota markers remain unbuilt (RAxML parsimony spins at 248k tips).
   The fix is de-duplicating the alignment, not more wall time — `raxml_rescue_threads` is
   silently ignored at that scale.


## ✅ 2026-08-31 — bac120 aa-core PUBLISHED to Nextstrain

**650 corrected datasets live at `nextstrain.org/groups/trajectories-private/bac120-aa-core/{phylum}/{marker}`**
(⚠ `bac120-aa-core`, NOT `bac120-aa`; phylum segment is short-form: `cyano`/`bacter`/`actino`/
`bacillota`/`pseudo`). 649 uploads, 0 failures; verified by round-trip before the bulk run —
cyano/TIGR00006 root sequence went **237 → 309 residues**, the 23.5 % the ACGT predicate deleted.

**8 stale damaged datasets DELETED** (they could not be rebuilt and would otherwise have been an
undetectable mixture): `bacillota/TIGR00020|TIGR00362|TIGR00398`,
`pseudo/TIGR00194|TIGR00344|TIGR00459|TIGR00460|TIGR00928`. Live count is now exactly 650.
⚠ **Those 8 markers now have NO aa-core dataset published.** To restore them, de-duplicate the
alignment before tree building — RAxML parsimony spins single-threaded at 122k–248k tips and
`--threads N` is silently ignored at that scale.

**S3**: `bac120_aacore_fixed_{trees,auspice,alignments}_aug2026.tar.zst` +
`README_aacore_fixed_aug2026.md` in `archive/phylogenetic_backup/bac120/`. The damaged
`_jul2026` tarballs are retained alongside and were verified to match what was live.

### Decisions taken

- **Naming: tier suffixes `-xs`/`-sm`/`-md`** are canonical for bac120 analyses (matches
  `tests/test_provenance.py`).
- **aa-core stays UNLABELED and outside the provenance registry.** Its auspice carries no
  `node_id`/`train_test` — and never did; the previously shipped aa-core was identical. Labeling
  requires a `branches.tsv`, which only trajectory generation produces, and there are no aa-core
  trajectories. Decided 2026-08-31: leave it. Revisit only if something starts consuming aa-core
  through the registry.
- ⚠ **Registry rebuild is HELD, deliberately.** Two reasons: the July `labeled/` inputs are gone
  from `/mnt/raid/provenance_build` (a rebuild means re-labeling 14,009 analyses from auspice +
  `branches.tsv`), and the pending odb nt-full regeneration will move 13,395 collections'
  `node_id`s. Rebuild **once, after** that lands. ⚠ Correction to an earlier claim in this file:
  **the aa-core publish did NOT move any registry `node_id`** — the registry indexes trajectory
  analyses only, and all 14,014 published trajectory prefixes are nucleotide.
- **The naming mismatch is confirmed and still outstanding**: registry says
  `bac120-actinomycetota-PF00380.20`, configs say `…-sm`. 0 of the sampled registry analyses
  carry a tier suffix, so all 67.5 M bac120 records fail to join today.


## ⚠ 2026-08-31 — THE JOB IS NOT DONE: aa-full / nt-full still stand on damaged trees

Publishing corrected aa-core did **not** fix what is built on it. Verified live: bac120
nt-full's tree is tip-order-identical to the **damaged** aa-core (2,367 tips) and differs from
the corrected one (2,457 tips) — the fullcds pipeline copies the aa-core tree. Same on odb.

**Still on damaged topology:** `bac120-aa-full` (625), `bac120-nt-full` (530), and both odb
full collections. Their sequences are clean; only the topology is inherited.

**⇒ Remaining work = re-export everything downstream of aa-core, both projects.** This is also
the exact blocker on the card agent's config generator for the odb trajectory regeneration.

**In flight:** odb-fungi aa-core rebuild at `/mnt/raid/fungi_rebuild/wf_aa_fixed` (1,122
markers, full chain incl. hmmalign — the odb archive has no `aligned_raw`).

## State right now

| | |
|---|---|
| `~/bac120` | ✅ **PUSHED 2026-08-29** (`42f8f52`). Includes the fix. |
| `~/odb` | ✅ **PUSHED 2026-08-29** (`69da9dd`), after bac120. The Snakefile wiring. |
| `~/trajectories` | on `feat/divergence-truncation`, clean. Open PRs: **#1** (divergence truncation, ours, consequential), **#8** (tip-weights, now Trevor's), #6 (cutoff, not ours). |
| `/mnt/raid/odb/mammalia/wf_aa_fixed` | corrected odb-mammalia aa-core rebuild, 12,276 markers, 70 GB, **wired to nothing** |
| `/mnt/raid/odb/mammalia/wf_aa` | still canonical, still feeds aa-full / nt-full / the shipped trajectories |
| `backup/pre-squash` (bac120) | `d166969`, the pre-squash 16-commit history. Delete when satisfied. |

## The two defects, in one line each

**A — ACGT occupancy predicate on protein** (`trim_alignment.py`, symlinked bac120↔odb).
Destroys 42.7 % of odb-mammalia aa-core columns, 17.4 % odb-fungi, 5–44 % bac120.
**The damage that holds: 43.7 % of the ancestral protein is ABSENT**, 6.96 % of surviving
residues disagree. ⚠ Do **not** argue this with RF — withdrawn, see the doc.
**Fixed** (`--alphabet`), **pushed 2026-08-29**, only odb-mammalia rebuilt.

**B — codon-blind per-trajectory gap trimming** (`trim_path_gaps` / `trim_pair_gaps` in
`~/trajectories`). **Roughly half of published odb-mammalia-nt-full records and roughly
three fifths of odb-fungi-nt-full records are not a whole number of codons** — 13,395
datasets on S3, in the provenance registry. ⚠ Quote the verbal form,
not a point estimate. Two independent censuses per collection: mammalia 50.5 % (n=40) and
45.9 % (n=20) — **agreeing**, so the old 59.4 % is confirmed biased high; fungi 61.3 %
(n=40) vs 67.0 % (n=12) — overlapping once the better sd is used. The earlier 59.4 % /
66.2 % were 6-marker estimates and are superseded. **Both censuses agree there is no clean
subset** (mammalia 1 of 20 markers under 10 % off-frame, none under 5 %; fungi 0 of 12), so
triage is off the table. Detail: `~/card/docs/JOINT_MEMO.md`.
Fix exists (opt-in `codon_trim`, card agent's branch), **off by default**, **not merged**.

---

## Decisions waiting on a human

1. ~~**Push the fix?**~~ ✅ **DONE 2026-08-29** — bac120 `42f8f52` then odb `69da9dd`, in
   that order (odb's script is a symlink to bac120's absolute path, so odb-alone would make
   `--alphabet` unrecognised and fail every odb trim job). Verified post-push: NT default
   byte-identical to the old predicate, AA mode 17→12 columns where the old one gave 17→1,
   odb's symlink resolves and exposes the flag.
   ⚠ **This stops the defect RECURRING. It repairs nothing already built.**

2. **Rebuild odb-fungi aa-core (1,121) and/or bac120 aa-core (625)?** Neither is done.
   bac120 is the expensive one (up to 249k tips) and the least damaged at the large phyla,
   with no published exposure. odb-fungi is the better-value one.
3. **Regenerate the 13,395 published odb nt-full trajectory datasets?** This is defect B
   and it is existing training data, not a future risk.
4. **Set `codon_trim: true` in the nt-full configs?** bac120's exposure is *prospective*
   (PR #11 repointed the configs but nothing was regenerated — there are **zero**
   `bac120-nt-full` prefixes on S3), so the next regeneration reproduces the defect unless
   the flag is set.
5. **Wire `wf_aa_fixed` downstream?** aa-full, nt-full and the trajectories all still sit
   on `wf_aa`. Doing so perturbs `node_id` and the provenance registry.

⚠ **NEW 2026-08-29 — decision 6: the 608 published bac120 nt-core datasets are 62.9 %
off-frame** (stratified census, 40 markers, 10.0 M records, 0 of 40 under 10 %). This is the
**main bac120 production set** and it is worse than either odb collection. ⚠⚠ **`codon_trim`
does NOT fix it** — nt-core alignments are not codon-aware (MAFFT; only 10-37 % of gap runs
codon-clean), so there is no frame to preserve. The remedy is regenerating from **nt-full**
inputs, which strengthens the case for PR #11. Cost it separately: it changes the trees, so
it cannot be sequenced behind the aa-core rebuild to avoid a double regeneration.
✅ **Remedy demonstrated end-to-end 2026-08-29**: 3 cyano markers through nt-full +
`codon_trim` emit **0.00 %** off-frame (nt-core 62-82 % → 0.00 %), records well-formed and
none dropped. ⚠ nt-full **alone** is not enough (2 of 3 stay 61-75 %) — the two changes are
complements. What is still missing is a **cost estimate**, not a proof.

### ⚠ Ordering constraint (conditional)

If **both** remediations happen, **the aa-core rebuild must land first** — otherwise the
trajectories get regenerated twice, since new trees change internal node names and
therefore `node_id`. It binds **only if both happen**: `codon_trim` alone is a config flip
plus a regeneration with stable `node_id`s, and it is the cheaper, better-evidenced action.
**If only one thing is done, it should be defect B.**

### Registry facts that lower the apparent cost

- `node_id = sha256("{analysis}|{name}")`; registry is 116,788,906 records / 14,009 analyses.
- **67.5 M bac120 records (57.8 %) are ALREADY off-contract** after PR #10's tier rename, so
  they do not join today regardless.
- ⚠ `build_provenance.py` has a **refuse-to-shrink guard** — a rebuild producing fewer
  records than the shipped 116.8 M is **blocked** and needs `--force`. Surface this before
  a change window, not during one.

---

## Work split with the concurrent card-project agent

Agreed and confirmed by both sides. **Ours:** the `--alphabet` fix and its PRs to
bac120/odb, aa-core rebuild scope (bac120 625, odb-fungi 1,121), and everything
registry-side. **Theirs:** the `~/trajectories` repo and card end to end — the `codon_trim`
PR plus its no-op proof, and card's own collection. **Neither, until a human decides:** any
regeneration of published data, any push, any S3 write. Read-only on S3 for both.

**Joint write-up**, agreed structure, each drafting their own half. Our half's headings are
A1–A9: defect → severity gradient → ancestral evidence → the RF withdrawal (stated
explicitly so no reviewer re-derives it) → the fix and why its default matters →
remediation status → registry impact → the reproducibility finding → what is NOT known.
Agreed framing: remediating published data, two independent defects, one conditional
ordering constraint, and an explicit statement that **nobody has measured whether corrected
data changes model behaviour** — neither of us should imply it does.

---

## Traps that will bite whoever picks this up

- **Push bac120 before odb.** (Above. Worth repeating.)
- **Memory:** AA mode's `ancestral_trim_threshold: 0.001` is justified in a Snakefile
  comment by a 157→15 GB ancestral-memory drop **measured with the broken predicate**.
  Post-fix almost nothing is trimmed, so budget far closer to the untrimmed figure or the
  ancestral step OOMs.
- **Always wrap VeryFastTree in `timeout`.** A raw call with no cap clogged 90 cores for
  21 hours on the pathological tail. Production wraps it at 7200 s for exactly this reason.
- **Build trees at `tree=1` when reproducibility matters.** Multithreaded VFT is
  nondeterministic (RF 0.462 between replicate runs at threads=2), which is why **the
  shipped trees cannot be reproduced from their own inputs**. Cost is low: 12,276 markers
  in 8h34m with only 1.7 % needing a fallback.
- **Do not quote RF for defect A.** Random 5 % column loss moves these trees more (0.499)
  than the bug does at comparable magnitude (0.435). Use the ancestral numbers.
- **Watchers outlive what they watch.** Three separate `until <sentinel>; do sleep; done`
  loops survived the jobs they were polling, one for three days. Gate on the target process
  being alive, not only on a success sentinel.

## Loose ends

- **`PURIFYING_SELECTION_WARNING.md`** is still **untracked** in `~/bac120` — 181 lines,
  written 2026-07-31, argues bac120/odb are ~68 % synonymous in observed fixations and so a
  poor proxy for *adaptive* evolution. Substantive, unreferenced, one `git clean` from gone.
  Decide whether to commit it.
- ⚠⚠ **`/mnt/raid/traj_mammalia` — DO NOT DELETE.** Previously flagged here as reclaimable;
  that was wrong. The card agent found it holds the **only surviving record of how the 12,274
  published odb-mammalia-nt-full datasets were produced** — `defaults/odb-mammalia-nt-full.yaml`
  plus `gen_mammalia_config.py` and the run/upload scripts, all **untracked**, one `git clean`
  from gone. Rescued to branch `odb-nt-full-regen` (`e11d78b`) but the worktree stays.
  ⚠ No fungi equivalent exists anywhere on disk.
- **PR #1 `feat/divergence-truncation`** is still open and still the consequential one:
  `main` has **no** divergence truncation, yet every production forwards dataset relies on it.
- **`card/phylogenetic/scripts/trim_alignment.py`** is a symlink with no caller — delete it
  so nobody wires it up by accident.
- **`backup/pre-squash`** in bac120 can be deleted once the squashed history is accepted.

---

## Appendix — agreed headings for our half of the joint write-up

Sent to the card agent 2026-08-29 and confirmed; they are drafting a matching B1–B*.
⚠ The commit hashes below were rewritten by the later squash — the fix is now
`e6a9a29` in bac120 (was `217edb7` + `cb1ab53`); odb `69da9dd` is unchanged.

- **A1. The defect** — an ACGT occupancy predicate applied to protein alignments. One line
  in `trim_alignment.py`; odb symlinks bac120's copy, so both projects share it. Scope:
  **aa-core only**. NT-core is correct by luck; aa-full and nt-full are clean via
  `fullcds/trim_floor.py`.
- **A2. Severity is predicted by per-marker tip count, not taxonomy.** Exact censuses:
  odb-mammalia 42.7 % of columns destroyed (all 12,276), odb-fungi 17.4 % (all 1,121),
  bac120 5–44 % by phylum. Zero markers unaffected anywhere. Five points across two
  projects, so it predicts exposure for any future collection.
- **A3. What the damage IS: the ancestral sequences.** 43.7 % of ancestral protein absent;
  6.96 % of surviving residues disagree. Direct, needs no control, lands where the data is
  consumed.
- **A4. What the damage is NOT: a topology claim — explicitly withdrawn.** Random 5 %
  column loss moves these trees more (RF 0.499) than the bug does at comparable magnitude
  (0.435). RF ~0.5 is baseline for per-marker trees this under-determined. Stated
  explicitly so no reviewer re-derives a claim we retracted.
- **A5. The fix and why its default matters.** `--alphabet {nt,aa}`; default `nt` is
  byte-identical to the old behaviour, because a blind predicate swap makes `N` count as
  occupied and silently changes NT-core.
- **A6. Remediation status and per-collection cost.** odb-mammalia rebuilt
  (`wf_aa_fixed`, tree=1, 8h34m, 3.1 M columns recovered) and wired to nothing.
  NOT rebuilt: bac120 625, odb-fungi 1,121.
- **A7. Provenance-registry impact.** `node_id = sha256("{analysis}|{name}")`; internal node
  names move when topology moves. 67.5 M bac120 records already off-contract after PR #10's
  tier rename. The refuse-to-shrink guard needs `--force`. Argues for one change window.
- **A8. Independent finding: the shipped trees are not reproducible.** Production builds at
  `tree=2`; VeryFastTree is nondeterministic there (RF 0.462 vs 0.000 at tree=1). Unrelated
  to either defect; defeats checksum audits.
- **A9. What is NOT known on our side.** odb-fungi's ancestral *disagreement* rate (its
  truncation is known exactly from the column census, ~17 % absent; the disagreement half
  needs the rebuild). bac120 aa-core rebuild cost at 122k–249k tips. And jointly: **nobody
  has measured whether corrected data changes model behaviour** — say so plainly.

Agreed addition to the shared skeleton: state up front that the two defects were found by
different agents from different projects and **each was independently reproduced by the
other**, since that is the reason to trust the numbers.
