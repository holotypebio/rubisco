# Publishing operations — invariants and where the scripts live

Applies to both `~/bac120` and `~/odb`. Written after the Aug/Sep 2026 aa-core remediation, in
which **most of the wall-clock cost was not compute — it was re-runs caused by the traps below.**
Each one is stated with what it actually cost, because that is what makes them stick.

## Where the campaign scripts are, and why they are not in this repo

    s3://pegasus-rayan/archive/code/campaign_ops_sep2026.tar.gz     19 publish/delete/archive scripts
    s3://pegasus-rayan/archive/code/drivers_sep2026.tar.gz          config generators + run drivers
    s3://pegasus-rayan/archive/code/code_and_configs_sep2026.tar.gz odb-side configs
    s3://pegasus-rayan/archive/build_records/code/                  integrate/trunc-codon (git bundle)

Those 19 scripts are **one-shot** — 36-83 lines each, hardcoded to workspaces that have since been
reclaimed. Committing them would put permanently-broken paths in the repo. They are archived so the
*record* survives; the reusable content is this document.

⚠ The one exception worth knowing: `publish_trajectories.sh` in that tarball is the **corrected**
version (2026-09-07). An earlier copy of the same tarball shipped it with the `ls` bug in §4.

## 1. Use `upload-to-s3.py`. Do not hand-roll a per-prefix sync.

`upload-to-s3.py` (trajectories repo) uploads **root-level files** as well as per-analysis
directories — it has an explicit branch for it. A custom `aws s3 sync` loop over analysis
directories never touches the collection root, so it silently skips `results/summary.json`.

⚠ `summary.json` is the **build record** — `git_commit`, `num_tips`, `path_depth` per analysis. It
is written once at emit time, is **not reconstructible from the output**, and lives only in the
build workspace, which is what gets reclaimed when disk runs short.

**Cost: bac120's and September odb-fungi's build records are gone permanently.** Two of four
published collections have no record of which commit produced them.

## 2. The Nextstrain 413 limit is on the GZIPPED body, not the file size.

    bac120 pseudo TIGR01632   67.6 MB raw ->  2.4 MB gzip  -> uploads
    odb-fungi 1168888at4751   64.6 MB raw -> 21.6 MB gzip  -> 413

A *smaller* raw file was rejected while a *larger* one succeeded: bac120 auspice compresses ~25x,
fungi only ~3x. Threshold bracketed at gzip **16.37 MB OK / 19.71 MB 413**.

**Gate on the gzipped size, never `stat -c%s`.** Cost: a 71 MB raw gate diverted **199 of 202**
bac120 datasets to S3-only that would have uploaded fine, leaving their damaged predecessors live
and requiring a second pass.

⚠⚠ **CORRECTED 2026-09-16 — the ceiling is EXACTLY 20,000,000 BYTES of gzipped body, and the
"16.37 MB OK / 19.71 MB 413" bracketing above no longer holds.** Bisected with padded valid datasets
(a 413 is non-destructive): **19,998,998 OK / 20,000,998 → 413**. Two intermediate figures in the
history of this file were both wrong — "~16 MB" understated it by 25 %, and "bounded below at
19.75 MB" (the largest successful upload observed over 56,032 uploads, `odb-fungi/3482729at4751`)
was a lower bound only. A conservative 16 MB gate is not merely cautious: on 2026-09-15 it skipped
11 bac120 nt-core pseudo datasets **that were already live above it**, i.e. it would have left
broken exactly the files it was meant to protect.

⚠ **Gate with a byte-exact replica of the CLI's own compressor, NOT `gzip -c`.**
`nextstrain remote upload` gzips the body itself via `GzipCompressingReader` =
`zlib.compressobj(wbits=16+MAX_WBITS, memLevel=9)`, which is **~2 KB smaller** than `gzip -c` at
this size. That difference decides datasets sitting within a few KB of 20,000,000.

**Headroom is very unevenly distributed** (gzipped MB, measured over the whole estate):
odb-mammalia max **10.66** (p95 ≤ 2.51 — 88 % of the estate, trivially safe); bac120 max **15.96**;
**odb-fungi is the constraint** — `odb-fungi-nt-full` p95 **15.82**, 66 datasets > 15 MB, max 19.61;
`odb-fungi-aa-full` 40 datasets > 15 MB. Size any future *addition* to these files against fungi's
upper decile, not bac120's. And **gate at runtime, never estimate**: the 2026-09-16 aa-mutation
addition grew datasets by a median 1.263×, p95 1.449×, max 1.529× — too variable to predict
per dataset.

## 3. Dataset paths differ per project AND per representation.

Full table in `NEXTSTRAIN_DATASET_PATHS.md`. The trap in one line: bac120 paths are
**phylum-scoped with short-form phylum** (`bac120-nt-full/actino/TIGR00006`), odb paths are
**flat**, and bac120 **nt-core** uses a third convention (long-form phylum + size tier,
`bac120/actinomycetota-sm/…`).

⚠ bac120 marker names **collide across phyla** — `PF00380.20` exists in all five. A flat bac120
path makes each phylum overwrite the last. Cost: **267 junk datasets** created and deleted.

**How it was caught, which generalises: a count that collapses under `sort -u` is a naming
collision.** 650 datasets reported as 167 unique names. A set comparison with a wrong denominator
reports `stale=0` and looks reassuring while being meaningless.

## 4. Count local files with `find -type f`, not `ls`.

Every trajectory prefix carries `.trajectories.done` and `.pairwise.done`. `ls` hides dotfiles;
`aws s3 ls --recursive` counts them. Comparing the two makes remote-minus-local a constant +2.

**Cost: a verifier reported all 13,945 prefixes failed on a run that had fully succeeded.** Use
`find -type f` rather than `ls -A` so it stays correct if a prefix ever gains a subdirectory.

⚠ **A uniform delta is an accounting bug; a varying one is data loss.** That distinction is what
resolved it, and it is the first thing to check when local and remote counts disagree.

## 5. Gate waiters on the process, never on a sentinel file.

`until [ -f "$sentinel" ]` where only a *successful* run writes the sentinel will wait forever on a
job that died. Use `while kill -0 "$PID" 2>/dev/null; do sleep N; done` with the PID captured at
launch.

⚠ **Never hand-create a sentinel to release a gate.** Cost: doing so let a still-draining upload
loop re-publish **7 of 9 prefixes behind their own deletion**. Caught only because a second party
treated S3 as source of truth and got a count that disagreed.

⚠ Related, same family: `pgrep -f '<pattern>'` inside a wait loop **matches its own command line**
and never returns. `pkill -f` self-kills the launching shell. Kill and poll by explicit PID only.

## 6. Never read a listing while it is still being written.

`aws s3 ls --recursive > f` then reading `f` from another shell gives a **truncated prefix of the
real answer** — silently, with no error. Cost: a listing read at 138,000 lines covered 10,741 of
14,178 prefixes and stopped mid-collection. It would have supported the correct conclusion for the
wrong reason. Write a `.done` marker *after* the command exits, or gate on the PID.

## 7. `branches.tsv` must be REBUILT, never adopted.

Before `5c1a524`, `--max-divergence` was **silently inert** when `branches.tsv` had no `div`
column: every cumulative divergence parsed as 0.0, nothing truncated, and the run reported success.
**That is exactly how odb-fungi shipped untruncated.** Never reuse a `branches.tsv` from a cache,
from S3, or from a copied workspace.

## 8. Verify by streaming the artifact back, not by exit code.

For any archive or large upload: stream it back from S3 and **count its members / records**. An
exit code of 0 says the transfer completed, not that the content is what you think.
⚠ And order the steps **back up → verify → reclaim**, never reclaim-then-back-up. One backup script
here waited on the wrong chain and would have archived a collection *after* its 1.27 TB was freed.

## 9. Book memory from measured peak RSS, not a multiplier guess.

Snakemake schedules on the **booking**, not on usage. A `10 x alignment_GB + 5` booking against a
measured 2.2-3.5x peak meant 8 jobs held 233 GB of a 240 GB cap while using 42.8 GB — 20-100 jobs
queued with the box 93 % idle. Add `benchmark:` directives to heavy rules: **the absence of per-job
`max_rss` is why this survived three separate encounters.**

## 10. Match analysis names exactly, never as substrings.

Analysis names nest: `141at40674` is a substring of 15 real names (`10141at40674`, `2141at40674`,
`403141at40674`, …). Filtering the provenance registry on the bare name would have deleted **16**
analyses instead of the intended **2**. Match the full quoted field — `"analysis": "<name>"` — and
prove the result by set difference against the previous state, not by the count alone.

## 11. Provenance records are not homogeneous.

Key sets differ by `node_type`, not just by collection:

    odb/bac120   internal  8 keys (has phylum)   tip 11 keys (has phylum AND marker_id)
    card         internal  7 keys (NO phylum)    tip 18 keys (has phylum, NO marker_id)

Both agents working on this described the schema wrongly by sampling a single record. **Sample
every `node_type` before describing it.**


## 12. `upload_granular` is destructive, and `branches.tsv` is deliberately not uploaded.

`upload_granular` **deletes the analysis prefix** and re-uploads only `*.tar.zst` + `auspice.json`
(`_is_uploadable`). Everything else at that prefix is gone. On the 2026-09-10 bac120 publish this
removed **1,144 `.trajectories.done` / `.pairwise.done` sentinels** that had been live — harmless
(they are snakemake sentinels, not consumer artifacts) but it is why the live object count went
14,832 → 13,658. The refuse-to-shrink guard in `upload-to-s3.py` covers only root rollups and
`pooled/`, **not** per-analysis prefixes.

⚠ **Do not re-add `branches.tsv` to the upload set.** trvrb closed PR #3 (`upload-branches-tsv`) on
2026-07-08 and explicitly stripped the same commit from PR #9 on 08-19. His invariant is that
`results/` locally == what gets uploaded, and `branches.tsv` lives in `data/`; PR #5 (merged) is the
sanctioned replacement, relocating the labeled `auspice.json` into `results/` as a superset.
Proposed three times, declined three times.
⚠ **CORRECTION (2026-09-10): `branches.tsv` does NOT exist at any live `bac120-nt-full` prefix** —
0 of 14,832 objects. The anticipated "existing prefixes have it, regenerated ones will not"
inconsistency **does not arise** for this collection; it was true of the retired nt-core prefixes,
which carried the file only because the July run executed an uncommitted local patch.

⚠ A destructive upload filtered as `--include "bac120-nt-full*"` would also catch **13 objects under
`trajectories/derep/bitvectors/`** that carry the collection name in their *filename* but are not
trajectory prefixes. They were preserved in September (verified 13 after), and they remain valid:
the rebuild reused the topology and the tip-count delta is 0, so the leaf sets they index are
unchanged.

## 13. Read counts back from a live listing. Counts written down go stale.

Three separate entries in the project notes recorded a Nextstrain-vs-S3 split that had already been
superseded by a later re-upload, and each was quoted for weeks before someone checked. The
2026-09-06 re-upload (which fixed the raw-size gating bug in §2) restored the oversize bac120
datasets to Nextstrain, so the recorded "546 + 104 / 552 + 98" split was wrong by ~100 datasets in
both collections. **Verify with `nextstrain remote list` and `aws s3 ls`, never against a tally in a
document — including this one.**

Related, same family: **a count that collapses under `sort -u` is a naming collision** (§3), and
**a uniform local-vs-remote delta is an accounting bug while a varying one is data loss** (§4).

## 14. Transient upload/download failures are invisible in an OK tally.

Measured across a 70,027-file edit-and-republish pass: **0.66-0.94 % transient failure per
collection**, 218 in total, **all** recovered on retry (`unresolved = 0`). At odb scale that is
~360 datasets that would have sat broken behind a clean-looking log. **Always add a retry pass, and
verify against the live listing rather than against your own counters** — two separate bookkeeping
errors in that task's own reporting were caught only by the external check.

## 15. Launch long work with `setsid`; use monitors to REPORT, never to launch.

A publish stage started with `nohup` *from inside a monitoring command* died with the whole process
group when the monitor hit its own 1 h timeout — at 82 of 646 datasets, with **no failure line and
no sentinel**; the logs simply stopped. Relaunch pattern: `setsid` (its own session), with
subsequent stages chained **inside the script**, and monitors that only read logs.
Same family as §5 (sentinels lie) and the `pgrep -f` self-match.

## 16. The <100-tip publish filter — what a volume criterion actually cost (2026-09-07)

Recorded because it is the worked example of stating the *wrong* criterion. ⚠⚠ **DECIDED (Rayan,
2026-09-07): the 44 markers stay dropped. This is not an open action item** — the measurement is
kept so the trade is legible.

78 of 650 built nt-full analyses were withheld at publish time for having <100 tips, described as
removing a "degenerate tail". Measured against the corrected trees, that description is wrong for
most of them:

| over the 78 excluded | count | |
|---|---:|---:|
| mean path depth ≥ 3 **after** div-1.0 truncation | 65 / 78 | **83.3 %** |
| emits nothing (no tip reaches `--min-nodes 3`) | 3 / 78 | 3.8 % |

tips among the 78: min 3, **median 9**, max 78 — *tiny*, not "just under the line". Together they
would have contributed **1,057 forwards trajectories**.

⚠⚠ **The breadth cost was never measured and is larger than the marker count suggests:**

    distinct markers with a corrected nt-full tree      167
    distinct markers with a published trajectory set    123
    ⇒ markers with ZERO published prefix in ANY phylum   44   = 26 % of marker breadth

**19 of those 44 were built in more than one phylum**, so exclusions are *correlated* across phyla
(a marker small in bacillota is small in pseudo too) — cross-phylum coverage does NOT rescue them.
The trade was **26 % of marker breadth for ~0.1 % of trajectory volume**.

⚠ **This 44 is NOT the other 44** (the markers that lost all coverage when nt-core was retired: 32
never built + 12 filtered), which is counted against a different denominator. Two distinct
quantities that coincidentally share a value; the overlap has not been checked.

**Rule for any future filter:** *depth* answers "is each trajectory long enough to emit"; *tips*
answers "how many does this marker yield". **State which one is being applied.** The tip proxy is
valid for bac120 only because bac120 does **not** dereplicate — one tip = one genome = one forwards
trajectory. It is invalid wherever tips are haplotypes: card dereplicates at ~25×, so a 10-tip card
family carries ~250 sequences, and the card agent measured a <100-tip cut removing **52 %** of that
collection.

⚠ Method note: bac120's `summary.json` did not survive the 2026-09-06 reclaim, so the above was
recomputed from the corrected trees by reproducing the truncation rule (walk rootward from each tip
while `div(tip) − div(node) ≤ 1.0`; emit iff ≥ 3 nodes kept) — a faithful reproduction, not the
run's own record.

## 17. `summary.json` is shared across collections; its shrink guard is correct.

`upload-to-s3.py` refuses to upload a `summary.json` smaller than the one on S3. On 2026-09-10 that
fired correctly (local 650 entries vs 12,507 on S3) and `--force` was deliberately **not** passed,
because forcing would have discarded 11,857 other collections' entries. ⇒ **bac120's entries in the
shared `summary.json` are stale.** Fixing it needs a cross-collection rebuild, not a bac120 run.
The Sep-10 run's own 650-entry file survives at `/mnt/raid/traj_integrate/results/summary.json`
(123/124/127/151/125) and is the input for that follow-up.
⚠ The guard lives in `upload-to-s3.py` and applies to **uploads**. `build_provenance.py` has **no**
such guard and no `--force`: a registry rebuild will silently shrink. Verify it by set-equality
against S3, never by size (see `PROVENANCE_REGISTRY.md`).
