# Nextstrain dataset path conventions

Written 2026-09-03 after an upload wrote **267 junk datasets** to the wrong paths.
Read this before writing any uploader. All paths verified against live listings.

Group prefix for everything below: `nextstrain.org/groups/trajectories-private/`

## The rule: bac120 is phylum-scoped, odb is flat

| project | path shape | example |
|---|---|---|
| **bac120** | `bac120-{rep}/{SHORT-phylum}/{marker}` | `bac120-aa-core/actino/PF00380.20` |
| **odb** | `odb-{taxon}-{rep}/{marker}` | `odb-fungi-aa-core/100036at4751` |

⚠ **This is the trap.** bac120 marker names **collide across phyla** — `PF00380.20`
exists in all five. Flat bac120 paths therefore make each phylum silently overwrite
the previous one, leaving a single dataset under a name five phyla share.

## bac120 phylum segment is SHORT-FORM

⚠ **Not the workspace directory name.** Workspaces use long form; the published path
does not.

| workspace / config | published segment |
|---|---|
| `cyanobacteriota` | `cyano` |
| `bacteroidota` | **`bacter`** |
| `bacillota` | `bacillota` |
| `actinomycetota` | **`actino`** |
| `pseudomonadota` | **`pseudo`** |

Three of five differ. Derive the segment from a **live listing**, never from the
directory you are uploading from.

## Representations

`bac120` (nt-core, bare) · `bac120-aa-core` · `bac120-aa-full` · `bac120-nt-full`
`odb-{fungi,mammalia}` (nt-core, bare) · `-aa-core` · `-aa-full` · `-nt-full`

⚠ `bac120-aa-core` is correct; **`bac120-aa` 404s.**

## ⚠⚠ The upload limit is on the GZIPPED body, not the file size

**Measured 2026-09-04, and this corrects an earlier reading of this doc.** The CLI
gzips before POSTing, so the 413 is decided by *compressed* size. Raw size is only a
proxy, and a bad one — compressibility varies ~8x between collections:

    bac120 pseudo TIGR01632   raw 67.6 MB -> gzip  2.4 MB   UPLOADS FINE
    odb-fungi 1168888at4751   raw 64.6 MB -> gzip 21.6 MB   413

A **smaller** raw file was rejected while a **larger** one succeeded. bac120 trees
compress ~25x (ratio 0.04, many near-identical sequences); fungi only ~3x (ratio
0.33).

**Empirical threshold, bracketed on adjacent fungi markers:**

    102296at4751   raw 57.3 MB -> gzip 16.37 MB   OK
    3503881at4751  raw 57.6 MB -> gzip 19.71 MB   413

So the ceiling sits between **16.4 and 19.7 MB gzipped**. Gate on
`gzip -c file | wc -c`, not `stat -c%s`. A raw-size gate set at 71 MB let 8 fungi
datasets through to a guaranteed 413, and would have wrongly diverted bac120 files
that upload without trouble.

Sep-2026 round: **258 datasets** could not go to Nextstrain — 98 bac120-aa-full,
104 bac120-nt-full, 44 odb-fungi-nt-full, 12 odb-fungi-aa-full.

Skip them into a log (never fail the run) and ship them via S3 instead. Precedent:
`s3://pegasus-rayan/archive/phylogenetic_backup/bac120/nt_full_oversize/`; the
corrected Sep-2026 set is under `{rep}_oversize_sep2026/` so it does not overwrite
the July damaged copies.

## Checklist for any uploader

1. **List the live collection first** and copy its path shape. Do not infer it.
2. bac120 → insert the short phylum segment. odb → do not.
3. Size-check every JSON against 70 MB; divert, do not drop silently.
4. Upload, then **retry failures once** — transient failures are common at high
   concurrency (5 of 37,921 in one run, all cleared on retry).
5. Delete stale only *after* that collection uploaded clean, recomputing the stale
   set from a **fresh** listing, with a hard cap that refuses an unexpectedly large
   sweep.

## What went wrong on 2026-09-03

An uploader emitted `bac120-aa-full/{marker}` with no phylum segment. Caught by a
`live=0 built=167` line that made no sense: 650 datasets had collapsed to 167 unique
names because `sort -u` merged the colliding markers across phyla.

**No published data was lost** — the flat namespace is distinct from the phylum-scoped
one, so the 625 aa-full and 530 nt-full live datasets were never touched. The run
created 267 junk datasets at flat paths, which were then deleted.

Two lessons: **a count that collapses is a naming collision**, and a set comparison
whose denominator is wrong will report `stale=0` and look reassuring while being
meaningless.
