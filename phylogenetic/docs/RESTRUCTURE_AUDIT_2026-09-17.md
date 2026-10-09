# Restructuring audit — `CLAUDE.md`, 2026-09-17

`CLAUDE.md` was 2,476 lines / ~51k tokens and was loaded into every session's context. ~80 % of it
was an append-only session log and ~24 % described `~/odb`. This file accounts for **every line of
the old file**: kept, moved (and where), or deliberately dropped.

| | before | after |
|---|---:|---:|
| `CLAUDE.md` lines | 2,476 | **401** |
| `CLAUDE.md` tokens (≈ chars/4) | ~51,000 | **~7,000** (−86 %) |
| `DIARY.md` lines | 342 | 2,432 |
| `~/odb/CLAUDE.md` lines | 66 | 158 |

## The rule applied

Every line landed in one of three states. **Nothing was dropped.** The two mechanisms that
guarantee it:

1. The whole **Session History** block (lines 284-2281) was relocated **verbatim** to `DIARY.md`,
   re-sorted into strict reverse chronology. Topic docs then received *additional* curated
   extractions — so a promoted finding exists in two places, never zero.
2. Every **header and tail section** that was condensed rather than relocated (lines 1-282,
   2282-2476) was additionally appended to `DIARY.md` **verbatim**, as a clearly-marked superseded
   snapshot. So no paraphrase can have lost its source wording.

**Mechanical verification.** Every distinct token in the old file matching *any* of: a number with
≥4 digits or thousands separators (221 distinct), a percentage (285), a 7-hex-digit commit hash
(37), a file path (62), or a backticked identifier of ≥4 characters (355) — **960 distinct tokens,
0 missing** from the union of the new corpus (`CLAUDE.md`, `DIARY.md`, `NEXT_STEPS.md`, the 13
`phylogenetic/docs/*.md`, `phylogenetic/scripts/derep/README.md`, `~/odb/CLAUDE.md`,
`~/odb/docs/REINGEST.md`, `~/odb/phylogenetic/docs/*.md`). Script:
`scratchpad/restructure/audit.py`.

## Where each section went

| old lines | section | disposition |
|---|---|---|
| 1-53 | header, repo structure, related repos | **condensed** into `CLAUDE.md` §Project overview; verbatim in `DIARY.md` appendix |
| 54-70 | Current Data Status (nt-core retirement, prefix shapes, genome counts) | **kept** in `CLAUDE.md` §START HERE (prefix shapes retained so old prefixes stay decodable); verbatim in `DIARY.md` appendix |
| 71-120 | the <100-tip publish filter | **moved** → `PUBLISHING_OPS.md` §16 (full, incl. both 44s and the depth-vs-tips rule); the "bac120 does not dereplicate" invariant **kept** in `CLAUDE.md` |
| 122-134 | alignment inflation, two-stage trimming | **kept** in `CLAUDE.md` §Pipeline notes, numbers intact |
| 135-178 | long-branch outlier QC | **kept** in `CLAUDE.md` with the full per-phylum table and the never-built `--exclude-tips` correction; plan stays in `phylogenetic/qc/LONG_BRANCH_QC.md` |
| 179-282 | ⚠ START HERE | **rewritten** as the new §START HERE; registry content **moved** → `PROVENANCE_REGISTRY.md`; cache-invalidation invariant **kept**; verbatim snapshot in `DIARY.md` appendix |
| 285-328 | 2026-09-17 auspice annotations as pipeline code | **moved** → `DIARY.md`; durable → `AUSPICE_ANNOTATION_NOTES.md` §6 and `~/odb/CLAUDE.md` |
| 329-454 | 2026-09-16 derived aa muts, upload ceiling, aa-full CDS defect | **moved** → `DIARY.md`; ceiling → `PUBLISHING_OPS.md` §2; the rest → `AUSPICE_ANNOTATION_NOTES.md`; the aa-full defect **promoted** to `CLAUDE.md` open item 1 |
| 455-502 | 2026-09-15 tip labels broken on 70,027 datasets | **moved** → `DIARY.md`; retry/transient-failure and headroom lessons → `PUBLISHING_OPS.md` §14, §2; the title bug **promoted** to `CLAUDE.md` open item 2 and `~/odb/CLAUDE.md` |
| 503-542 | 2026-09-15 nt-full has no aa muts; aa-full joinable | **moved** → `DIARY.md` + `AUSPICE_ANNOTATION_NOTES.md` §2-3; `untangled` **promoted** to `CLAUDE.md` open item 6 |
| 543-679 | 2026-09-10 defect-B rebuild published | **moved** → `DIARY.md`; measured effect → `DEFECTS_ABC.md` §B; registry method + `confidence` → `PROVENANCE_REGISTRY.md`; `upload_granular`/`summary.json`/`branches.tsv` → `PUBLISHING_OPS.md` §12, §17 |
| 680-931 | 2026-09-10→14 odb re-ingest | **moved out of this repo** → `~/odb/docs/REINGEST.md` (verbatim). Cross-project lessons **kept** in `CLAUDE.md`: CPU-vs-memory oversubscription, the four measurement-discipline instances, the S3 `StorageClass` trap. `DIARY.md` carries a pointer stub |
| 932-1074 | 2026-09-09 defects B and C fixed | **moved** → `DIARY.md` + `DEFECTS_ABC.md` §B, §C; odb pre-flight → `~/odb/docs/REINGEST.md` appendix |
| 1075-1381 | 2026-09-08 the three defects, root causes | **moved** → `DIARY.md` + `DEFECTS_ABC.md` (the doc's backbone) |
| 1382-1425 | 2026-09-04→06 regeneration, nt-core retired, registry rebuilt | **moved** → `DIARY.md`; the `build_provenance.py`-has-no-shrink-guard correction → `PROVENANCE_REGISTRY.md` |
| 1426-1468 | 2026-09-01→04 aa-core cascade rebuilt | **moved** → `DIARY.md`; "run independent phases concurrently" **kept** |
| 1469-1482 | 2026-09-01 odb-fungi 23 unbuildable markers | **moved out of this repo** → `~/odb/CLAUDE.md` + `~/odb/docs/REINGEST.md` appendix; the raxml `.reduced.phy` finding **kept** in `CLAUDE.md` |
| 1483-1507 | 2026-09-03 two upload traps | **moved** → `DIARY.md`; already in `PUBLISHING_OPS.md` §2-3, now with the 20 MB correction |
| 1508-1521 | 2026-09-01→04 backups and the ordering bug | **moved** → `DIARY.md`; back-up→verify→reclaim **kept** in `CLAUDE.md` |
| 1522-1532 | 2026-09-01 odb tree-rule thread coupling | **moved out of this repo** → `~/odb/CLAUDE.md`; the `tree=1`-starves-the-rescue trap **kept** |
| 1533-1547 | 2026-09-01 `integrate/trunc-codon` | **kept and corrected** in `CLAUDE.md` §branch trap (now with the 8-vs-4 commit analysis) + `DEFECTS_ABC.md` |
| 1548-1575 | 2026-09-01 fungi was the only untruncated collection | **moved** → `DIARY.md` + `DEFECTS_ABC.md` §A |
| 1576-1608 | 2026-08-31 damaged-topology inheritance; fungi rebuild running | **moved** → `DIARY.md` (both resolved) |
| 1609-1673 | 2026-08-30/31 aa-core rebuilt, +27.7 % columns | **moved** → `DIARY.md`; the three resource traps **kept** in `CLAUDE.md` |
| 1674-1773 | 2026-08-29 bac120 nt-core 62.9 %/76.2 % off-frame | **moved** → `DIARY.md` + `DEFECTS_ABC.md` §A (incl. the end-to-end remedy demonstration) |
| 1774-1845 | 2026-08-29 odb nt-full off-frame | **moved** → `DIARY.md` + `DEFECTS_ABC.md` §A |
| 1846-1888 | 2026-08-18→21 ACGT trim predicate | **moved** → `DIARY.md`; canonical doc `AA_TRIM_ACGT_BUG.md` already existed and is linked |
| 1889-1922 | 2026-08-06 PR #11 | **moved** → `DIARY.md`; canonical doc `NT_FULL_FRAME_NOTES.md` already existed; the units trap **kept** |
| 1923-1990 | 2026-08-06 PR #10 | **moved** → `DIARY.md`; `node_id`-is-the-config-key → `PROVENANCE_REGISTRY.md`; `upload_granular`/`branches.tsv` → `PUBLISHING_OPS.md` §12 |
| 1991-2032 | 2026-09-08 DMS marker overlap | **moved** → `DMS_MARKER_OVERLAP.md` (stub in `DIARY.md`) |
| 2033-2093 | 2026-09-07 derep_weights v2 + bitvectors | **moved** → `DEREP_WEIGHTING.md` (stub in `DIARY.md`) |
| 2094-2208 | 2026-07-24 redundancy audit + tip weights | **moved** → `DEREP_WEIGHTING.md` (stub in `DIARY.md`) |
| 2209-2281 | 2026-07-08/09 provenance registry built | **moved** → `PROVENANCE_REGISTRY.md` + `DIARY.md` |
| 2282-2302 | pointers to DIARY / ANCESTRAL_ASR_NOTES | **kept** as the §Where things live table |
| 2303-2344 | S3 backups + tree-only backups | **kept** in `CLAUDE.md` §S3 layout; verbatim in `DIARY.md` appendix |
| 2345-2404 | Best Practices | **kept** in `CLAUDE.md` §Resources and scheduling + §Repo etiquette |
| 2405-2462 | Known Issues; Configuration Notes | **kept**, condensed, in `CLAUDE.md` §Resources and §Config |
| 2463-2476 | Data Paths (marked STALE since 2026-06-29) | **condensed** into the S3 section's "local working dirs are mostly gone" note; verbatim in `DIARY.md` appendix |

## Deliberately dropped

**Nothing was dropped.** Four items were *demoted* — they survive verbatim in `DIARY.md` but are no
longer surfaced in `CLAUDE.md`, because they describe state that no longer exists:

| demoted item | why |
|---|---|
| the 15 orphaned live prefixes (`bac120-bacillota-TIGR00580-md` + 14 pseudo) | they were **nt-core** prefixes; nt-core was retired entirely on 2026-09-04, so the orphan set is empty |
| "the trajectory `mem_gb` booking is `10× alignment + 5`" as a live hazard | fixed on `integrate/trunc-codon` (`4c3375a`); the *lesson* (book from measured RSS, add `benchmark:`) is kept |
| the historical `/mnt/raid` cleanup ledger (~1.9 TB reclaimable, `traj_mammalia`, `provenance_build`) | the reclamation happened; the paths no longer exist |
| "the odb compleasm validation tarball is local only, awaiting a go-ahead" | it is on S3 (`ingest_backup/odb_compleasm_validation_sep2026.tar.zst`), verified by stream-back |

## Repairs made

- **`NEXT_STEPS.md` retired**, not deleted. Its A/B lettering is *incompatible* with current use
  (its A = the ACGT trim bug = today's *unlettered* `AA_TRIM_ACGT_BUG.md`; its B = today's **A**).
  It now opens with a ⛔ header carrying a letter-translation table and pointers to the live docs.
- **Reverse chronology repaired in `DIARY.md`.** The old file filed 09-03 between two 09-01 entries,
  and buried the 09-08 DMS and 09-07 derep entries after 08-06. Entries are now strictly
  newest-first, and `CLAUDE.md` closes with a note saying to keep them that way.
- **Five stale claims flagged** at the top of the `DIARY.md` campaign log (PR #12 merged; odb pushed;
  the annotations are pipeline code now; nt-full is 644 and the pilot collection is gone; the upload
  ceiling is exactly 20,000,000 B), because the entries below them still assert the old versions.
- **`phylogenetic/scripts/derep/` is now referenced** — 17 tracked scripts that nothing in the repo
  pointed at are cross-linked from `DEREP_WEIGHTING.md`.
