# Ingest: green-plant rbcL coding sequences from NCBI

Builds a reproducible corpus of rbcL (Rubisco large subunit) nucleotide CDS with metadata
from NCBI Nucleotide, and exports a single-marker input for `phylogenetic/`.

The acquisition query, frozen per snapshot:

```text
rbcL[Gene Name] AND txid33090[Organism:exp]
```

`txid33090` is Viridiplantae (land plants and green algae); `:exp` includes all descendant
taxa. On 2026-10-08 it matched 332,600 records: barcode fragments, standalone genes, larger
regions and complete plastomes. Records are not genes: the CDS is extracted from each record,
and completeness is judged on the extracted CDS, never on the parent record. Background and
rationale: `../notes/2026-10-08-rubisco-rbcl-dataset-plan.md`.

## Workflow

| rule | script | what it does |
|---|---|---|
| `search` | `ncbi_search.py` | ESearch + paged ESummary → frozen manifest of accession.versions (protected) |
| `fetch` | `ncbi_fetch.py` | GenBank flat files (`gbwithparts`) in validated, resumable batches |
| `extract` | `extract_rbcl.py`, `rbcl_cds.py` | rbcL CDS candidates → raw and in-frame analysis sequences, QC metrics |
| `taxdump` | `build_taxonomy.py download` | NCBI `new_taxdump.tar.gz`, md5-verified (protected) |
| `taxonomy` | `build_taxonomy.py annotate` | ranked lineage + analysis clade per taxid |
| `tiers` | `assign_tiers.py` | core / near_complete / partial / excluded with reason codes; duplicates |
| `export` | `export_corpus.py` | tiered FASTAs, exclusions, reconciliation summary, marker sequences and core marker metadata |
| `pathway` | `assign_pathway.py` | C3 / C4 / C3-C4 / CAM per tip from `defaults/pathway/` (sidecar) |
| `marker_metadata` | `merge_metadata.py` | core marker metadata + trait sidecars → `results/markers/rbcL/metadata.tsv` |
| `validate_markers` | `validate_markers.py` | asserts the phylogenetic / nt-full input contract |

## Usage

```bash
conda activate rubisco      # ../environment.yml
cd ingest

# Optional but recommended
export NCBI_API_KEY=...     # raises the NCBI limit from 3 to 10 requests/s
export NCBI_EMAIL=...       # NCBI asks heavy E-utilities users to identify themselves

# Pilot: a fixed list of ~27 accessions covering the edge cases, in its own directory
snakemake --cores 10 --directory pilot --configfile defaults/pilot.yaml
(cd pilot && python3 ../scripts/check_expected.py --expected ../defaults/pilot-accessions.tsv)

# Full snapshot
snakemake --cores 10 --rerun-triggers mtime

# Replay the 2026-10-09 snapshot from its committed record list, in its own directory
snakemake --cores 10 --rerun-triggers mtime --directory replay --configfile defaults/replay.yaml

# Resume after an interruption: already-archived batches are verified and reused
snakemake --cores 10 --rerun-triggers mtime --rerun-incomplete

# Unit tests for both workflows, from the repo root
cd .. && pytest
```

`--configfile` takes several values, so put any explicit target *before* it.

NCBI asks that large jobs run on weekends or between 9 pm and 5 am US Eastern on weekdays.
The 2026-10-09 snapshot fetched 19 GB of GenBank text (5.8 GB gzipped, 1,105 batches),
dominated by about 69,000 plastome-scale records. The whole run took about 2 hours.

## Snapshot policy

One working directory holds one snapshot. `data/` is the frozen archive; `results/` is
derived from it and can be regenerated at any time (`snakemake clean_results`).

- **The query runs once.** `search.json`, `record-manifest.tsv` and `record-accessions.txt`
  are `protected()`, and `ncbi_search.py` refuses to overwrite `search.json`. If a rerun
  wants to re-query, it fails loudly instead of mixing two result sets into one snapshot.
  A new snapshot means a new working directory.
- **The archive is the authority.** An accession.version pins the sequence but not the
  annotation, which NCBI updates without changing the version, so extraction reads only the
  archived bytes.
- **Batch files are not Snakemake outputs.** Snakemake deletes declared outputs before
  re-running a job. `ncbi_fetch.py` therefore owns `data/records/` itself:
  - each batch is written atomically (gzip with no timestamp, so the sha256 is reproducible);
  - each has a JSON sidecar (requested, received and missing IDs, sha256, attempts);
  - both files are made read-only.
  - On restart, batches whose sidecar and sha256 still match are skipped. A mismatch is an
    error, never a silent re-download.
- **A changed batch plan is refused.** The plan (`batches.tsv`) is written once.
- **There is no rule that deletes `data/`.**
- **Each snapshot's record list is committed.** The archive is too large to share, so
  `snapshots/<snapshot_id>/` holds copies of three small files from `data/metadata/`:
  `record-accessions.txt` (every accession.version the search returned), `search.json` and
  `unresolved.tsv`. Copy them there after a new snapshot's `fetch` finishes.

### Replaying a snapshot

`defaults/replay.yaml` refetches the 2026-10-09 snapshot from
`snapshots/2026-10-09/record-accessions.txt`: 332,600 accession.versions, sha256
`b28f2b63e04bd6be08ff28f652f76abfffe3f4d4cfbeac194453f0317c61c51f`.

- **Versions are exact.** Each accession.version matches only that version. NCBI still
  serves superseded versions, with `replacedby` naming the newer one, so a replay gets the
  snapshot's records rather than today's. `search.json` counts them as `n_superseded`.
- **Measured on 2026-11-20:** a sample of 307 accessions from the list replayed through
  `search` and `fetch`. Every sequence matched the archive, and 306 of 307 records were
  byte-identical. The other, MT316632.1, had its lineage updated (*Heveochlorella* →
  *Jaagichlorella*) without a version change.
- **What a replay cannot restore:**
  - annotation and taxonomy edits NCBI makes without bumping the version;
  - withdrawn records, which become unresolved (`max_unresolved_fraction` allows 0.1%);
  - the taxdump, which is downloaded fresh.
  So a replay reproduces the record set, not a byte-identical tree.

### What an HTTP 200 does not mean

EFetch returns HTTP 200 while silently dropping IDs it cannot serve, returning a duplicated
ID twice, or replacing the whole body with a letter-spaced
`Error: F a i l e d  t o  u n d e r s t a n d  i d`. A batch is accepted only after:

- the response splits cleanly into records;
- each record's sequence length matches its LOCUS line;
- the returned VERSION set equals the requested set.

Missing IDs are re-requested one at a time, then recorded as `missing`. The job fails if
more than `max_unresolved_fraction` of records (default 0.1 %) are unresolved.

Records longer than `max_record_slen` (2 Mb) are not fetched; they are recorded as
`skipped_oversize`. In this corpus they are whole nuclear chromosomes and contaminated
scaffolds whose rbcL annotation is a plastid-DNA insertion, about 7.9 Gb across ~40 records.

## Extraction rules

- **Selection** (`selection_method`):
  1. A CDS with `/gene="rbcL"` (case-insensitive).
  2. Else a CDS whose span equals a gene feature named rbcL.
  3. Else a CDS whose `/product` names the Rubisco large subunit. These are listed for
     review and never enter a tier.

  A CDS named anything else (rbcS, ...) is never a candidate. Records with no rbcL CDS are
  listed in `no-candidate-records.tsv` with the `/gene` values seen. Many carry rbcL only as
  a gene feature: hornwort records whose rbcL "undergoes RNA editing", and old records using
  `mRNA` or `regulatory` features.
- **Candidate ID**: `{accession.version}_cds{i}`, where `i` is the 0-based index of the
  feature in the archived record (the source feature is 0). It is Newick-safe; the plan's
  suggested `acc:CDS:i` is not, because `:` breaks tree files.
- **Coordinates**: always `feature.extract()`, which handles strand, `join()`, and features
  spanning the circular origin. 5′/3′ completeness is read in biological orientation: on the
  minus strand, `>` marks a partial 5′ end.
- **Translation** uses `/transl_table`, falling back to 11 (plastid) with the flag
  `transl_table_default`, and our own code rather than `feature.translate`, which raises on
  partials.
  - A table-11 alternative start is translated as M and flagged.
  - The result is compared with `/translation`. Differences only at X/B/Z/J count as
    `match_ambiguous`. NCBI translating an unambiguous final partial codon counts as
    `partial_codon_extra`.
  - `/transl_except`, `/exception` or an RNA-editing note sends a candidate to review.
    Nucleotides are never edited, except that reviewed read errors become N (see Tiers).
- **Reference QC**: local protein alignment (BLOSUM62, `blastp` scoring) against spinach
  `NP_054944.1`. It reports identity, reference coverage, reference coordinates, and N/C-terminal
  extensions: residues beyond a reference terminus, e.g. an annotator-chosen upstream start
  codon. See `defaults/reference/README.md`.

### FASTA conventions

| file | sequence |
|---|---|
| `results/extract/rbcl-extracted.fna` | **raw** `feature.extract()` output, exactly as annotated: may include the `codon_start` offset and the stop codon |
| every other `.fna` | **analysis** CDS: starts at `codon_start`, terminal stop removed, trailing partial codon trimmed; length is a multiple of 3 |
| `.faa` | translation of the analysis CDS (table 11), initiator residue as M on a complete 5′ end |

Headers are the candidate ID only. Raw and analysis files share IDs.

## Tiers

Thresholds live in `defaults/config.yaml` (`qc:`). They are starting points, not universal
boundaries across Viridiplantae.

| tier | gates |
|---|---|
| `core` | Selected via `/gene` or a gene-feature span; exactly one candidate in the record; plastid context; genomic DNA; not UNVERIFIED; not pseudo; no translation exception; both ends complete; `codon_start` 1; terminal stop present; ×3; no internal stops; translation agrees (or is absent); A/C/G/T only; identity ≥ 0.70; coverage ≥ 0.95 |
| `near_complete` | Fails only core-only gates (a partial end, ambiguous bases, codon_start ≠ 1, coverage < 0.95), with coverage ≥ 0.90 |
| `partial` | The same, with lower coverage (e.g. rbcL-a barcodes) |
| `excluded` | Any hard failure; every reason is listed |

- **`reasons`** lists every gate a candidate failed (`;`-joined), so a threshold can be
  revisited from the metadata alone, without re-reading the archive.
- **N-terminal extensions are trimmed.** Plastome annotators often start rbcL at an upstream
  ATG (`MSCREGL…` before `MSPQTETK…`). When the reference alignment reports an extension and
  the residue aligned to spinach Met1 is Met, the analysis CDS starts there.
  - `n_term_trimmed` gives the codons removed: 14,679 candidates, 7 codons in 96% of them.
  - `n_term_extension` and the other alignment metrics still describe the record as
    annotated.
  - Left in, the extension toggled on and off across the reconstruction and put a 7-residue
    prefix into 10% of ancestors.
- **Reviewed read errors are masked.** A dropped or extra base shifts a read's frame until a
  compensating indel or the read's end. Those codons translate as nonsense, yet pass every
  gate (no stop, length ×3), and downstream they look like a burst of real substitutions.
  `defaults/sequence-masks.tsv` lists reviewed spans in analysis-CDS codons (after
  trimming).
  - Extraction turns `mask` spans into N and checks each row's recorded translation, so a
    coordinate change fails instead of masking the wrong codons.
  - A masked span that reaches either end of the CDS makes that end partial: a start or stop
    read out of frame is not rbcL's.
  - `n_masked_codons` counts the codons; the candidate gains `ambiguous_bases` (out of
    `core`) and the flag `masked_read_error`.
  - 248 spans, 1,902 codons, in 239 candidates (187 tree tips). 116 of them are one
    submission's grass reads (KC16xxxx/KF16xxxx), whose last ~20 nt carry two single-base
    deletions (`…EISKQLQ` for `…EIIKAAC`).
- **`flags`** are informational and never change a tier: `alternative_start`,
  `transl_table_default`, `n_terminal_extension`, `c_terminal_extension`,
  `masked_read_error`, `length_outside_screen` (outside 1,350–1,500 nt),
  `no_annotated_translation`, `translation_match_ambiguous`, `translation_partial_codon_extra`.

### Reviewing read errors

`scripts/flag_read_errors.py` proposes masks; it is a review tool, not a rule. It compares each
tree-tier read (core, near-complete) with the consensus of its genus (its family if the genus
has fewer than 5 such reads):
1. **Signature:** a 6-codon window that agrees with the consensus at ≤ 2 residues, while the
   same bases read 1 or 2 nt over agree at ≥ 4.
2. **Confirmation:** the whole read is aligned to the consensus codons, and a span runs from an
   indel that is not a multiple of 3 to the indel that restores the frame, or to the read's
   end.
3. **Shared artifacts:** a read carrying a confirmed span's exact bases at the same spinach
   residue gets the same mask. A submission can dominate a small genus's consensus, as the
   KC16/KF16 reads do for *Eriochloa villosa*.

Spans past spinach residue 460 in a CDS with an annotated stop are reported but never
proposed, because C-terminal tails vary naturally (*Persea americana* has the same tail in two
independent records). Run it after `extract` and `tiers`; a rerun after masking finds
nothing new.

```bash
python3 scripts/flag_read_errors.py --metadata results/processed/rbcl-metadata.tsv \
    --analysis results/extract/rbcl-analysis.fna --protein results/extract/rbcl-analysis.faa \
    --reference defaults/reference/NP_054944.1.faa --output results/reports/read-errors.tsv \
    --write-masks defaults/sequence-masks.tsv
```

`--write-masks` appends proposed spans that are not yet listed, with action `mask`. Set a row
to `keep` to record a span reviewed as real, so it is not proposed again. Editing the file
reruns `extract` (~4 min) and everything downstream, including the tree.

## Duplicates and the tree input

- **Technical duplicates.** A RefSeq record whose COMMENT says it was "derived from" or is
  "identical to" an INSDC record in the corpus, with the same analysis sequence, gets
  `technical_duplicate_of`.
- **Grouping.** `seq_hash` is the sha256 (first 20 hex digits) of the analysis CDS;
  `n_identical` counts candidates sharing it.
- **Tree input** (`results/markers/rbcL/`) comes from the tiers in `export.tree_tiers`,
  by default **core and near-complete**, excluding technical duplicates.
  - One representative per (identical analysis sequence, species-rank taxid). Identical
    sequences from different species are all kept.
  - Tie-break, in order: core before near-complete, INSDC before RefSeq, earliest create
    date, accession.
  - A near-complete sequence contained in a longer tip of the same species (a complete
    gene, or a longer near-complete sequence) is folded into that tip. Complete genes are
    never folded, so a canonical-start CDS is not replaced by an annotation with an
    N-terminal extension.
  - `collapse_reason` records why each candidate is or isn't a tip: `representative`,
    `identical_sequence`, `contained_in_longer` or `technical_duplicate`.
    `rbcl-duplicate-map.tsv` maps every candidate to its representative.
  - Near-complete tips can carry IUPAC ambiguity codes; core tips are A/C/G/T only. The
    validator still rejects gaps, stop codons and non-multiples of 3.

## Photosynthetic pathway

Every tip is labelled **C3**, **C4**, **C3-C4** (intermediates, including C4-like) or
**CAM**, or left blank. The labels come from rule tables vendored in `defaults/pathway/`.
That directory's README has the method, the sources, their provenance and the policies.

**Where the rules come from.** No species-level C4 database exists, so each source supplies
rules at the rank it speaks to:
- the C4 lineages and genera of Sage (2016);
- all grass genera (Osborne et al. 2014);
- C3-C4 species (Lundgren & Christin 2017);
- CAM genera (Gilman et al. 2023);
- species-level surveys of sedges, bromeliads, *Euploca*, *Euphorbia*, *Suaeda* and
  Salsoleae.

**How a tip is labelled:**
- Each tip's members walk their NCBI lineage, and the most specific rule wins.
- Outside every listed lineage the label is **C3 by default**; `pathway_basis` says how each
  label was reached.
- Genera with several states and no species-level rule are left blank (`mixed`), as are
  partial-CAM genera.

**Sidecar design.** The labels are a sidecar keyed by `candidate_id`: `results/traits/pathway.tsv`
holds 6 columns. `marker_metadata` appends it to the core marker metadata that `export` writes
to `results/processed/marker-metadata.tsv`.
- Core columns are copied byte for byte.
- Curating the rule tables reruns only `pathway`, `marker_metadata` and `validate_markers`.
- In `phylogenetic/`, only the trait rules rerun; the alignment and tree are untouched.

| column | meaning |
|---|---|
| `pathway` | `C3`, `C4`, `C3-C4`, `CAM`, or blank |
| `pathway_basis` | `accession`, `species`, `genus` (genus to species, incl. sections), `lineage` (above genus), `default` (the C3 root rule), `unresolved` |
| `pathway_taxon` | the NCBI taxon whose rule matched |
| `pathway_lineage` | the independent C4 or C3-C4 origin (Sage 2016 lineage names), for C4 and C3-C4 tips |
| `pathway_source` | citation keys from `defaults/pathway/sources.tsv` |
| `pathway_detail` | C4-like, single-cell C4, the δ13C mean, the Gilman bin, or why the label is blank |

`results/reports/pathway-unresolved.tsv` lists the blank tips, which is where to start the
next curation round. `pathway-rules.tsv` shows how every rule resolved against the taxdump.

## Outputs

| path | contents |
|---|---|
| `data/metadata/search.json` | query, translated query, count, snapshot id, UTC time, tool versions, config, `api_key_used` (never the key) |
| `data/metadata/record-manifest.tsv` | one row per record: accession.version, UID, length, source db, genome, taxid, title, dates |
| `data/metadata/batches.tsv` | the batch plan |
| `data/metadata/download-manifest.tsv` | per record: batch, status (`ok`, `missing`, `skipped_oversize`, `summary_error`), batch sha256 |
| `data/metadata/unresolved.tsv` | every record not archived, with the reason |
| `data/records/batch-NNNNN.gb.gz` + `.json` | the archive (read-only) |
| `data/taxonomy/` | `new_taxdump.tar.gz` and `taxdump.json` |
| `results/extract/` | `candidates.tsv`, `records.tsv`, `no-candidate-records.tsv`, raw and analysis FASTAs |
| `results/taxonomy/taxonomy.tsv` | species to kingdom, species taxid, clade, merged-taxid resolution |
| `results/processed/rbcl-metadata.tsv` | one row per candidate: provenance, record, taxonomy, sample, cross-references, CDS annotation, QC, tier, reasons, flags, duplicate mapping |
| `results/processed/rbcl-{core,near-complete,partial}.fna`, `rbcl-core.faa` | analysis sequences by tier |
| `results/processed/rbcl-duplicate-map.tsv` | candidate → representative |
| `results/reports/exclusions.tsv` | unresolved records, records without an rbcL CDS, excluded candidates, each with reasons |
| `results/reports/corpus-summary.json` | reconciliation of requested → received → parsed → candidates → tiers → tree input (asserted before writing), recovery from genome-scale records, counts by clade |
| `results/processed/marker-metadata.tsv` | core marker metadata, one row per tip (before trait sidecars) |
| `results/traits/pathway.tsv` | pathway sidecar: `candidate_id` + the six `pathway*` columns |
| `results/reports/pathway-{rules,unresolved}.tsv`, `pathway-summary.json` | rule resolution, blank tips by cause, counts by pathway, basis, family and lineage |
| `results/markers/rbcL/` | `sequences.fasta` + `metadata.tsv` (first column `candidate_id`; `tier` says core or near-complete; core columns, then the `pathway*` columns), plus `validate.ok` |

For `phylogenetic/`, the marker export keeps the existing contract (`{markers_dir}/{marker}/`,
a `phylum` column). Three settings change: set `strain_id_field: candidate_id`, use table 11
in any translation step, and consider `clade` rather than `phylum` (Streptophyta/Chlorophyta)
as the coloring trait.

## Configuration

Edit `config.yaml` in the working directory, which overrides `defaults/config.yaml`:

- `query`, `db`, `snapshot_id`, `accessions_file` (pilot and replay)
- `ncbi`: workers, rate, timeouts, retries
- `batching`: records and bases per batch, oversize limit, unresolved-fraction gate
- `qc`: tier thresholds
- `export`: marker name, tree tiers (in order of preference)
- `clades`: an ordered list of (taxid, expected name, label). Each taxid is asserted against
  the taxdump.

The pathway rule tables have no config key: their path is fixed at `defaults/pathway/`. A new
config section would change the `search` rule's `config_json` param, and under default rerun
triggers that reruns the protected `search`.

## Dependencies

The `rubisco` conda environment (`../environment.yml`) has everything both workflows and the
tests need. Ingest itself needs only Python 3.10+ with Biopython and requests, plus Snakemake
8+.
