> **Status (2026-10-09):** this is the original requirements document, kept as written.
> Implemented in `ingest/` and `phylogenetic/`; see `README.md` and `DIARY.md`. Where the
> implementation diverged:
> - one tree of all green plants, from a codon alignment, rather than separate clade trees;
> - clade exports and the DB4Q2 cross-check deferred;
> - candidate IDs `{accession.version}_cds{i}` (Newick-safe), not `acc:CDS:i`;
> - terminal gaps treated as missing data only at partial CDS ends.

# Rubisco rbcL nucleotide dataset: findings and implementation plan

2026-10-08

## 1. Goal and selected approach

Build a large, reproducible collection of green-plant **rbcL nucleotide coding sequences with metadata** for empirical modeling of protein evolution. The intended downstream workflow resembles the ribosomal protein S9 analysis in the in-progress next-substitution manuscript: reconstruct ancestral nucleotide sequences on separate clade trees, derive substitution examples, and combine those examples for model training and evaluation.

Rubisco should provide a useful combination of extensive background conservation and localized, lineage-dependent adaptation. Repeated C3-to-C4 transitions are especially attractive because they supply independent changes in selective regime and published candidate adaptive sites.

**Selected primary acquisition query, in NCBI Nucleotide (`nuccore`):**

```text
rbcL[Gene Name] AND txid33090[Organism:exp]
```

[Open the selected NCBI search](https://www.ncbi.nlm.nih.gov/nuccore/?term=rbcL%5BGene%20Name%5D%20AND%20txid33090%5BOrganism%3Aexp%5D).

`txid33090` is Viridiplantae, including land plants and green algae. `Organism:exp` includes descendants of the taxon. The query returned **332,600 nucleotide records** when checked. NCBI Nucleotide includes GenBank and RefSeq, so this count includes potential database duplicates.

The first implementation should use this exact query and preserve its scope. Additional discovery searches can be evaluated later and tracked as separate acquisition sources. This is an annotation-based collection, not a claim to recover every unannotated rbcL sequence in every public assembly.

**Status:** the reconnaissance and counts have been completed. A separate published DB4Q2 collection was downloaded and inspected. The complete 332,600-record green-plant harvest has **not** been downloaded or validated as part of this reconnaissance. This document is a handoff for implementing that harvest locally.

## 2. The central acquisition issue: records are not genes

The search returns nucleotide **records that contain an rbcL annotation**. A record may be a short barcode fragment, a nearly complete standalone gene, a larger genomic region, or an entire chloroplast genome. These need different extraction handling but should all remain eligible during discovery.

The following counts illustrate the issue in the **angiosperm subset**, using `rbcL[Gene Name] AND txid3398[Organism:exp]`. They are not counts for the selected all-green-plant query.

| Angiosperm record category | Records observed |
|---|---:|
| All records matching the annotated-gene query | 269,591 |
| Record length 1–999 nt | 158,162 |
| Record length 1,300–1,700 nt | 29,775 |
| Title identifies a complete chloroplast/plastid genome | 61,664 |

The last row used this additional filter:

```text
AND (chloroplast[Title] OR plastid[Title]) AND "complete genome"[Title]
```

These are discovery categories, not a complete partition or a tally of unique functional genes. Their exact queries were evaluated separately.

### Preserve complete chloroplast genomes

Complete plastomes are a major source of complete rbcL CDS. A search constrained to records approximately 1,400 nt long would exclude them. Requiring `"complete cds"[Title]` also misses genes embedded in genome records: that restriction returned only 3,295 angiosperm records in the reconnaissance.

Implementation requirements:

- Apply completeness and length filters to the **extracted rbcL coding sequence**, not the parent record.
- Retain the parent accession/version and CDS location so each extracted gene can be traced back to its original genome.
- Extract only the relevant feature; do not pass an entire plastome to the gene-alignment or protein-modeling stages.
- Do not assume a successful record search means every CDS in that record is rbcL.
- Avoid restricting discovery to records whose titles mention chloroplast: that would discard many standalone gene submissions.

The DB4Q2 paper independently identifies whole-plastome retrieval as a practical complication when collecting rbcL [1].

## 3. Reproducible acquisition

Use NCBI EDirect or a Python downloader based on Entrez E-utilities. Prefer resumable batches over one large, fragile download. A full-record harvest can be many gigabytes because of the plastomes; stream and compress intermediate records.

### Freeze the search and record list

At the beginning of a run, record:

- The exact query and database.
- Retrieval timestamp and NCBI's translated query and result count.
- The complete record identifier list, including accession versions where available.
- Tool versions, configuration and run identifier.

An illustrative EDirect command for recording the search and accession list is:

```bash
mkdir -p metadata raw/records processed reports

RBC_QUERY='rbcL[Gene Name] AND txid33090[Organism:exp]'

esearch -db nuccore -query "$RBC_QUERY" \
  | tee metadata/search-history.xml \
  | efetch -format acc > metadata/record-accessions.txt
```

This example specifies the acquisition interface; it has not been run here against the entire selected corpus. Verify the accession list is complete, includes versions, and reconciles with the search count. Keep the search history response, but do not depend on its temporary server-side history for long-term reproducibility.

### Download annotated sequence records

Fetch records in **GenBank flat-file format with sequence and features**, using `gbwithparts` where supported. EFetch also supports CDS FASTA, but that output alone does not preserve all source metadata or replace checking which CDS was extracted [2,3].

For the production implementation:

1. Read the frozen accession manifest and divide it into bounded batches.
2. Download each batch into a temporary file, parse it, and reconcile returned IDs against requested IDs.
3. Save validated batches atomically, preferably compressed, with checksums and status in a download manifest.
4. Retry transient network and service errors with backoff. Use request pacing appropriate to the current NCBI policy and configured API access [2].
5. On restart, reuse completed batches. Do not silently rerun the live query and mix a changed result set into the same snapshot.
6. Finish with an explicit list of missing, failed, withdrawn, replaced or otherwise unresolved accessions.

Use smaller batches for large genome records or adapt to response size. An HTTP success response does not by itself establish a complete batch: error text, truncated records and missing IDs must be detected.

Archive the downloaded bytes and their SHA256 checksums. **Accession.version is necessary but not sufficient to freeze annotations**; record metadata may change without a sequence-version change. The raw snapshot is the authority for reproducing extraction.

## 4. Extract rbcL coding sequences

Process records with a GenBank-aware parser such as Biopython. Keep raw source records unchanged and write derived outputs separately.

### Identify the correct feature

Start with `CDS` features whose `/gene` qualifier matches `rbcL`, case-insensitively. Preserve feature qualifiers and the selection method. If the CDS lacks `/gene`, an associated rbcL gene feature or a matching large-subunit product annotation can identify a candidate for additional validation.

Treat product-name matching as a fallback with recorded evidence. Exclude the small subunit, rbcS, from this corpus. Do not silently accept all features containing the generic word “Rubisco.”

Handle exceptions explicitly:

- **Gene feature but no usable CDS:** retain the record and flag it for homology-based recovery. A gene span may contain introns or noncoding sequence.
- **No matching feature:** record a no-CDS result; do not treat the whole parent sequence as rbcL.
- **Multiple matching CDS features:** preserve each candidate with a unique feature identifier and flag the multiplicity. Do not silently choose the first one.
- **Undefined sequence or unresolved remote feature location:** resolve the referenced sequence where feasible, or record a failed extraction.
- **Pseudogene or exception annotation:** retain the provenance and route the candidate to review or exclusion from the main functional corpus.

A useful candidate ID is `accession.version:CDS:feature_index`, with the feature index defined relative to the archived record. This is a local snapshot identifier, not a new biological accession. Accept an overlapping-gene or product-name rescue only when the association is unambiguous; otherwise retain it in the review queue.

### Respect feature coordinates and translation annotations

Use `feature.extract(record.seq)` rather than slicing between minimum and maximum coordinates. Feature extraction handles strand orientation and supported compound locations, including exon joins and features crossing the circular origin. Preserve the location and its coordinate convention; Biopython coordinates are zero-based, end-exclusive [4].

Keep the raw extracted nucleotide sequence. Derive an analysis sequence with documented transformations:

1. Apply `/codon_start` as a one-based annotation: the leading offset is `codon_start - 1`.
2. Translate using `/transl_table` when present; document any fallback.
3. For annotated complete CDS, use complete-CDS translation checks, including start and terminal stop handling. Biopython's `feature.translate` can interpret these qualifiers [4].
4. Compare the computed translation with `/translation`, when supplied. Account for initiator-codon semantics and the omission of the terminal stop in the protein annotation.
5. Remove a verified terminal stop codon only from the analysis sequence if downstream tools require it. Record this transformation.

An annotated partial CDS needs separate handling. Preserve fuzzy boundaries and evaluate 5′/3′ completeness in the biological strand orientation. Report incomplete terminal codons and any trimming. Do not infer completeness solely from length or silently change frame to obtain a plausible translation.

Records with RNA-editing notes, `/transl_except`, or other translation exceptions require review. A mismatch between genomic translation and the annotated protein is not automatically a sequencing error. Do not silently edit genomic nucleotides to reproduce the protein annotation. Absence of `/translation` alone is also not grounds for rejection. The INSDC feature specification documents these annotation conventions [12].

For the primary genomic-substitution corpus, prefer genomic/plastid DNA and retain RNA-derived records separately. Do not interpret a difference caused by transcript processing or editing as a genomic mutation. Keep molecule type and this selection decision in the metadata.

## 5. Quality control and dataset tiers

Retain the acquired records and extracted candidates broadly, then construct explicitly named analysis subsets. Thresholds below are implementation starting points, not universal biological boundaries across Viridiplantae.

| Tier | Purpose | Proposed criteria |
|---|---|---|
| Complete CDS core | Main initial modeling corpus | Validated rbcL identity; complete coding boundaries; consistent translation; no unresolved frame/stop exceptions; high sequence quality |
| Near-complete CDS | Expanded corpus and sensitivity analyses | Valid frame and rbcL identity; high reference-aligned coverage, initially approximately 90% or greater; missing ends explicitly recorded |
| Partial/barcode | Additional observed-region coverage | Validated homologous region and frame where recoverable; no claim to recover unobserved sequence |
| Review/excluded | Audit trail and possible rescue | Pseudogenes, unresolved copies, internal stops, annotation conflicts, excessive ambiguity, or failed extraction |

For an initial clean core, requiring A/C/G/T-only sequence is a reasonable configurable choice. Keep ambiguous candidates and their counts separately so this decision can be revisited.

Use **1,350–1,500 nt only as a convenient initial length screen**. Completeness must ultimately be established from annotations, translation and alignment. Genuine lineage-specific differences should not be discarded just because they fall outside that range. Some green-algal records may need different handling from angiosperms.

Record quality metrics including extracted length, analysis length, ambiguous-base count, translation agreement, internal stops, frame remainder, aligned coverage, missing ends, and identity/coverage to a documented rbcL reference. Keep the reference accession/version and site-number mapping.

Do not impute missing barcode sequence from a reference. In ancestral reconstruction, unobserved positions remain missing data, not evidence of an unchanged reference state.

### Why short barcodes are insufficient for the principal analysis

Common rbcL-a barcodes cover approximately 550–600 nt at the 5′ end [5]. They omit much of the protein, including published C4-associated positions such as residues 309 and 328 [6]. A very large barcode collection may therefore supply little direct information about the adaptive changes of greatest interest.

Prioritize complete and near-complete CDS for the initial analysis. Any later use of partials should respect observed coverage and the protein model's missing-context behavior.

## 6. Metadata and duplicate handling

Write one metadata row per extracted candidate, keyed by the same unique ID used in FASTA. Preserve the underlying record accession separately. Keep at least the following fields, using explicit missing values when information was not submitted.

| Category | Fields |
|---|---|
| Provenance | Candidate ID, parent accession/version, retrieval timestamp, query/run ID, raw-file location and checksum, feature index |
| Source record | Definition/title, record length, molecule type, organelle qualifier, GenBank/RefSeq classification |
| Taxonomy | Organism name, source taxid, lineage, species/genus/family/order, analysis-clade assignment |
| Sample | Voucher, isolate/strain/cultivar where available, collection date, country or geo_loc_name, latitude/longitude, isolation source |
| Cross-references | Protein accession, BioSample, BioProject, associated publication identifiers where available |
| CDS annotation | Gene/product, feature location and strand, codon_start, transl_table, completeness, pseudo/pseudogene and exception qualifiers |
| Quality control | Raw/analysis CDS lengths, ambiguity, translation validation, coverage, filtering decision and reason |
| Grouping | Exact-nucleotide hash, duplicate group, representative ID, source-record relationships |
| Traits added later | C3/C4/CAM/unknown, trait source, supporting citation, annotation confidence |

GenBank source qualifiers define fields such as collection date, specimen voucher and geographic origin [7]. Record update/submission dates must not be substituted for specimen collection dates. Collection locality also should not automatically be treated as the species' native climatic niche.

Get taxids from source cross-references and obtain lineage/rank information from NCBI Taxonomy as needed. Cache taxonomy lookups and record their retrieval date. Preserve original organism names alongside any harmonized names.

### Separate technical duplication from biological sampling

Keep all acquisition provenance, then create an explicit mapping to modeling representatives.

- Detect RefSeq/GenBank versions of the same underlying record using available source relationships and sequence/metadata evidence.
- Calculate exact **nucleotide** sequence hashes after clearly specified normalization.
- Preserve synonymous differences. Amino-acid clustering would discard variation needed for nucleotide substitution modeling.
- Keep a many-to-one mapping if identical nucleotide sequences are represented by one sequence object.
- Do not erase distinct taxa or specimens merely because their rbcL sequences are identical. Their labels and position in a broader phylogeny may still matter.
- Flag conflicting taxonomy among identical sequences; sequence identity alone is not proof that either label is incorrect.

For within-clade tree construction, choose representatives according to a documented sampling policy. Distinguish removal of duplicate database records from removal of genuinely separate biological samples. Avoid counting technical copies as independent evolutionary events.

## 7. Initial phylogenetic and evaluation strategy

The collection should remain broad. For inference, start with several well-sampled, coherent clades and combine their substitution examples rather than immediately forcing all green plants into one reconstruction.

Priorities include grasses (Poaceae), sedges (Cyperaceae), Amaranthaceae, and selected additional angiosperm families. Ferns, gymnosperms and green algae can provide progressively broader comparisons.

Implementation considerations:

- Align proteins and map back to nucleotide codons, or use an equivalent codon-aware alignment procedure.
- Preserve a mapping between alignment columns, reference residues and each sequence's nucleotide coordinates.
- Check alignment quality, phylogenetic resolution and ancestral-state uncertainty before emitting training labels.
- rbcL is conserved; many species may have identical sequences or poorly resolved relationships. Retain uncertainty rather than interpreting arbitrary resolutions as strongly supported events.
- For branches containing several substitutions, their within-branch order is generally unknown. Do not present an arbitrary ordering as observed single-step history; use the manuscript's explicit reconstruction/ordering policy and examine its sensitivity.
- Partition training and evaluation by clades, accounting for duplicate records and shared evolutionary events. Random accession splits are vulnerable to close-relative leakage.

The strongest targeted adaptive evaluation would hold out **independent origins of C4 photosynthesis**, then test whether the model anticipates their recurrent substitutions. C3/C4 labels must come from supported trait information, not simply family membership. Label unknown states explicitly.

This is an evaluation proposal, not a guarantee of predictability from sequence alone. A change in physiology or environment can alter selective preferences before that change is apparent in the parent rbcL sequence. Conditioning on photosynthetic type would be a useful later comparison.

## 8. Additional findings and resources

### DB4Q2: useful comparison and acquisition cross-check

The July 2025 update provides a non-dereplicated green-plant rbcL FASTA and taxonomy TSV [1,8]. The original files were downloaded and their archive checksums verified during reconnaissance.

| Scope | All sequences | Length 1,350–1,500 nt |
|---|---:|---:|
| Viridiplantae | 287,040 | 79,727 |
| Angiosperms, using the supplied Magnoliopsida assignment | 238,462 | 72,854 |

The full collection contains 86,572 distinct supplied species labels. These are not counts of independently validated species or unique nucleotide sequences. Its median sequence length is 705 nt, and 160,784 records are shorter than 1,000 nt. “Full database” means non-dereplicated, not full-length CDS.

Original filenames:

```text
NCBI_rbcL_Viridiplantae_fasta_file_2025_07_01.fasta
NCBI_rbcL_Viridiplantae_taxonomic_lineages_2025_07_01.tsv
```

FASTA IDs are accession.version identifiers. The headerless TSV has two columns: accession.version and a semicolon-separated seven-rank taxonomy. The ID sets match exactly but row order differs. Join by accession. The TSV does not contain taxids, vouchers, collection dates, locations or photosynthetic types.

This resource is a useful independent comparison for the selected GenBank harvest. It should not replace the chosen primary acquisition route or be concatenated with it without accession/sequence reconciliation. The source license is CC BY 4.0; retain attribution.

### C3/C4 adaptation benchmarks

**Parto and Lartillot (2018), Amaranthaceae.** The released dataset comprises 179 rbcL DNA sequences of 1,341 bp, corresponding to residues 22–468: 84 C4 and 95 C3 species. It includes an [alignment](https://doi.org/10.1371/journal.pone.0192697.s004) and [species/phenotype table](https://doi.org/10.1371/journal.pone.0192697.s003). The study uses Halpern–Bruno mutation–selection models and contrasts shifts in amino-acid preferences with dN/dS-based detection. It supplies a particularly relevant small, labeled benchmark [6].

**Christin et al. (2008), monocots.** This study examines 23 independent monocot C4 lineages and identifies eight codons involved in parallel changes under positive selection. Its supplementary accession and taxon information can seed trait annotation and focused analyses of grasses and sedges [9]. Published selection signals are comparison targets, not perfect fitness ground truth.

**Leung et al. (2026), thermal adaptation.** A Dryad archive contains nucleotide sequences, accession tables, environmental summaries and analysis materials for Viburnum, Limonium, Pinus and Dryopteris. This offers a complementary comparison spanning angiosperms, conifers and ferns. Raw GenBank downloads are omitted, but retrieval scripts are supplied [10].

### Optional expansion beyond the selected green-plant scope

For a later microbial collection, `rbcL[Gene Name] OR cbbL[Gene Name]` returned 412,779 records across taxa. `cbbL` adds Form I annotations; `cbbM` encodes Form II [11]. Rubisco forms and Rubisco-like homologs need explicit curation before combining datasets. Cyanobacteria are outside Viridiplantae and therefore are not part of the selected primary query.

A separate discovery audit could compare gene-name results against title/product-name searches and similarity searches of incompletely annotated assemblies. Keep additions labeled by acquisition method rather than silently changing the definition of the original corpus.

## 9. Requested implementation deliverables

Implement the pipeline in independent, resumable stages: search, fetch, extract, taxonomy enrichment, quality control, duplicate mapping, and clade export. Integrate with the existing repository's workflow system where appropriate.

| Output | Contents |
|---|---|
| `metadata/search.json` | Exact query, translated query, count, date and configuration |
| `metadata/record-accessions.txt` | Frozen accession/version list |
| `metadata/download-manifest.tsv` | Batch/record download state, checksums and unresolved IDs |
| `raw/records/*.gb.gz` | Archived annotated nucleotide records |
| `processed/rbcl-extracted.fna` | Raw extracted candidate coding-region sequences |
| `processed/rbcl-core.fna` and `.faa` | Validated complete CDS core and translations |
| `processed/rbcl-near-complete.fna` | Accepted near-complete sequences, with coverage metadata |
| `processed/rbcl-partial.fna` | Validated partial sequences retained separately |
| `processed/rbcl-metadata.tsv` | Candidate-level metadata and quality metrics |
| `processed/rbcl-duplicate-map.tsv` | Original candidates mapped to analysis representatives |
| `reports/exclusions.tsv` | Excluded/unresolved candidates and explicit reasons |
| `reports/corpus-summary.json` | Counts by processing stage, clade, completeness and source type |
| `processed/clades/` | Clade-specific sequence exports and corresponding metadata |

Keep output conventions stable, including whether terminal stops are present in each FASTA. Raw and analysis IDs must remain joinable.

Before scaling up, run a small pilot containing standalone complete genes, short barcodes, complete plastomes, reverse-strand features, and any available compound or exceptional annotations. Verify that plastome-derived output contains only rbcL, metadata joins are correct, translations reconcile, and an interrupted download resumes without duplication.

The final report should reconcile records requested, records received, matching CDS features, extracted candidates, complete/near-complete/partial candidates, duplicate groups, and exclusions. A record-to-feature count mismatch can be legitimate, but its reason must be visible. Report gene recovery from complete plastomes separately to demonstrate that this major source was retained.

## 10. Sources

1. Dubois et al. (2022). *A detailed workflow to develop QIIME2-formatted reference databases for taxonomic analysis of DNA metabarcoding data.* BMC Genomic Data. <https://doi.org/10.1186/s12863-022-01067-5>
2. NCBI. *Entrez Programming Utilities Help: usage guidelines and API access.* <https://www.ncbi.nlm.nih.gov/books/NBK25497/>
3. NCBI. *Entrez Direct: E-utilities on the Unix Command Line* and *E-utilities In-Depth*. <https://www.ncbi.nlm.nih.gov/books/NBK179288/>; <https://www.ncbi.nlm.nih.gov/books/NBK25499/>
4. Biopython. *Bio.SeqFeature documentation.* <https://biopython.org/docs/latest/api/Bio.SeqFeature.html>
5. Kress and Erickson (2007). *A Two-Locus Global DNA Barcode for Land Plants: The Coding rbcL Gene Complements the Non-Coding trnH-psbA Spacer Region.* PLOS ONE. <https://doi.org/10.1371/journal.pone.0000508>
6. Parto and Lartillot (2018). *Molecular adaptation in Rubisco: Discriminating between convergent evolution and positive selection using mechanistic and classical codon models.* PLOS ONE. <https://doi.org/10.1371/journal.pone.0192697>
7. NCBI. *GenBank Source Modifiers.* <https://submit.ncbi.nlm.nih.gov/help/genbank/source_modifiers>
8. Dubois. *Plant ITS2 and rbcL reference databases + Development scripts (DB4Q2)*, version 5, July 2025. <https://doi.org/10.6084/m9.figshare.17040680.v5>; <https://figshare.com/articles/online_resource/QIIME2_RefDB_development_zip/17040680>
9. Christin et al. (2008). *Evolutionary Switch and Genetic Convergence on rbcL following the Evolution of C4 Photosynthesis.* Molecular Biology and Evolution 25:2361–2368. <https://academic.oup.com/mbe/article/25/11/2361/1086197>; <https://pubmed.ncbi.nlm.nih.gov/18695049/>
10. Leung, Chang and Sage (2026). *Data from: Convergence, stability, and thermal adaptation in the rubisco large subunit in plants.* Dryad, published June 4, 2026. <https://doi.org/10.5061/dryad.h44j0zq1z>
11. *Deduced amino acid sequence, functional expression, and unique enzymatic properties of the form I and form II ribulose bisphosphate carboxylase/oxygenase from the chemoautotrophic bacterium Thiobacillus denitrificans.* Journal of Bacteriology (1996). <https://pubmed.ncbi.nlm.nih.gov/8550452/>
12. INSDC. *Feature Table Definition.* <https://www.insdc.org/submitting-standards/feature-table/>

Database-count provenance: direct NCBI ESearch requests made on October 8, 2026 Pacific / October 9 UTC. DB4Q2 length and metadata counts were computed directly from the downloaded July 2025 files. Neither set of discovery counts should be interpreted as the size of the final quality-controlled modeling corpus.
