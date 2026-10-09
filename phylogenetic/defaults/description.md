### rbcL nt-full phylogeny of green plants

This dataset is a codon-aware phylogeny of **rbcL**, the plastid-encoded large subunit of Rubisco,
across Viridiplantae (land plants and green algae).

**Data.** The sequences are rbcL coding sequences extracted from NCBI Nucleotide records matching
`rbcL[Gene Name] AND txid33090[Organism:exp]`, frozen as a snapshot by the `ingest/` workflow.
- **Included:** complete CDS (`core`) and near-complete CDS covering at least 90% of spinach rbcL
  (`near_complete`).
- **Excluded:** RefSeq copies of GenBank records, and partial barcodes.
- **Deduplication:** identical sequences from the same species are collapsed to one tip. A
  near-complete sequence contained in a longer sequence of the same species is folded into it.
- **Taxonomy** comes from the NCBI taxdump archived with the snapshot.

**Methods.**
1. CDS are translated (table 11) and aligned as proteins with FAMSA, then back-translated to a
   codon alignment whose gaps are always whole codons.
2. Columns occupied by fewer than max(15, 0.1% of sequences) sequences are dropped, whole codons
   at a time.
3. The tree is inferred from the codon alignment with VeryFastTree (GTR+Γ, double precision).
   Branches shorter than 1e-6 are collapsed, and the tree is rooted on the edge that best
   separates Chlorophyta from Streptophyta.
4. Ancestral nucleotide sequences are reconstructed by joint maximum likelihood with TreeTime. A
   sequence's terminal gaps count as missing data only at ends where the CDS is partial; past an
   annotated start or stop codon they are real gaps.
5. Internal-node codons are made whole gaps or whole bases.
6. Branch mutations are taken from parent/child sequence differences. A tip's unobserved ends
   appear as gaps, never as inherited bases.
7. Amino-acid mutations are derived from the nucleotide reconstruction.

**Coordinates.** Positions are in the final codon alignment. `column_map.tsv` in the build outputs
maps each codon to spinach rbcL (NP_054944.1) residue numbers.
