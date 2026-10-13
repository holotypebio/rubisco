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
- **N-terminal extensions** that plastome annotators add by starting rbcL at an upstream ATG
  (`MSCREGL…`) are trimmed back to the Met aligned with spinach Met1.
- **Frameshifting read errors** (codons read out of frame relative to congeners), once
  reviewed, are masked as missing data.
- **Taxonomy** comes from the NCBI taxdump archived with the snapshot.

**Methods.**
1. CDS are translated (table 11) and aligned as proteins with FAMSA, then back-translated to a
   codon alignment whose gaps are always whole codons.
2. Columns occupied by fewer than max(15, 0.1% of sequences) sequences are dropped, whole codons
   at a time.
3. The tree is inferred from the codon alignment by maximum likelihood with IQ-TREE (GTR+F+Γ4),
   searched within 33 backbone splits from published phylogenies (Panicoideae, Chenopodiaceae and
   Cyperaceae tribe Abildgaardieae), starting from a VeryFastTree tree. Branches at IQ-TREE's
   1e-6 floor are collapsed except constraint splits, and the tree is rooted on
   the edge that best separates Chlorophyta from Streptophyta.
4. Ancestral nucleotide sequences are reconstructed by joint maximum likelihood with TreeTime. A
   sequence's terminal gaps count as missing data only at ends where the CDS is partial; past an
   annotated start or stop codon they are real gaps.
5. Internal-node codons are made whole gaps or whole bases.
6. Branch mutations are taken from parent/child sequence differences. Where a tip was not
   sequenced (a partial end), it carries its parent's reconstructed bases, the most likely
   state given the tree, so every tip reads as a full-length CDS. Past an annotated start or
   stop the gap is real and stays a gap.
7. Amino-acid mutations are derived from the nucleotide reconstruction.

**Coordinates.** Positions are in the final codon alignment. `column_map.tsv` in the build outputs
maps each codon to spinach rbcL (NP_054944.1) residue numbers.

**Photosynthetic pathway.** Each tip is labelled **C3**, **C4**, **C3-C4** (C2 and C4-like
intermediates) or **CAM** from published sources, joined on NCBI taxonomy:
- the C4 lineages and genera of Sage (2016, *J Exp Bot* 67:4039);
- grass genera and *Panicum* species from Osborne et al. (2014, *New Phytol* 204:441);
- C3-C4 species from Lundgren & Christin (2017, *J Exp Bot* 68:241);
- CAM genera from Gilman et al. (2023, *Ann Bot* 132:627);
- species-level surveys of sedges, bromeliads, *Euploca*, *Euphorbia*, *Suaeda*, *Atriplex* and
  Salsoleae.

**How labels are assigned:**
- Outside every listed C4 or CAM lineage a tip is C3 by default; `pathway_basis` records how
  each label was reached.
- Tips in genera with mixed pathways and no species-level record are left unlabelled.
- Ancestral states, including imputed states for unlabelled tips, are reconstructed with
  `augur traits` (TreeTime mugration), with equal equilibrium frequencies. Frequencies fitted
  to the tips (94% C3) placed C4 deep in the grasses, followed by large reversals.

