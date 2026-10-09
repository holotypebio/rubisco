# rbcL reference

Spinach (*Spinacia oleracea*) rbcL, used by `scripts/extract_rbcl.py` for the
reference-alignment QC metrics (`ref_identity`, `ref_coverage`, `ref_aa_start/end`,
N/C-terminal extensions). Reference residue numbers are 1-based positions in
`NP_054944.1`, with the initiator Met as residue 1.

| file | source |
|---|---|
| `NP_054944.1.faa` | NCBI protein `NP_054944.1` (475 aa), EFetch `rettype=fasta` |
| `NC_002202.1_rbcL_53825-55252.fna` | NCBI nuccore `NC_002202.1:53825-55252` (+ strand, 1,428 nt including the stop codon) |

Fetched 2026-10-08. Checked at fetch time: the CDS translates (table 11) to exactly
`NP_054944.1` followed by a single terminal stop.
