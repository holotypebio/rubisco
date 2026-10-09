#!/usr/bin/env python3
"""
Collect GTDB-Tk marker extraction output and reorganize into per-marker directories.

GTDB-Tk's `identify` outputs marker genes in:
    results/gtdbtk/identify/intermediate_results/marker_genes/{genome_id}/

This script collects NUCLEOTIDE sequences for each marker across genomes:
    results/markers/{marker_id}/sequences.fasta
    results/markers/{marker_id}/metadata.tsv

When a genome has multiple copies of a marker, selects the one closest to
the expected length (median length from single-copy reference).
"""

import argparse
import os
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def get_reference_lengths(gtdbtk_dir: str) -> dict:
    """
    Get expected nucleotide lengths for each marker from single_copy_fasta.

    Uses median protein length * 3 as expected nucleotide length.
    """
    single_copy_dir = os.path.join(
        gtdbtk_dir, 'identify', 'intermediate_results', 'single_copy_fasta', 'bac120'
    )

    ref_lengths = {}

    if not os.path.exists(single_copy_dir):
        print(f"Warning: single_copy_fasta not found, will use first sequence for duplicates",
              file=sys.stderr)
        return ref_lengths

    for marker_file in os.listdir(single_copy_dir):
        if not (marker_file.endswith('.fa') or marker_file.endswith('.faa')):
            continue

        marker_id = marker_file.rsplit('.', 1)[0]
        filepath = os.path.join(single_copy_dir, marker_file)

        lengths = []
        for record in SeqIO.parse(filepath, "fasta"):
            lengths.append(len(record.seq))

        if lengths:
            # Median protein length * 3 = expected nucleotide length
            ref_lengths[marker_id] = median(lengths) * 3

    print(f"Loaded reference lengths for {len(ref_lengths)} markers", file=sys.stderr)
    return ref_lengths


def parse_tophit_file(filepath: str) -> tuple:
    """
    Parse a GTDB-Tk tophit TSV file to get gene_id -> marker_id mapping.

    Returns tuple of (gene_to_marker dict, success bool)
    """
    gene_to_marker = {}
    try:
        with open(filepath, 'r') as f:
            next(f)  # Skip header
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) >= 2:
                    gene_id = parts[0]
                    hit_parts = parts[1].split(',')
                    if hit_parts:
                        marker_id = hit_parts[0]
                        gene_to_marker[gene_id] = marker_id
        return gene_to_marker, True
    except Exception as e:
        print(f"Warning: Error parsing {filepath}: {e}", file=sys.stderr)
        return gene_to_marker, False


def load_nucleotide_sequences(fna_path: str) -> tuple:
    """
    Load nucleotide sequences from a FASTA file.

    Returns tuple of (sequences dict, success bool)
    """
    sequences = {}
    try:
        for record in SeqIO.parse(fna_path, "fasta"):
            gene_id = record.id.split()[0]
            sequences[gene_id] = record
        return sequences, True
    except Exception as e:
        print(f"Warning: Error loading {fna_path}: {e}", file=sys.stderr)
        return sequences, False


def extract_phylum_from_genome_id(genome_id: str, phyla: list) -> str:
    """Extract phylum from genome ID prefix."""
    genome_lower = genome_id.lower()
    for phylum in phyla:
        if genome_lower.startswith(phylum.lower() + '_'):
            return phylum.capitalize()
    return 'Unknown'


def select_best_sequence(sequences: list, ref_length: float) -> tuple:
    """
    Select the sequence closest to reference length.

    Args:
        sequences: list of (genome_id, SeqRecord) tuples
        ref_length: expected nucleotide length

    Returns:
        (genome_id, SeqRecord) tuple for best sequence
    """
    if not sequences:
        return None
    if len(sequences) == 1 or ref_length is None:
        return sequences[0]

    # Sort by distance from reference length
    sorted_seqs = sorted(sequences, key=lambda x: abs(len(x[1].seq) - ref_length))
    return sorted_seqs[0]


def collect_markers_nucleotide(gtdbtk_dir: str, output_dir: str, phyla: list,
                                stats_file: str = None):
    """
    Collect nucleotide marker sequences from GTDB-Tk output.
    """
    marker_genes_dir = os.path.join(
        gtdbtk_dir, 'identify', 'intermediate_results', 'marker_genes'
    )

    if not os.path.exists(marker_genes_dir):
        sys.exit(f"Error: marker_genes directory not found: {marker_genes_dir}")

    # Get reference lengths for selecting best duplicates
    ref_lengths = get_reference_lengths(gtdbtk_dir)

    print(f"Scanning GTDB-Tk output: {marker_genes_dir}", file=sys.stderr)

    # Collect all sequences per marker per genome
    # marker_id -> genome_id -> list of SeqRecords
    markers = defaultdict(lambda: defaultdict(list))
    parse_errors = 0
    load_errors = 0

    genome_dirs = [d for d in os.listdir(marker_genes_dir)
                   if os.path.isdir(os.path.join(marker_genes_dir, d))]

    print(f"Found {len(genome_dirs)} genome directories", file=sys.stderr)

    for i, genome_id in enumerate(sorted(genome_dirs)):
        genome_dir = os.path.join(marker_genes_dir, genome_id)

        pfam_tophit = os.path.join(genome_dir, f"{genome_id}_pfam_tophit.tsv")
        tigrfam_tophit = os.path.join(genome_dir, f"{genome_id}_tigrfam_tophit.tsv")
        fna_file = os.path.join(genome_dir, f"{genome_id}_protein.fna")

        if not os.path.exists(fna_file):
            continue

        gene_to_marker = {}
        if os.path.exists(pfam_tophit):
            pfam_markers, ok = parse_tophit_file(pfam_tophit)
            gene_to_marker.update(pfam_markers)
            if not ok:
                parse_errors += 1
        if os.path.exists(tigrfam_tophit):
            tigrfam_markers, ok = parse_tophit_file(tigrfam_tophit)
            gene_to_marker.update(tigrfam_markers)
            if not ok:
                parse_errors += 1

        if not gene_to_marker:
            continue

        nt_sequences, ok = load_nucleotide_sequences(fna_file)
        if not ok:
            load_errors += 1

        for gene_id, marker_id in gene_to_marker.items():
            if gene_id in nt_sequences:
                markers[marker_id][genome_id].append(nt_sequences[gene_id])

        if (i + 1) % 200 == 0:
            print(f"  Processed {i + 1}/{len(genome_dirs)} genomes...", file=sys.stderr)

    print(f"Found {len(markers)} marker types", file=sys.stderr)

    # Write per-marker files, selecting best sequence for each genome
    Path(output_dir).mkdir(parents=True, exist_ok=True)

    stats = {
        'total_markers': len(markers),
        'markers_written': 0,
        'total_sequences': 0,
        'duplicates_resolved': 0,
        'marker_counts': {},
        'phylum_counts': defaultdict(int),
        'parse_errors': parse_errors,
        'load_errors': load_errors,
    }

    for marker_id in sorted(markers.keys()):
        marker_dir = os.path.join(output_dir, marker_id)
        Path(marker_dir).mkdir(parents=True, exist_ok=True)

        ref_len = ref_lengths.get(marker_id)
        sequences = []
        metadata_rows = []

        for genome_id, seq_list in markers[marker_id].items():
            if len(seq_list) > 1:
                stats['duplicates_resolved'] += 1
                # Select sequence closest to reference length
                best_seq = select_best_sequence(
                    [(genome_id, s) for s in seq_list],
                    ref_len
                )
                if best_seq:
                    _, nt_record = best_seq
                else:
                    continue
            else:
                nt_record = seq_list[0]

            new_record = SeqRecord(
                nt_record.seq,
                id=genome_id,
                description=f"{marker_id} from {genome_id}"
            )
            sequences.append(new_record)

            phylum = extract_phylum_from_genome_id(genome_id, phyla)
            metadata_rows.append({
                'genome_id': genome_id,
                'marker_id': marker_id,
                'phylum': phylum,
                'length': len(nt_record.seq),
            })
            stats['phylum_counts'][phylum] += 1

        if sequences:
            seq_path = os.path.join(marker_dir, 'sequences.fasta')
            SeqIO.write(sequences, seq_path, "fasta")

            meta_path = os.path.join(marker_dir, 'metadata.tsv')
            with open(meta_path, 'w') as f:
                f.write("genome_id\tmarker_id\tphylum\tlength\n")
                for row in metadata_rows:
                    f.write(f"{row['genome_id']}\t{row['marker_id']}\t"
                            f"{row['phylum']}\t{row['length']}\n")

            stats['markers_written'] += 1
            stats['total_sequences'] += len(sequences)
            stats['marker_counts'][marker_id] = len(sequences)

            if stats['markers_written'] % 20 == 0:
                print(f"  Written {stats['markers_written']} markers...", file=sys.stderr)

    print(f"\nDone! Collected {stats['total_sequences']} nucleotide sequences across "
          f"{stats['markers_written']} markers", file=sys.stderr)
    print(f"  Resolved {stats['duplicates_resolved']} duplicate entries by selecting "
          "closest to reference length", file=sys.stderr)

    if stats['parse_errors'] > 0 or stats['load_errors'] > 0:
        print(f"WARNING: {stats['parse_errors']} parse errors, {stats['load_errors']} load errors",
              file=sys.stderr)

    if stats_file:
        with open(stats_file, 'w') as f:
            f.write(f"Total markers found: {stats['total_markers']}\n")
            f.write(f"Markers with sequences: {stats['markers_written']}\n")
            f.write(f"Total sequences collected: {stats['total_sequences']}\n")
            f.write(f"Duplicates resolved: {stats['duplicates_resolved']}\n")
            f.write(f"\nSequences per phylum:\n")
            for phylum, count in sorted(stats['phylum_counts'].items()):
                f.write(f"  {phylum}: {count}\n")
            f.write(f"\nSequences per marker (top 20):\n")
            sorted_markers = sorted(stats['marker_counts'].items(),
                                    key=lambda x: -x[1])
            for marker_id, count in sorted_markers[:20]:
                f.write(f"  {marker_id}: {count}\n")
            if len(sorted_markers) > 20:
                f.write(f"  ... and {len(sorted_markers) - 20} more markers\n")


def main():
    parser = argparse.ArgumentParser(
        description='Collect GTDB-Tk marker output into per-marker directories (nucleotide sequences)'
    )
    parser.add_argument('--gtdbtk-dir', required=True,
                        help='GTDB-Tk output directory')
    parser.add_argument('--output-dir', required=True,
                        help='Output directory for per-marker files')
    parser.add_argument('--phyla', nargs='+', default=[],
                        help='List of phyla (for metadata extraction)')
    parser.add_argument('--stats', help='Output stats file')

    args = parser.parse_args()

    collect_markers_nucleotide(
        args.gtdbtk_dir,
        args.output_dir,
        args.phyla,
        args.stats
    )


if __name__ == "__main__":
    main()
