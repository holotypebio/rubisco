#!/usr/bin/env python3
"""
Download bacterial genomes from NCBI by phylum using the NCBI Datasets CLI.

This script downloads representative/complete bacterial genomes for a specific
phylum, prioritizing RefSeq representative genomes for broad phylogenetic coverage.

Supports two download modes:
- Direct (default for small downloads): Single zip download and extract
- Dehydrated (for large phyla): Download metadata first, then rehydrate files

Usage:
    # Direct download (small phyla)
    python download_genomes.py \
        --phylum cyanobacteriota \
        --output-dir data/cyanobacteriota/genomes \
        --max-genomes 500

    # Dehydrated download (large phyla, more reliable)
    python download_genomes.py \
        --phylum pseudomonadota \
        --output-dir data/pseudomonadota/genomes \
        --max-genomes 0 \
        --dehydrated
"""

import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

import zstandard as zstd


# Phylum name mappings (common name -> NCBI taxon name)
PHYLUM_NAMES = {
    'pseudomonadota': 'Pseudomonadota',
    'proteobacteria': 'Pseudomonadota',  # Alias
    'bacillota': 'Bacillota',
    'firmicutes': 'Bacillota',  # Alias
    'actinomycetota': 'Actinomycetota',
    'actinobacteria': 'Actinomycetota',  # Alias
    'bacteroidota': 'Bacteroidota',
    'bacteroidetes': 'Bacteroidota',  # Alias
    'cyanobacteriota': 'Cyanobacteriota',
    'cyanobacteria': 'Cyanobacteriota',  # Alias
    'spirochaetota': 'Spirochaetota',
    'spirochaetes': 'Spirochaetota',  # Alias
    'tenericutes': 'Tenericutes',
    'chloroflexota': 'Chloroflexota',
    'chloroflexi': 'Chloroflexota',  # Alias
    'deinococcota': 'Deinococcota',
    'deinococcus-thermus': 'Deinococcota',  # Alias
    'fusobacteriota': 'Fusobacteriota',
    'fusobacteria': 'Fusobacteriota',  # Alias
    'verrucomicrobiota': 'Verrucomicrobiota',
    'verrucomicrobia': 'Verrucomicrobiota',  # Alias
    'planctomycetota': 'Planctomycetota',
    'planctomycetes': 'Planctomycetota',  # Alias
    'chlamydiota': 'Chlamydiota',
    'chlamydiae': 'Chlamydiota',  # Alias
    'aquificota': 'Aquificota',
    'aquificae': 'Aquificota',  # Alias
    'thermotogota': 'Thermotogota',
    'thermotogae': 'Thermotogota',  # Alias
}


def get_taxon_name(phylum: str) -> str:
    """Convert phylum input to NCBI taxon name."""
    phylum_lower = phylum.lower().strip()
    if phylum_lower in PHYLUM_NAMES:
        return PHYLUM_NAMES[phylum_lower]
    # If not found, return as-is (user might provide exact taxon name)
    return phylum


def compress_to_zstd(src_path: str, dst_path: str, level: int = 3):
    """Compress a file to zstd format."""
    cctx = zstd.ZstdCompressor(level=level)
    with open(src_path, 'rb') as src:
        with open(dst_path, 'wb') as dst:
            cctx.copy_stream(src, dst)


def run_datasets_download(taxon: str, output_zip: str, genome_type: str,
                          max_genomes: int, dehydrated: bool = False) -> dict:
    """
    Run NCBI datasets download command.

    Args:
        taxon: NCBI taxon name
        output_zip: Path for output zip file
        genome_type: 'complete', 'representative', or 'all'
        max_genomes: Maximum genomes to download (0 = unlimited)
        dehydrated: If True, download dehydrated package (metadata only)

    Returns dict with download stats.
    """
    cmd = [
        'datasets', 'download', 'genome', 'taxon', taxon,
        '--assembly-source', 'RefSeq',
        '--include', 'genome',
        '--filename', output_zip,
    ]

    # Add dehydrated flag for large downloads
    if dehydrated:
        cmd.append('--dehydrated')

    # Add filters based on genome type
    if genome_type == 'complete':
        cmd.extend(['--assembly-level', 'complete'])
    elif genome_type == 'representative':
        cmd.extend(['--reference'])

    # Limit number of genomes if specified
    # Note: datasets CLI doesn't have a direct --limit, so we'll filter after

    print(f"Running: {' '.join(cmd)}", file=sys.stderr)

    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        print(f"Error: datasets command returned {result.returncode}", file=sys.stderr)
        print(f"stderr: {result.stderr}", file=sys.stderr)
        return {'success': False, 'error': result.stderr}

    if not os.path.exists(output_zip):
        return {'success': False, 'error': 'Output zip file not created'}

    return {'success': True}


def extract_and_organize_genomes(zip_path: str, output_dir: str,
                                  max_genomes: int) -> dict:
    """
    Extract genome files from NCBI datasets zip and organize them.

    Returns dict with extraction stats.
    """
    stats = {
        'total_extracted': 0,
        'assemblies': [],
    }

    Path(output_dir).mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(zip_path, 'r') as zf:
        # Find all genome FASTA files
        genome_files = [
            f for f in zf.namelist()
            if f.endswith('.fna') and '/data/' in f
        ]

        # Limit if requested
        if max_genomes > 0 and len(genome_files) > max_genomes:
            # Sort by name for reproducibility, then take first N
            genome_files = sorted(genome_files)[:max_genomes]

        for genome_file in genome_files:
            # Extract accession from path
            # Path format: ncbi_dataset/data/GCF_xxxxx/GCF_xxxxx_genomic.fna
            parts = genome_file.split('/')
            if len(parts) >= 3:
                accession = parts[-2]  # e.g., GCF_000005845.2
            else:
                accession = Path(genome_file).stem

            # Extract and compress to output directory
            output_path = os.path.join(output_dir, f"{accession}.fna.zst")
            cctx = zstd.ZstdCompressor(level=3)

            with zf.open(genome_file) as src:
                with open(output_path, 'wb') as dst:
                    cctx.copy_stream(src, dst)

            stats['total_extracted'] += 1
            stats['assemblies'].append(accession)

            if stats['total_extracted'] % 100 == 0:
                print(f"  Extracted {stats['total_extracted']} genomes...",
                      file=sys.stderr)

    return stats


def rehydrate_and_organize_genomes(extract_dir: str, output_dir: str,
                                    max_genomes: int, max_workers: int = 10) -> dict:
    """
    Rehydrate a dehydrated NCBI datasets package and organize genome files.

    This is the key function for handling large downloads reliably:
    1. The dehydrated package contains metadata + file URLs
    2. `datasets rehydrate` fetches actual files with retry logic
    3. We then copy genome files to the output directory

    Args:
        extract_dir: Directory containing unzipped dehydrated package
        output_dir: Final output directory for genome files
        max_genomes: Maximum genomes to keep (0 = all)
        max_workers: Number of parallel download workers (1-30)

    Returns dict with extraction stats.
    """
    stats = {
        'total_extracted': 0,
        'assemblies': [],
        'rehydrate_success': False,
    }

    Path(output_dir).mkdir(parents=True, exist_ok=True)

    # Run datasets rehydrate
    cmd = [
        'datasets', 'rehydrate',
        '--directory', extract_dir,
        '--max-workers', str(max_workers),
        '--no-progressbar',  # More stable for large downloads
    ]

    print(f"Rehydrating: {' '.join(cmd)}", file=sys.stderr)
    print(f"This may take a while for large phyla...", file=sys.stderr)

    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        print(f"Warning: rehydrate command returned {result.returncode}", file=sys.stderr)
        print(f"stderr: {result.stderr}", file=sys.stderr)
        # Don't fail immediately - some files may have been downloaded
        # Continue to collect what we have

    stats['rehydrate_success'] = (result.returncode == 0)

    # Find all downloaded genome files
    data_dir = os.path.join(extract_dir, 'ncbi_dataset', 'data')
    if not os.path.isdir(data_dir):
        print(f"Error: Data directory not found: {data_dir}", file=sys.stderr)
        return stats

    # Find all .fna files in the data directory
    genome_files = []
    for root, dirs, files in os.walk(data_dir):
        for f in files:
            if f.endswith('.fna'):
                genome_files.append(os.path.join(root, f))

    print(f"Found {len(genome_files)} genome files after rehydration", file=sys.stderr)

    # Limit if requested
    if max_genomes > 0 and len(genome_files) > max_genomes:
        # Sort by name for reproducibility, then take first N
        genome_files = sorted(genome_files)[:max_genomes]
        print(f"Limiting to {max_genomes} genomes as requested", file=sys.stderr)

    # Compress genome files to output directory
    for genome_path in genome_files:
        # Extract accession from parent directory (always the accession folder)
        parts = genome_path.split(os.sep)
        accession = parts[-2] if len(parts) >= 2 else Path(genome_path).stem

        # Compress to output directory
        output_path = os.path.join(output_dir, f"{accession}.fna.zst")
        compress_to_zstd(genome_path, output_path)

        stats['total_extracted'] += 1
        stats['assemblies'].append(accession)

        if stats['total_extracted'] % 100 == 0:
            print(f"  Organized {stats['total_extracted']} genomes...",
                  file=sys.stderr)

    return stats


def download_genomes(phylum: str, output_dir: str, max_genomes: int,
                     genome_type: str, stats_file: str = None,
                     dehydrated: bool = False, max_workers: int = 10):
    """
    Download bacterial genomes for a phylum from NCBI.

    Args:
        phylum: Phylum name (e.g., 'pseudomonadota')
        output_dir: Directory to save genome files
        max_genomes: Maximum genomes to download (0 = all)
        genome_type: 'complete', 'representative', or 'all'
        stats_file: Optional path to write download statistics
        dehydrated: Use dehydrated download mode (recommended for large phyla)
        max_workers: Number of parallel workers for rehydration (1-30)

    Returns:
        Number of genomes downloaded
    """
    taxon = get_taxon_name(phylum)
    mode = "dehydrated" if dehydrated else "direct"
    print(f"Downloading {genome_type} genomes for {taxon} (phylum: {phylum}, mode: {mode})",
          file=sys.stderr)

    # Create temp directory for download
    # Note: For dehydrated mode, we need more space for the extracted files
    tmpdir = tempfile.mkdtemp()

    try:
        zip_path = os.path.join(tmpdir, 'ncbi_dataset.zip')

        # Download (dehydrated or direct)
        download_result = run_datasets_download(
            taxon, zip_path, genome_type, max_genomes, dehydrated=dehydrated
        )

        if not download_result.get('success', False):
            print(f"Error: Download failed - {download_result.get('error', 'Unknown error')}",
                  file=sys.stderr)

            # Write stats even on failure
            if stats_file:
                Path(stats_file).parent.mkdir(parents=True, exist_ok=True)
                with open(stats_file, 'w') as f:
                    f.write(f"Phylum: {phylum}\n")
                    f.write(f"Taxon: {taxon}\n")
                    f.write(f"Mode: {mode}\n")
                    f.write(f"Status: FAILED\n")
                    f.write(f"Error: {download_result.get('error', 'Unknown')}\n")

            return 0

        if dehydrated:
            # Dehydrated mode: unzip, then rehydrate
            extract_dir = os.path.join(tmpdir, 'extracted')
            os.makedirs(extract_dir, exist_ok=True)

            print(f"Unzipping dehydrated package...", file=sys.stderr)
            result = subprocess.run(
                ['unzip', '-o', zip_path, '-d', extract_dir],
                capture_output=True, text=True
            )
            if result.returncode != 0:
                print(f"Warning: unzip returned {result.returncode}", file=sys.stderr)
                print(f"stderr: {result.stderr}", file=sys.stderr)

            # Rehydrate and organize
            print(f"Rehydrating and organizing genomes to {output_dir}", file=sys.stderr)
            extract_stats = rehydrate_and_organize_genomes(
                extract_dir, output_dir, max_genomes, max_workers
            )
        else:
            # Direct mode: extract from zip
            print(f"Extracting genomes to {output_dir}", file=sys.stderr)
            extract_stats = extract_and_organize_genomes(
                zip_path, output_dir, max_genomes
            )

        print(f"Done! Extracted {extract_stats['total_extracted']} genomes",
              file=sys.stderr)

        # Write stats
        if stats_file:
            Path(stats_file).parent.mkdir(parents=True, exist_ok=True)
            with open(stats_file, 'w') as f:
                f.write(f"Phylum: {phylum}\n")
                f.write(f"Taxon: {taxon}\n")
                f.write(f"Genome type: {genome_type}\n")
                f.write(f"Download mode: {mode}\n")
                f.write(f"Max genomes requested: {max_genomes}\n")
                f.write(f"Total extracted: {extract_stats['total_extracted']}\n")
                if dehydrated:
                    f.write(f"Rehydration success: {extract_stats.get('rehydrate_success', 'N/A')}\n")
                f.write(f"\nAssemblies ({len(extract_stats['assemblies'])}):\n")
                for acc in sorted(extract_stats['assemblies'])[:50]:  # First 50
                    f.write(f"  {acc}\n")
                if len(extract_stats['assemblies']) > 50:
                    f.write(f"  ... and {len(extract_stats['assemblies']) - 50} more\n")

        return extract_stats['total_extracted']

    finally:
        # Clean up temp directory
        # For very large downloads, this can take a while
        print(f"Cleaning up temporary files...", file=sys.stderr)
        shutil.rmtree(tmpdir, ignore_errors=True)


def main():
    parser = argparse.ArgumentParser(
        description='Download bacterial genomes from NCBI by phylum'
    )
    parser.add_argument('--phylum', required=True,
                        help='Bacterial phylum name (e.g., pseudomonadota, bacillota)')
    parser.add_argument('--output-dir', required=True,
                        help='Output directory for genome files')
    parser.add_argument('--max-genomes', type=int, default=500,
                        help='Maximum number of genomes to download (0 = all)')
    parser.add_argument('--genome-type', choices=['complete', 'representative', 'all'],
                        default='complete',
                        help='Type of genomes to download')
    parser.add_argument('--stats', help='Output stats file')
    parser.add_argument('--dehydrated', action='store_true',
                        help='Use dehydrated download mode (recommended for large phyla). '
                             'Downloads metadata first, then fetches files with retry logic.')
    parser.add_argument('--max-workers', type=int, default=10,
                        help='Number of parallel workers for rehydration (1-30, default: 10)')

    args = parser.parse_args()

    # Validate max-workers
    if args.max_workers < 1 or args.max_workers > 30:
        print(f"Error: --max-workers must be between 1 and 30", file=sys.stderr)
        sys.exit(1)

    count = download_genomes(
        args.phylum,
        args.output_dir,
        args.max_genomes,
        args.genome_type,
        args.stats,
        dehydrated=args.dehydrated,
        max_workers=args.max_workers
    )

    if count == 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
