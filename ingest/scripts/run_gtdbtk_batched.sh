#!/bin/bash
set -euo pipefail

# Batched GTDB-Tk identify for large phyla.
# Decompresses genomes in batches, runs GTDB-Tk, then deletes decompressed files
# to avoid needing hundreds of GB for all decompressed genomes at once.
#
# Usage: ./run_gtdbtk_batched.sh <phylum_dir> [batch_size] [threads] [start_batch]
#   phylum_dir: path containing genomes/ subdirectory with .fna.zst files
#   batch_size: genomes per batch (default: 20000)
#   threads: CPU threads (default: 96)
#   start_batch: resume from this batch number (default: 1)
#
# Example:
#   ./run_gtdbtk_batched.sh /mnt/raid/bac120/ingest/bacillota 20000 96
#   ./run_gtdbtk_batched.sh /mnt/raid/bac120/ingest/pseudomonadota 20000 96 9  # resume from batch 9

if [ $# -lt 1 ]; then
    echo "Usage: $0 <phylum_dir> [batch_size] [threads] [start_batch]"
    echo "  phylum_dir: directory containing genomes/ with .fna.zst files"
    exit 1
fi

WORK_DIR="$1"
BATCH_SIZE="${2:-20000}"
THREADS="${3:-96}"
START_BATCH="${4:-1}"
PHYLUM=$(basename "$WORK_DIR")
GENOME_DIR="${WORK_DIR}/genomes"
GTDBTK_DATA="/data/gtdbtk/release226"

if [ ! -d "$GENOME_DIR" ]; then
    echo "Error: genome directory not found: $GENOME_DIR"
    exit 1
fi

# Output directories
MERGED_DIR="${WORK_DIR}/merged_genomes"
GTDBTK_DIR="${WORK_DIR}/gtdbtk"
MARKER_GENES_DIR="${GTDBTK_DIR}/identify/intermediate_results/marker_genes"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

mkdir -p "$MERGED_DIR" "$MARKER_GENES_DIR"

# Get sorted list of all compressed genomes (use find to avoid arg list too long)
mapfile -t ALL_GENOMES < <(find "$GENOME_DIR" -maxdepth 1 -name '*.fna.zst' -type f | sort)
TOTAL=${#ALL_GENOMES[@]}
NUM_BATCHES=$(( (TOTAL + BATCH_SIZE - 1) / BATCH_SIZE ))
echo "Phylum: $PHYLUM"
echo "Total genomes: $TOTAL"
echo "Batch size: $BATCH_SIZE"
echo "Number of batches: $NUM_BATCHES"
if [ "$START_BATCH" -gt 1 ]; then
    echo "Resuming from batch: $START_BATCH"
fi

BATCH=0
for (( START=0; START<TOTAL; START+=BATCH_SIZE )); do
    BATCH=$((BATCH + 1))
    END=$((START + BATCH_SIZE))
    if [ $END -gt $TOTAL ]; then END=$TOTAL; fi
    COUNT=$((END - START))

    # Skip completed batches when resuming
    if [ "$BATCH" -lt "$START_BATCH" ]; then
        echo "Skipping batch $BATCH (already complete)"
        continue
    fi

    echo ""
    echo "=========================================="
    echo "Batch $BATCH: genomes $((START+1))-$END of $TOTAL ($COUNT genomes)"
    echo "=========================================="
    date

    # 1. Decompress this batch
    echo "Decompressing $COUNT genomes..."
    printf '%s\n' "${ALL_GENOMES[@]:$START:$COUNT}" | \
        xargs -P "$THREADS" -I {} sh -c \
        'zstd -d -c "$1" > "'"$MERGED_DIR"'/'"$PHYLUM"'_$(basename "$1" .zst)"' _ {}

    DECOMPRESSED=$(find "$MERGED_DIR" -maxdepth 1 -name '*.fna' -type f | wc -l)
    echo "Decompressed $DECOMPRESSED genomes ($(du -sh "$MERGED_DIR" | cut -f1))"

    # 2. Run GTDB-Tk identify on this batch
    echo "Running GTDB-Tk identify..."
    export GTDBTK_DATA_PATH="$GTDBTK_DATA"

    gtdbtk identify \
        --genome_dir "$MERGED_DIR" \
        --out_dir "${WORK_DIR}/gtdbtk_batch_${BATCH}" \
        --extension fna \
        --write_single_copy_genes \
        --cpus "$THREADS"

    # 3. Move marker_genes to cumulative directory
    # Use find+mv to avoid ARG_MAX overflow with 20k+ genome subdirs
    echo "Moving marker genes to cumulative directory..."
    BATCH_MARKERS="${WORK_DIR}/gtdbtk_batch_${BATCH}/identify/intermediate_results/marker_genes"
    if [ -d "$BATCH_MARKERS" ]; then
        find "$BATCH_MARKERS" -maxdepth 1 -mindepth 1 -type d \
            -exec mv -t "$MARKER_GENES_DIR" {} +
    fi

    # Copy single_copy_fasta from first batch (needed for collect_markers reference lengths)
    BATCH_SINGLE_COPY="${WORK_DIR}/gtdbtk_batch_${BATCH}/identify/intermediate_results/single_copy_fasta"
    CUMULATIVE_SINGLE_COPY="${GTDBTK_DIR}/identify/intermediate_results/single_copy_fasta"
    if [ -d "$BATCH_SINGLE_COPY" ] && [ ! -d "$CUMULATIVE_SINGLE_COPY" ]; then
        cp -r "$BATCH_SINGLE_COPY" "$CUMULATIVE_SINGLE_COPY"
    fi

    # 4. Clean up: delete decompressed genomes and batch GTDB-Tk output
    echo "Cleaning up batch $BATCH..."
    find "$MERGED_DIR" -maxdepth 1 -name '*.fna' -type f -delete
    rm -rf "${WORK_DIR}/gtdbtk_batch_${BATCH}"

    CUMULATIVE=$(find "$MARKER_GENES_DIR" -maxdepth 1 -mindepth 1 -type d | wc -l)
    echo "Batch $BATCH complete. Cumulative marker genes: $CUMULATIVE"
    date

    # 5. Run collect_markers after each batch (overwrites previous, ensures usable output)
    echo "Running collect_markers (cumulative: $CUMULATIVE genomes)..."
    python3 "${SCRIPT_DIR}/collect_markers.py" \
        --gtdbtk-dir "$GTDBTK_DIR" \
        --output-dir "${WORK_DIR}/markers" \
        --phyla "$PHYLUM" \
        --stats "${WORK_DIR}/markers/collection_stats.txt"
    echo "Markers updated."
done

echo ""
echo "=========================================="
echo "All batches complete!"
echo "Total marker genes: $(find "$MARKER_GENES_DIR" -maxdepth 1 -mindepth 1 -type d | wc -l)"
echo "=========================================="
echo "Done! Markers collected to ${WORK_DIR}/markers/"
date
