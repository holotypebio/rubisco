#!/bin/bash
# Symlink bacteroidota aligned FASTAs into the comparison workspace.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

ALIGNMENT_DIR="/mnt/raid/bac120/phylogenetic/bacteroidota/results"

mkdir -p alignments

for marker in PF00380.20 TIGR00019 TIGR00006 TIGR00054 TIGR00344; do
    src="$ALIGNMENT_DIR/$marker/aligned.fasta"
    dst="alignments/$marker.fasta"
    if [ -f "$src" ]; then
        ln -sf "$src" "$dst"
        echo "Linked $marker ($(du -h "$src" | cut -f1))"
    else
        echo "WARNING: $src not found" >&2
    fi
done

echo "Done. $(ls alignments/*.fasta 2>/dev/null | wc -l) alignments linked."
