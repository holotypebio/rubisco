#!/usr/bin/env python3
"""Aggregate per-marker comparison JSONs into a summary TSV table."""

import argparse
import json
import sys


COLUMNS = [
    "marker",
    "n_seqs",
    "n_cols",
    "iqtree_time_s",
    "raxml_time_s",
    "speedup",
    "iqtree_mem_mb",
    "raxml_mem_mb",
    "mem_ratio",
    "iqtree_lnL",
    "raxml_lnL",
    "rf_distance",
    "norm_rf",
]


def fmt(val):
    """Format a value for TSV output."""
    if val is None:
        return "NA"
    if isinstance(val, float):
        if abs(val) > 1000:
            return f"{val:.1f}"
        return f"{val:.4f}"
    return str(val)


def main():
    parser = argparse.ArgumentParser(description="Summarize tree comparisons")
    parser.add_argument("--inputs", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    rows = []
    for path in sorted(args.inputs):
        with open(path) as f:
            data = json.load(f)

        # Compute derived metrics
        iq_t = data.get("iqtree_time_s")
        rx_t = data.get("raxml_time_s")
        if iq_t and rx_t and rx_t > 0:
            data["speedup"] = round(iq_t / rx_t, 2)
        else:
            data["speedup"] = None

        iq_m = data.get("iqtree_mem_mb")
        rx_m = data.get("raxml_mem_mb")
        if iq_m and rx_m and rx_m > 0:
            data["mem_ratio"] = round(iq_m / rx_m, 2)
        else:
            data["mem_ratio"] = None

        rows.append(data)

    # Sort by alignment size (n_cols)
    rows.sort(key=lambda r: r.get("n_cols", 0))

    with open(args.output, "w") as f:
        f.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            vals = [fmt(row.get(col)) for col in COLUMNS]
            f.write("\t".join(vals) + "\n")

    # Also print to stdout
    print(f"\nSummary ({len(rows)} markers):")
    print("\t".join(COLUMNS))
    for row in rows:
        vals = [fmt(row.get(col)) for col in COLUMNS]
        print("\t".join(vals))


if __name__ == "__main__":
    main()
