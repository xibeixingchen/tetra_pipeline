#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
assign_shared_unitigs.py
Assign shared/ambiguous unitigs to a specific haplotype using "assign_best" strategy.

Strategies:
  assign_best   : shared unitig goes to the haplotype with the highest scaled score
  proportional  : split shared unitigs proportionally (not implemented, reserved)
"""

import argparse
import sys
from collections import defaultdict


def main():
    parser = argparse.ArgumentParser(
        description="Assign shared unitigs to best haplotype",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--classification", required=True,
                        help="TSV from classify_unitigs_tetra.py")
    parser.add_argument("--output", required=True,
                        help="Output TSV: unitig -> final_haplotype")
    parser.add_argument("--strategy", default="assign_best",
                        choices=["assign_best"],
                        help="Assignment strategy for shared unitigs")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    results = []
    shared_count   = 0
    exclusive_count = 0

    with open(args.classification) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 11:
                continue

            name      = parts[0]
            # length  = parts[1]  (unused)
            bin_label = parts[2]
            h1_score  = float(parts[7])
            h2_score  = float(parts[8])
            h3_score  = float(parts[9])
            h4_score  = float(parts[10])

            # Already exclusive
            if bin_label in ("H1", "H2", "H3", "H4"):
                results.append((name, bin_label, "exclusive"))
                exclusive_count += 1
                continue

            # shared or shared_all: assign_best
            scores = [h1_score, h2_score, h3_score, h4_score]
            best_idx = scores.index(max(scores))
            best_hap = f"H{best_idx + 1}"

            # If all scores are 0, use shared_all as unresolved → put in H1 as fallback
            if max(scores) == 0:
                best_hap = "unassigned"

            results.append((name, best_hap, f"from_{bin_label}"))
            shared_count += 1

    # Write output
    with open(args.output, 'w') as w:
        w.write("# Final unitig -> haplotype assignment\n")
        w.write("# strategy: assign_best\n")
        w.write("#unitig\thaplotype\torigin\n")
        for name, hap, origin in results:
            w.write(f"{name}\t{hap}\t{origin}\n")

    # Summary
    final_counts = defaultdict(int)
    for _, hap, _ in results:
        final_counts[hap] += 1

    if args.verbose:
        print(f"\n=== Assignment Summary ===", file=sys.stderr)
        print(f"  Exclusive unitigs:        {exclusive_count}", file=sys.stderr)
        print(f"  Shared (reassigned):      {shared_count}", file=sys.stderr)
        print(f"\n  Final per-haplotype counts:", file=sys.stderr)
        for hap in sorted(final_counts):
            print(f"    {hap}: {final_counts[hap]}", file=sys.stderr)
        print(f"  Output: {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
