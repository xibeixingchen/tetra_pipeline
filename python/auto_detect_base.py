#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
auto_detect_base.py
Auto-detect haploid peak depth (BASE_VALUE) from unitig mean-depth file.

Input format (tab-separated):
    unitig_id   mean_depth

The first prominent peak in the distribution corresponds to haplotigs (1× copy).
Prints the detected BASE_VALUE as a plain integer to stdout.
Falls back to 30 if detection fails.
"""

import sys
from collections import Counter


def find_haploid_peak(depth_file: str, verbose: bool = False) -> int:
    depths = []
    with open(depth_file) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.strip().split()
            if len(parts) < 2:
                continue
            try:
                d = float(parts[1])
                # Keep only plausible single-copy depths;
                # < 5 is likely noise, > 200 is collapsed repeat
                if 5.0 < d < 200.0:
                    depths.append(int(round(d)))
            except ValueError:
                continue

    if not depths:
        if verbose:
            print("auto_detect_base: no usable depths found, returning 30", file=sys.stderr)
        return 30

    counts = Counter(depths)
    max_d = max(depths)

    # Smoothed histogram: 5-point moving average
    smoothed: dict[int, float] = {}
    for i in range(5, max_d):
        smoothed[i] = sum(counts.get(j, 0) for j in range(i - 2, i + 3)) / 5.0

    if not smoothed:
        return counts.most_common(1)[0][0]

    # Cache max once to avoid O(n²) recomputation
    max_smoothed = max(smoothed.values())
    min_peak_height = max_smoothed * 0.05   # peak must be ≥5% of the global maximum

    # Find local maxima
    peaks: list[tuple[int, float]] = []
    keys = sorted(smoothed.keys())
    for idx in range(1, len(keys) - 1):
        i = keys[idx]
        prev_i = keys[idx - 1]
        next_i = keys[idx + 1]
        if (smoothed[i] > smoothed[prev_i]
                and smoothed[i] > smoothed[next_i]
                and smoothed[i] >= min_peak_height):
            peaks.append((i, smoothed[i]))

    peaks.sort(key=lambda x: x[0])  # sort by depth position (ascending)

    if peaks:
        base_value = peaks[0][0]   # first (lowest-depth) significant peak = haplotig peak
        if verbose:
            print(f"auto_detect_base: found {len(peaks)} peaks; "
                  f"using first at {base_value}X", file=sys.stderr)
        return base_value
    else:
        # Fallback: modal depth
        fallback = counts.most_common(1)[0][0]
        if verbose:
            print(f"auto_detect_base: no clear peak, using modal depth {fallback}X",
                  file=sys.stderr)
        return fallback


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(30)
        sys.exit(0)
    verbose = "-v" in sys.argv or "--verbose" in sys.argv
    result = find_haploid_peak(sys.argv[1], verbose=verbose)
    print(result)
