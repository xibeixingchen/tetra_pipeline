#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
classify_unitigs_tetra.py
Classify unitigs for autotetraploid genomes using haplotype-specific k-mers.

Classification logic:
  1. Score each unitig against H1-H4 specific k-mer sets
  2. Scale scores to account for different k-mer set sizes
  3. Assign based on dominance: single dominant -> Hx; multiple -> shared_Hx_Hy; low -> shared_all
"""

import argparse
import sys
import gzip
from collections import defaultdict
from typing import List, Tuple, Dict
from multiprocessing import Pool


def canonical_kmer(kmer: str) -> str:
    comp = str.maketrans('ATGC', 'TACG')
    rc = kmer.translate(comp)[::-1]
    return min(kmer, rc)


def load_kmers_to_dict(filepaths: List[str], verbose: bool = False) -> Dict[str, int]:
    """
    Load k-mers from multiple files into a single bitmask dictionary.
    Bitmask: H1=1, H2=2, H3=4, H4=8
    """
    kmer_dict = {}
    for hap_idx, filepath in enumerate(filepaths):
        bit = 1 << hap_idx
        count = 0
        open_func = gzip.open if filepath.endswith('.gz') else open
        try:
            with open_func(filepath, 'rt') as f:
                for line in f:
                    parts = line.split()
                    if parts:
                        kmer = canonical_kmer(parts[0].upper())
                        if kmer in kmer_dict:
                            kmer_dict[kmer] |= bit
                        else:
                            kmer_dict[kmer] = bit
                        count += 1
        except Exception as e:
            print(f"Error loading {filepath}: {e}", file=sys.stderr)
            continue
        if verbose:
            print(f"  H{hap_idx+1}: {count:,} k-mers", file=sys.stderr)
    if verbose:
        print(f"  Total unique canonical k-mers: {len(kmer_dict):,}", file=sys.stderr)
    return kmer_dict


def count_kmers_fast(seq: str, kmer_dict: Dict[str, int], k: int = 21) -> List[int]:
    seq = seq.upper()
    counts = [0, 0, 0, 0]
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i+k]
        if 'N' in kmer:
            continue
        canon = canonical_kmer(kmer)
        if canon in kmer_dict:
            mask = kmer_dict[canon]
            if mask & 1: counts[0] += 1
            if mask & 2: counts[1] += 1
            if mask & 4: counts[2] += 1
            if mask & 8: counts[3] += 1
    return counts


def classify_unitig(counts: List[int], scaling_factors: List[float],
                    min_hits: int = 10, ratio_threshold: float = 0.8) -> Tuple[str, List[float]]:
    scores = [c * s for c, s in zip(counts, scaling_factors)]
    total_hits = sum(counts)
    max_score = max(scores) if scores else 0

    if total_hits < min_hits or max_score == 0:
        return "shared_all", scores

    threshold = max_score * ratio_threshold
    high = [i for i, s in enumerate(scores) if s >= threshold and s > 0]

    if len(high) == 1:
        return f"H{high[0]+1}", scores
    elif len(high) == 2:
        return f"shared_H{high[0]+1}_H{high[1]+1}", scores
    elif len(high) == 3:
        return f"shared_H{high[0]+1}_H{high[1]+1}_H{high[2]+1}", scores
    else:
        return "shared_all", scores


# Globals for multiprocessing workers
_kmer_dict = None
_k = 21
_scaling_factors = None
_min_hits = 10
_ratio_threshold = 0.8


def process_sequence(args):
    name, seq = args
    counts = count_kmers_fast(seq, _kmer_dict, _k)
    bin_label, scores = classify_unitig(counts, _scaling_factors, _min_hits, _ratio_threshold)
    return (name, len(seq), bin_label, counts, scores)


def process_chunk(chunk):
    return [process_sequence(item) for item in chunk]


def main():
    parser = argparse.ArgumentParser(
        description="Classify unitigs for autotetraploid genomes",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("unitigs",      help="Input unitigs FASTA")
    parser.add_argument("h1_kmers",     help="H1-specific k-mers (KMC dump)")
    parser.add_argument("h2_kmers",     help="H2-specific k-mers (KMC dump)")
    parser.add_argument("h3_kmers",     help="H3-specific k-mers (KMC dump)")
    parser.add_argument("h4_kmers",     help="H4-specific k-mers (KMC dump)")
    parser.add_argument("-k", "--kmer-size",       type=int,   default=21)
    parser.add_argument("--min-hits",              type=int,   default=10)
    parser.add_argument("--ratio-threshold",       type=float, default=0.8)
    parser.add_argument("-o", "--output",          default="-")
    parser.add_argument("-t", "--threads",         type=int,   default=1)
    parser.add_argument("-v", "--verbose",         action="store_true")
    args = parser.parse_args()

    if args.verbose:
        print("Loading k-mer sets...", file=sys.stderr)

    kmer_files = [args.h1_kmers, args.h2_kmers, args.h3_kmers, args.h4_kmers]
    kmer_dict = load_kmers_to_dict(kmer_files, verbose=args.verbose)
    if not kmer_dict:
        print("Error: no k-mers loaded!", file=sys.stderr)
        sys.exit(1)

    # Scaling factors: normalise by k-mer set size
    kmer_counts = []
    for filepath in kmer_files:
        open_func = gzip.open if filepath.endswith('.gz') else open
        with open_func(filepath, 'rt') as f:
            kmer_counts.append(sum(1 for _ in f))
    max_count = max(kmer_counts)
    scaling_factors = [max_count / c if c > 0 else 0.0 for c in kmer_counts]

    if args.verbose:
        print(f"K-mer set sizes: {kmer_counts}", file=sys.stderr)
        print(f"Scaling factors: {[f'{s:.3f}' for s in scaling_factors]}", file=sys.stderr)
        print(f"Loading unitigs from {args.unitigs}...", file=sys.stderr)

    open_func = gzip.open if args.unitigs.endswith('.gz') else open
    sequences = []
    current_name = None
    current_seq  = []
    with open_func(args.unitigs, 'rt') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_name:
                    sequences.append((current_name, ''.join(current_seq)))
                current_name = line[1:].split()[0]
                current_seq  = []
            else:
                current_seq.append(line)
        if current_name:
            sequences.append((current_name, ''.join(current_seq)))

    if args.verbose:
        print(f"  Loaded {len(sequences)} sequences", file=sys.stderr)
        print("Classifying...", file=sys.stderr)

    results = []
    if args.threads > 1:
        global _kmer_dict, _k, _scaling_factors, _min_hits, _ratio_threshold
        _kmer_dict = kmer_dict; _k = args.kmer_size
        _scaling_factors = scaling_factors; _min_hits = args.min_hits
        _ratio_threshold = args.ratio_threshold
        chunk_size = max(100, len(sequences) // (args.threads * 4))
        chunks = [sequences[i:i+chunk_size] for i in range(0, len(sequences), chunk_size)]
        with Pool(args.threads) as pool:
            for chunk_results in pool.imap(process_chunk, chunks):
                results.extend(chunk_results)
    else:
        for i, (name, seq) in enumerate(sequences):
            if args.verbose and (i+1) % 1000 == 0:
                print(f"  {i+1}/{len(sequences)}", file=sys.stderr)
            counts = count_kmers_fast(seq, kmer_dict, args.kmer_size)
            bin_label, scores = classify_unitig(counts, scaling_factors,
                                                args.min_hits, args.ratio_threshold)
            results.append((name, len(seq), bin_label, counts, scores))

    # Write output
    out_file = sys.stdout if args.output == "-" else open(args.output, 'w')
    out_file.write("# Unitig classification for autotetraploid genome\n")
    out_file.write(f"# k={args.kmer_size} min_hits={args.min_hits} ratio_threshold={args.ratio_threshold}\n")
    out_file.write("#name\tlength\tbin\tH1_count\tH2_count\tH3_count\tH4_count\t"
                   "H1_score\tH2_score\tH3_score\tH4_score\n")
    for name, length, bin_label, counts, scores in results:
        out_file.write(f"{name}\t{length}\t{bin_label}\t"
                       f"{counts[0]}\t{counts[1]}\t{counts[2]}\t{counts[3]}\t"
                       f"{scores[0]:.2f}\t{scores[1]:.2f}\t{scores[2]:.2f}\t{scores[3]:.2f}\n")
    if args.output != "-":
        out_file.close()

    # Summary to stderr
    bin_counts = defaultdict(int)
    bin_sizes  = defaultdict(int)
    for _, length, bin_label, _, _ in results:
        bin_counts[bin_label] += 1
        bin_sizes[bin_label]  += length
    total_seqs = len(results)
    total_bp   = sum(bin_sizes.values())

    print("\n=== Classification Summary ===", file=sys.stderr)
    print(f"{'Bin':<25} {'Count':>8} {'Total_bp':>14} {'Pct':>8}", file=sys.stderr)
    print("-" * 60, file=sys.stderr)
    sorted_bins = sorted(bin_counts, key=lambda x: (-bin_counts[x], x))
    for b in sorted_bins:
        pct = 100.0 * bin_counts[b] / total_seqs if total_seqs else 0
        print(f"{b:<25} {bin_counts[b]:>8} {bin_sizes[b]:>14} {pct:>7.1f}%", file=sys.stderr)
    print("-" * 60, file=sys.stderr)
    print(f"{'TOTAL':<25} {total_seqs:>8} {total_bp:>14}", file=sys.stderr)


if __name__ == "__main__":
    main()
