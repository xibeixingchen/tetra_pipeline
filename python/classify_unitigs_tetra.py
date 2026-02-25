#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
classify_unitigs_tetra.py  (TetraPhase v4)
Classify unitigs using haplotype-specific k-mers + depth-informed EM.

v4 vs v3:
  - Optional --gfa-nodes provides per-unitig depth (dp tag from GFA)
  - depth_prior + k-mer softmax → posterior probability vector
  - Output adds H1_post…H4_post, n_copies, em_confidence columns
  - Bin label derived from posterior floor (--min-post) not hard ratio
"""

import argparse
import gzip
import math
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Tuple
from multiprocessing import Pool


# ─────────────────────────────────────────────────────────────────────────────
# K-mer utilities
# ─────────────────────────────────────────────────────────────────────────────

def canonical_kmer(kmer: str) -> str:
    comp = str.maketrans('ATGC', 'TACG')
    rc = kmer.translate(comp)[::-1]
    return min(kmer, rc)


def load_kmers_to_dict(filepaths: List[str], verbose: bool = False) -> Dict[str, int]:
    """Bitmask dict: H1=1, H2=2, H3=4, H4=8"""
    kmer_dict: Dict[str, int] = {}
    for hap_idx, filepath in enumerate(filepaths):
        bit = 1 << hap_idx
        count = 0
        open_fn = gzip.open if filepath.endswith('.gz') else open
        try:
            with open_fn(filepath, 'rt') as f:
                for line in f:
                    p = line.split()
                    if not p:
                        continue
                    kmer = canonical_kmer(p[0].upper())
                    kmer_dict[kmer] = kmer_dict.get(kmer, 0) | bit
                    count += 1
        except Exception as exc:
            print(f"  Error loading {filepath}: {exc}", file=sys.stderr)
        if verbose:
            print(f"  H{hap_idx+1}: {count:,} k-mers", file=sys.stderr)
    if verbose:
        print(f"  Total unique canonical k-mers: {len(kmer_dict):,}", file=sys.stderr)
    return kmer_dict


def count_kmers_fast(seq: str, kmer_dict: Dict[str, int], k: int) -> List[int]:
    seq = seq.upper()
    counts = [0, 0, 0, 0]
    for i in range(len(seq) - k + 1):
        kmer = seq[i: i + k]
        if 'N' in kmer:
            continue
        mask = kmer_dict.get(canonical_kmer(kmer), 0)
        if mask:
            if mask & 1: counts[0] += 1
            if mask & 2: counts[1] += 1
            if mask & 4: counts[2] += 1
            if mask & 8: counts[3] += 1
    return counts


# ─────────────────────────────────────────────────────────────────────────────
# EM soft classification
# ─────────────────────────────────────────────────────────────────────────────

def _depth_prior(depth: float, base_value: float, weight: float) -> List[float]:
    """
    Depth-derived prior over {H1,H2,H3,H4}.

    Intuition:
      n_copies = round(depth / base_value)
      haplotig  (1×) → concentrate mass on fewer haplotypes
      tetraplotig(4×)→ uniform

    We use a simple concentration scheme:
      the top n_copies 'slots' get weight 1.0,
      the rest get weight exp(-weight).
    The k-mer likelihood will break symmetry within the high slots.

    weight=0 → always uniform (pure k-mer mode).
    """
    if base_value <= 0 or weight == 0:
        return [0.25, 0.25, 0.25, 0.25]

    ratio    = depth / base_value
    n_copies = min(4, max(1, int(round(ratio))))

    high_w = 1.0
    low_w  = math.exp(-weight)
    prior  = [high_w if i < n_copies else low_w for i in range(4)]
    s = sum(prior)
    return [p / s for p in prior]


def compute_posterior(
    counts: List[int],
    scaling: List[float],
    depth: float,
    base_value: float,
    depth_prior_weight: float,
    min_hits: int = 10,
) -> Tuple[List[float], List[float], int]:
    """
    Single-step EM posterior.

    Returns (posterior, scaled_scores, n_copies)
    """
    total_hits    = sum(counts)
    scaled_scores = [c * s for c, s in zip(counts, scaling)]
    score_sum     = sum(scaled_scores)

    # Expected copy number from depth
    n_copies = 1
    if base_value > 0 and depth > 0:
        n_copies = min(4, max(1, int(round(depth / base_value))))

    # k-mer likelihood: softmax of scaled scores
    if total_hits < min_hits or score_sum == 0:
        kmer_lik = [0.25] * 4          # insufficient evidence → uniform
    else:
        max_s    = max(scaled_scores)
        exps     = [math.exp(s - max_s) for s in scaled_scores]
        exp_sum  = sum(exps)
        kmer_lik = [e / exp_sum for e in exps]

    # Depth prior
    prior = _depth_prior(depth, base_value, depth_prior_weight)

    # Posterior ∝ prior × likelihood  (single E-step)
    unnorm = [p * l for p, l in zip(prior, kmer_lik)]
    total  = sum(unnorm)
    if total <= 0:
        posterior = [0.25] * 4
    else:
        posterior = [u / total for u in unnorm]

    return posterior, scaled_scores, n_copies


def posterior_to_bin(posterior: List[float], min_post: float = 0.15) -> str:
    """Convert posterior → discrete bin label using min_post floor."""
    active = [i for i, p in enumerate(posterior) if p >= min_post]
    if not active:
        active = [posterior.index(max(posterior))]
    if len(active) == 1:
        return f"H{active[0]+1}"
    if len(active) == 2:
        return f"shared_H{active[0]+1}_H{active[1]+1}"
    if len(active) == 3:
        return f"shared_H{active[0]+1}_H{active[1]+1}_H{active[2]+1}"
    return "shared_all"


# ─────────────────────────────────────────────────────────────────────────────
# GFA node depth loader
# ─────────────────────────────────────────────────────────────────────────────

def load_gfa_depths(filepath: str) -> Dict[str, float]:
    """Load gfa_nodes.tsv → {name: depth}  (from parse_gfa.py)"""
    depths: Dict[str, float] = {}
    with open(filepath) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            p = line.split('\t')
            if len(p) >= 3:
                try:
                    depths[p[0]] = float(p[2])
                except ValueError:
                    pass
    return depths


# ─────────────────────────────────────────────────────────────────────────────
# FASTA reader
# ─────────────────────────────────────────────────────────────────────────────

def read_fasta(path: str) -> List[Tuple[str, str]]:
    open_fn = gzip.open if path.endswith('.gz') else open
    seqs: List[Tuple[str, str]] = []
    name: Optional[str] = None
    buf:  List[str] = []
    with open_fn(path, 'rt') as f:
        for line in f:
            line = line.rstrip()
            if line.startswith('>'):
                if name:
                    seqs.append((name, ''.join(buf)))
                name = line[1:].split()[0]
                buf  = []
            else:
                buf.append(line)
        if name:
            seqs.append((name, ''.join(buf)))
    return seqs


# ─────────────────────────────────────────────────────────────────────────────
# Multiprocessing worker (uses module-level state set by initialiser)
# ─────────────────────────────────────────────────────────────────────────────

_W_KMER_DICT:     Optional[Dict[str, int]] = None
_W_K:             int   = 41
_W_SCALING:       Optional[List[float]]    = None
_W_MIN_HITS:      int   = 10
_W_BASE_VALUE:    float = 30.0
_W_DEPTH_PW:      float = 1.0
_W_MIN_POST:      float = 0.15
_W_GFA_DEPTHS:    Optional[Dict[str, float]] = None


def _worker_init(kd, k, sc, mh, bv, dpw, mp, gd):
    global _W_KMER_DICT, _W_K, _W_SCALING, _W_MIN_HITS
    global _W_BASE_VALUE, _W_DEPTH_PW, _W_MIN_POST, _W_GFA_DEPTHS
    _W_KMER_DICT = kd;  _W_K = k;  _W_SCALING = sc;  _W_MIN_HITS = mh
    _W_BASE_VALUE = bv; _W_DEPTH_PW = dpw; _W_MIN_POST = mp; _W_GFA_DEPTHS = gd


def _process_chunk(chunk: List[Tuple[str, str]]):
    out = []
    for name, seq in chunk:
        counts = count_kmers_fast(seq, _W_KMER_DICT, _W_K)
        depth  = _W_GFA_DEPTHS.get(name, 0.0) if _W_GFA_DEPTHS else 0.0
        post, scores, n_copies = compute_posterior(
            counts, _W_SCALING, depth, _W_BASE_VALUE, _W_DEPTH_PW, _W_MIN_HITS)
        label = posterior_to_bin(post, _W_MIN_POST)
        sp    = sorted(post, reverse=True)
        conf  = sp[0] - sp[1]
        out.append((name, len(seq), label, counts, scores, post, n_copies, conf))
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Classify unitigs (v4: EM soft classification)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("unitigs",   help="Input unitigs FASTA")
    parser.add_argument("h1_kmers",  help="H1-specific k-mers (KMC dump)")
    parser.add_argument("h2_kmers")
    parser.add_argument("h3_kmers")
    parser.add_argument("h4_kmers")
    parser.add_argument("-k", "--kmer-size",          type=int,   default=41)
    parser.add_argument("--min-hits",                 type=int,   default=10,
                        help="Unitigs with fewer total k-mer hits → uniform likelihood")
    parser.add_argument("--min-post",                 type=float, default=0.15,
                        help="Posterior floor for bin label assignment")
    # v4 EM additions
    parser.add_argument("--gfa-nodes",                default=None,
                        help="gfa_nodes.tsv from parse_gfa.py (provides depth per unitig)")
    parser.add_argument("--base-value",               type=float, default=30.0,
                        help="Haploid peak depth (from Step 1.5 auto_base_value.txt)")
    parser.add_argument("--depth-prior-weight",       type=float, default=1.0,
                        help="0=k-mer only  1=depth+kmer  2=depth-dominant")
    # v3 compat (ignored in v4 EM mode)
    parser.add_argument("--ratio-threshold",          type=float, default=0.8,
                        help="(v3 compat, unused in v4 EM mode)")
    parser.add_argument("-o", "--output",             default="-")
    parser.add_argument("-t", "--threads",            type=int,   default=1)
    parser.add_argument("-v", "--verbose",            action="store_true")
    args = parser.parse_args()

    # Load k-mers
    if args.verbose:
        print("Loading k-mer sets...", file=sys.stderr)
    kmer_files = [args.h1_kmers, args.h2_kmers, args.h3_kmers, args.h4_kmers]
    kmer_dict  = load_kmers_to_dict(kmer_files, verbose=args.verbose)
    if not kmer_dict:
        print("Error: no k-mers loaded!", file=sys.stderr)
        sys.exit(1)

    # Scaling factors
    kmer_sizes = []
    for fp in kmer_files:
        open_fn = gzip.open if fp.endswith('.gz') else open
        with open_fn(fp, 'rt') as f:
            kmer_sizes.append(sum(1 for _ in f))
    max_c   = max(kmer_sizes) if kmer_sizes else 1
    scaling = [1.0 for c in kmer_sizes]

    if args.verbose:
        print(f"K-mer set sizes: {kmer_sizes}", file=sys.stderr)
        print(f"Scaling factors: {[f'{s:.3f}' for s in scaling]}", file=sys.stderr)

    # GFA depths
    gfa_depths: Optional[Dict[str, float]] = None
    if args.gfa_nodes:
        if args.verbose:
            print(f"Loading GFA depths from {args.gfa_nodes}...", file=sys.stderr)
        gfa_depths = load_gfa_depths(args.gfa_nodes)
        n_dp = sum(1 for v in gfa_depths.values() if v > 0)
        print(f"  {len(gfa_depths):,} nodes  ({n_dp:,} with depth > 0)", file=sys.stderr)
        print(f"  BASE_VALUE={args.base_value}  depth_prior_weight={args.depth_prior_weight}",
              file=sys.stderr)
    else:
        print("  --gfa-nodes not provided → pure k-mer softmax (no depth prior)",
              file=sys.stderr)

    # Load sequences
    if args.verbose:
        print(f"Loading {args.unitigs}...", file=sys.stderr)
    sequences = read_fasta(args.unitigs)
    if args.verbose:
        print(f"  {len(sequences):,} sequences", file=sys.stderr)
        print("Classifying...", file=sys.stderr)

    # Classify
    results = []
    if args.threads > 1:
        chunk_sz = max(100, len(sequences) // (args.threads * 4))
        chunks   = [sequences[i: i + chunk_sz]
                    for i in range(0, len(sequences), chunk_sz)]
        with Pool(
            processes=args.threads,
            initializer=_worker_init,
            initargs=(kmer_dict, args.kmer_size, scaling, args.min_hits,
                      args.base_value, args.depth_prior_weight,
                      args.min_post, gfa_depths),
        ) as pool:
            for cr in pool.imap(_process_chunk, chunks):
                results.extend(cr)
    else:
        for idx, (name, seq) in enumerate(sequences):
            if args.verbose and (idx + 1) % 1000 == 0:
                print(f"  {idx+1}/{len(sequences)}", file=sys.stderr)
            counts = count_kmers_fast(seq, kmer_dict, args.kmer_size)
            depth  = gfa_depths.get(name, 0.0) if gfa_depths else 0.0
            post, scores, n_copies = compute_posterior(
                counts, scaling, depth, args.base_value,
                args.depth_prior_weight, args.min_hits)
            label = posterior_to_bin(post, args.min_post)
            sp    = sorted(post, reverse=True)
            conf  = sp[0] - sp[1]
            results.append((name, len(seq), label, counts, scores, post, n_copies, conf))

    # Write output
    out_fh = sys.stdout if args.output == "-" else open(args.output, 'w')
    out_fh.write("# Unitig classification (TetraPhase v4 EM)\n")
    out_fh.write(f"# k={args.kmer_size}  min_hits={args.min_hits}  "
                 f"min_post={args.min_post}  "
                 f"base_value={args.base_value}  "
                 f"depth_prior_weight={args.depth_prior_weight}\n")
    out_fh.write(
        "#name\tlength\tbin\t"
        "H1_count\tH2_count\tH3_count\tH4_count\t"
        "H1_score\tH2_score\tH3_score\tH4_score\t"
        "H1_post\tH2_post\tH3_post\tH4_post\t"
        "n_copies\tem_confidence\n"
    )
    for name, length, label, counts, scores, post, n_copies, conf in results:
        out_fh.write(
            f"{name}\t{length}\t{label}\t"
            f"{counts[0]}\t{counts[1]}\t{counts[2]}\t{counts[3]}\t"
            f"{scores[0]:.2f}\t{scores[1]:.2f}\t{scores[2]:.2f}\t{scores[3]:.2f}\t"
            f"{post[0]:.4f}\t{post[1]:.4f}\t{post[2]:.4f}\t{post[3]:.4f}\t"
            f"{n_copies}\t{conf:.4f}\n"
        )
    if args.output != "-":
        out_fh.close()

    # Summary
    bin_cnt: defaultdict = defaultdict(int)
    bin_bp:  defaultdict = defaultdict(int)
    total_conf = 0.0
    n_with_dp  = 0
    for name, length, label, counts, scores, post, n_copies, conf in results:
        bin_cnt[label] += 1
        bin_bp[label]  += length
        total_conf += conf
        if gfa_depths and gfa_depths.get(name, 0.0) > 0:
            n_with_dp += 1

    n = len(results)
    print("\n=== Classification Summary (EM soft) ===", file=sys.stderr)
    if gfa_depths:
        print(f"  GFA depth used:     {n_with_dp:,} / {n:,} unitigs", file=sys.stderr)
    print(f"  Mean EM confidence: {total_conf/n:.4f}  "
          "(gap between top-2 posterior values)", file=sys.stderr)
    print(f"\n{'Bin':<27} {'Count':>8} {'Total_bp':>14} {'Pct':>8}", file=sys.stderr)
    print("-" * 62, file=sys.stderr)
    for b in sorted(bin_cnt, key=lambda x: (-bin_cnt[x], x)):
        pct = 100.0 * bin_cnt[b] / n if n else 0
        print(f"{b:<27} {bin_cnt[b]:>8} {bin_bp[b]:>14} {pct:>7.1f}%", file=sys.stderr)
    print("-" * 62, file=sys.stderr)
    print(f"{'TOTAL':<27} {n:>8} {sum(bin_bp.values()):>14}", file=sys.stderr)


if __name__ == "__main__":
    main()
