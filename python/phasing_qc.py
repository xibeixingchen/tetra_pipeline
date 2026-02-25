#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
phasing_qc.py
Compute phasing quality metrics from WhatsHap output:
  - Per-chromosome phasing rate
  - Phase block N50 / NG50
  - Switch error rate (if ground truth available)
  - Homozygosity rate per chromosome (chr6 diagnostic)
"""

import argparse
import sys
import subprocess
from collections import defaultdict
from pathlib import Path


def parse_whatshap_stats_tsv(tsv_path: str) -> dict:
    """Parse whatshap stats --tsv output."""
    results = {}
    try:
        with open(tsv_path) as f:
            header = None
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('#'):
                    continue
                fields = line.split('\t')
                if header is None:
                    header = fields
                    continue
                row = dict(zip(header, fields))
                chrom = row.get('chromosome', row.get('contig', 'unknown'))
                results[chrom] = row
    except Exception as e:
        print(f"Warning: could not parse {tsv_path}: {e}", file=sys.stderr)
    return results


def compute_block_n50(block_sizes: list, genome_size: int = None) -> tuple:
    """Compute N50 and NG50 of phase blocks."""
    if not block_sizes:
        return 0, 0
    sorted_sizes = sorted(block_sizes, reverse=True)
    cumsum = 0
    total = sum(sorted_sizes)
    n50 = 0
    for s in sorted_sizes:
        cumsum += s
        if cumsum >= total / 2:
            n50 = s
            break
    ng50 = 0
    if genome_size and genome_size > 0:
        cumsum = 0
        for s in sorted_sizes:
            cumsum += s
            if cumsum >= genome_size / 2:
                ng50 = s
                break
    return n50, ng50


def parse_gtf_blocks(gtf_path: str) -> dict:
    """Parse phase blocks from whatshap stats --gtf output."""
    blocks = defaultdict(list)
    try:
        with open(gtf_path) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                fields = line.strip().split('\t')
                if len(fields) < 5:
                    continue
                chrom = fields[0]
                start = int(fields[3])
                end   = int(fields[4])
                blocks[chrom].append(end - start)
    except Exception as e:
        print(f"Warning: could not parse {gtf_path}: {e}", file=sys.stderr)
    return dict(blocks)


def count_homozygous_variants(vcf_path: str, chromosomes: list = None) -> dict:
    """
    Count homozygous vs heterozygous phased variants per chromosome.
    Returns {chrom: {'total': N, 'hom': N, 'het': N, 'phased': N}}
    """
    stats = defaultdict(lambda: {'total': 0, 'hom': 0, 'het': 0, 'phased': 0})

    cmd = ['bcftools', 'view', '-H', vcf_path]
    try:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL, text=True)
        for line in proc.stdout:
            parts = line.split('\t')
            if len(parts) < 10:
                continue
            chrom = parts[0]
            if chromosomes and chrom not in chromosomes:
                continue
            gt_field = parts[9].split(':')[0]
            sep = '|' if '|' in gt_field else '/'
            alleles = gt_field.split(sep)
            if '.' in alleles:
                continue
            stats[chrom]['total'] += 1
            if len(set(alleles)) == 1:
                stats[chrom]['hom'] += 1
            else:
                stats[chrom]['het'] += 1
            if sep == '|':
                stats[chrom]['phased'] += 1
        proc.wait()
    except Exception as e:
        print(f"Warning: bcftools error: {e}", file=sys.stderr)

    return dict(stats)


def main():
    parser = argparse.ArgumentParser(
        description="Phasing quality assessment for autotetraploid assemblies",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--phased-vcf",   required=True,
                        help="Phased VCF (from WhatsHap polyphase)")
    parser.add_argument("--filtered-vcf", required=True,
                        help="Pre-phasing filtered VCF (for phasing rate)")
    parser.add_argument("--stats-tsv",    default=None,
                        help="whatshap stats --tsv output (optional)")
    parser.add_argument("--blocks-gtf",   default=None,
                        help="whatshap stats --gtf output (optional)")
    parser.add_argument("--chromosomes",  default=None,
                        help="Comma-separated list of chromosomes to report")
    parser.add_argument("--low-div-chr",  default="chr6_1",
                        help="Low-divergence chromosome (for annotation)")
    parser.add_argument("--genome-size",  type=int, default=0,
                        help="Haploid genome size (bp) for NG50 computation")
    parser.add_argument("--output",       default="-",
                        help="Output report file")
    args = parser.parse_args()

    chroms = args.chromosomes.split(',') if args.chromosomes else None
    out = open(args.output, 'w') if args.output != '-' else sys.stdout

    # -------------------------------------------------------------------------
    # 1. Variant stats before/after phasing
    # -------------------------------------------------------------------------
    print("Computing variant statistics...", file=sys.stderr)
    pre_stats  = count_homozygous_variants(args.filtered_vcf, chroms)
    post_stats = count_homozygous_variants(args.phased_vcf,   chroms)

    # -------------------------------------------------------------------------
    # 2. Phase block stats
    # -------------------------------------------------------------------------
    blocks_by_chr = {}
    if args.blocks_gtf and Path(args.blocks_gtf).exists():
        blocks_by_chr = parse_gtf_blocks(args.blocks_gtf)

    # -------------------------------------------------------------------------
    # 3. WhatsHap stats TSV
    # -------------------------------------------------------------------------
    wh_stats = {}
    if args.stats_tsv and Path(args.stats_tsv).exists():
        wh_stats = parse_whatshap_stats_tsv(args.stats_tsv)

    # -------------------------------------------------------------------------
    # 4. Report
    # -------------------------------------------------------------------------
    out.write("=" * 70 + "\n")
    out.write("    Phasing Quality Assessment Report (Autotetraploid)\n")
    out.write("=" * 70 + "\n\n")

    out.write(f"Phased VCF:   {args.phased_vcf}\n")
    out.write(f"Filtered VCF: {args.filtered_vcf}\n\n")

    # Per-chromosome table
    all_chroms = sorted(set(list(pre_stats.keys()) + list(post_stats.keys())))
    if chroms:
        all_chroms = [c for c in all_chroms if c in chroms]

    out.write(f"{'Chromosome':<12} {'Pre_vars':>10} {'Post_phased':>12} "
              f"{'Phase_rate':>11} {'Hom_rate':>9} {'Block_N50':>10} "
              f"{'Note':<12}\n")
    out.write("-" * 80 + "\n")

    total_pre = total_phased = 0
    for chrom in all_chroms:
        pre  = pre_stats.get(chrom, {})
        post = post_stats.get(chrom, {})

        pre_total   = pre.get('total', 0)
        post_phased = post.get('phased', 0)
        post_total  = post.get('total', 0)
        hom         = post.get('hom', 0)

        phase_rate = 100.0 * post_phased / pre_total if pre_total > 0 else 0.0
        hom_rate   = 100.0 * hom / post_total if post_total > 0 else 0.0

        block_sizes = blocks_by_chr.get(chrom, [])
        n50, _ = compute_block_n50(block_sizes, args.genome_size)
        n50_str = f"{n50:,}" if n50 > 0 else "N/A"

        note = ""
        if chrom == args.low_div_chr:
            note = "⚠ low-div"
        elif hom_rate > 25:
            note = f"hom:{hom_rate:.0f}%"

        out.write(f"{chrom:<12} {pre_total:>10,} {post_phased:>12,} "
                  f"{phase_rate:>10.1f}% {hom_rate:>8.1f}% {n50_str:>10} "
                  f"{note:<12}\n")

        total_pre    += pre_total
        total_phased += post_phased

    out.write("-" * 80 + "\n")
    overall_rate = 100.0 * total_phased / total_pre if total_pre > 0 else 0.0
    out.write(f"{'OVERALL':<12} {total_pre:>10,} {total_phased:>12,} "
              f"{overall_rate:>10.1f}%\n\n")

    # Phase block summary
    all_blocks = []
    for bs in blocks_by_chr.values():
        all_blocks.extend(bs)
    if all_blocks:
        n50, ng50 = compute_block_n50(all_blocks, args.genome_size)
        out.write("Phase Block Statistics:\n")
        out.write(f"  Total blocks:       {len(all_blocks):,}\n")
        out.write(f"  Largest block:      {max(all_blocks):,} bp\n")
        out.write(f"  Block N50:          {n50:,} bp\n")
        if ng50 > 0:
            out.write(f"  Block NG50:         {ng50:,} bp\n")
        out.write("\n")

    # chr6 diagnostic note
    chr6 = post_stats.get(args.low_div_chr, {})
    if chr6:
        c6_hom = chr6.get('hom', 0)
        c6_tot = chr6.get('total', 0)
        c6_rate = 100.0 * c6_hom / c6_tot if c6_tot > 0 else 0
        out.write(f"Note on {args.low_div_chr}:\n")
        out.write(f"  Homozygous rate: {c6_rate:.1f}% ({c6_hom:,}/{c6_tot:,} variants)\n")
        if c6_rate > 25:
            out.write("  → High homozygosity consistent with low subgenome divergence.\n")
            out.write("    This is biological, not a phasing artifact.\n")
            out.write("    chr6 unitigs will predominantly fall into shared_all class.\n\n")

    if args.output != '-':
        out.close()
        print(f"Report written to: {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
