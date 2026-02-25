#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
assembly_qc.py
Generate comprehensive assembly quality report:
  - seqkit stats comparison across H1-H4
  - BUSCO completeness table
  - Cross-haplotype duplication analysis
  - Expected size comparison (4x haploid)
"""

import argparse
import sys
import os
import re
import subprocess
from pathlib import Path
from collections import defaultdict


def run(cmd: list) -> str:
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.stdout.strip() if p.returncode == 0 else ""


def parse_busco_short_summary(path: str) -> dict:
    """
    Parse BUSCO short_summary.*.txt file.
    Returns dict with C, S, D, F, M percentages and counts.
    """
    result = {}
    if not Path(path).exists():
        return result
    try:
        with open(path) as f:
            text = f.read()
        # New BUSCO format: C:85.0%[S:80.0%,D:5.0%],F:3.0%,M:12.0%
        m = re.search(r'C:([0-9.]+)%\[S:([0-9.]+)%,D:([0-9.]+)%\],F:([0-9.]+)%,M:([0-9.]+)%', text)
        if m:
            result = {
                'C': float(m.group(1)), 'S': float(m.group(2)),
                'D': float(m.group(3)), 'F': float(m.group(4)),
                'M': float(m.group(5))
            }
        # Also extract n (total genes)
        nm = re.search(r'n:(\d+)', text)
        if nm:
            result['n'] = int(nm.group(1))
    except Exception:
        pass
    return result


def seqkit_stats(fasta: str) -> dict:
    """Run seqkit stats -a on a FASTA file."""
    out = run(['seqkit', 'stats', '-a', '-T', fasta])
    if not out:
        return {}
    lines = out.strip().split('\n')
    if len(lines) < 2:
        return {}
    header = lines[0].split('\t')
    vals   = lines[-1].split('\t')
    return dict(zip(header, vals))


def find_busco_summary(busco_dir: str, hap: str) -> str:
    """Find BUSCO short summary file."""
    d = Path(busco_dir) / f"busco_{hap}"
    candidates = list(d.glob("short_summary*.txt")) + list(d.glob("*/short_summary*.txt"))
    return str(candidates[0]) if candidates else ""


def main():
    parser = argparse.ArgumentParser(
        description="Assembly quality report for autotetraploid genome",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--genomes-dir", required=True,
                        help="Directory containing H*.final.fasta files")
    parser.add_argument("--busco-dir",   required=True,
                        help="Directory containing busco_H* subdirs")
    parser.add_argument("--haploid-size", type=int, default=800_000_000,
                        help="Expected haploid genome size (bp)")
    parser.add_argument("--output",       default="-")
    args = parser.parse_args()

    out = open(args.output, 'w') if args.output != '-' else sys.stdout
    haps = ['H1', 'H2', 'H3', 'H4']
    expected_total = args.haploid_size * 4

    out.write("=" * 72 + "\n")
    out.write("    Assembly Quality Report (Autotetraploid)\n")
    out.write("=" * 72 + "\n\n")

    # -------------------------------------------------------------------------
    # 1. Assembly statistics
    # -------------------------------------------------------------------------
    out.write("=== Assembly Statistics ===\n\n")
    headers = ['Haplotype', 'Sequences', 'Total_bp', 'N50', 'Largest_ctg',
               'Gap_pct', 'Exp_cov%']
    col_w = [11, 10, 14, 12, 14, 9, 10]
    fmt = ''.join(f'{{:<{w}}}' for w in col_w)
    out.write(fmt.format(*headers) + "\n")
    out.write("-" * sum(col_w) + "\n")

    stats_rows = {}
    total_bp   = 0
    for hap in haps:
        fa = Path(args.genomes_dir) / f"{hap}.final.fasta"
        if not fa.exists():
            # Try alternate naming
            fa = Path(args.genomes_dir) / f"genome_{hap}.fasta"
        if not fa.exists():
            out.write(fmt.format(hap, 'MISSING', '-', '-', '-', '-', '-') + "\n")
            continue
        s = seqkit_stats(str(fa))
        if not s:
            continue
        num_seqs = s.get('num_seqs', '?')
        bp       = int(s.get('sum_len', 0))
        n50      = s.get('N50', s.get('n50', '?'))
        largest  = s.get('max_len', '?')
        # Gap estimate from N count
        n_count  = int(s.get('sum_n', s.get('sum_N', 0)))
        gap_pct  = 100.0 * n_count / bp if bp > 0 else 0
        exp_cov  = 100.0 * bp / args.haploid_size if args.haploid_size > 0 else 0
        total_bp += bp
        stats_rows[hap] = {'bp': bp, 'n50': n50}
        out.write(fmt.format(
            hap, num_seqs,
            f"{bp:,}", n50,
            f"{int(largest):,}" if str(largest).isdigit() else largest,
            f"{gap_pct:.2f}%", f"{exp_cov:.1f}%"
        ) + "\n")

    out.write("-" * sum(col_w) + "\n")
    out.write(f"Total assembly: {total_bp:,} bp  |  Expected: {expected_total:,} bp  "
              f"({100.0*total_bp/expected_total:.1f}%)\n\n")

    # -------------------------------------------------------------------------
    # 2. BUSCO results
    # -------------------------------------------------------------------------
    out.write("=== BUSCO Completeness ===\n\n")
    bheaders = ['Haplotype', 'Complete%', 'Single%', 'Duplic%', 'Fragment%', 'Missing%', 'n_genes']
    bcol_w   = [11, 11, 10, 10, 11, 10, 9]
    bfmt     = ''.join(f'{{:<{w}}}' for w in bcol_w)
    out.write(bfmt.format(*bheaders) + "\n")
    out.write("-" * sum(bcol_w) + "\n")

    busco_data = {}
    for hap in haps:
        summary_path = find_busco_summary(args.busco_dir, hap)
        b = parse_busco_short_summary(summary_path) if summary_path else {}
        busco_data[hap] = b
        if b:
            out.write(bfmt.format(
                hap,
                f"{b.get('C', 0):.1f}%",
                f"{b.get('S', 0):.1f}%",
                f"{b.get('D', 0):.1f}%",
                f"{b.get('F', 0):.1f}%",
                f"{b.get('M', 0):.1f}%",
                str(b.get('n', '?'))
            ) + "\n")
        else:
            out.write(bfmt.format(hap, 'N/A', '-', '-', '-', '-', '-') + "\n")

    # Quality flag
    out.write("\n")
    for hap, b in busco_data.items():
        if not b:
            continue
        c = b.get('C', 0)
        d = b.get('D', 0)
        if c < 80:
            out.write(f"  ⚠  {hap}: Complete {c:.1f}% below threshold (<80%)\n")
        if d > 5:
            out.write(f"  ⚠  {hap}: Duplication {d:.1f}% elevated (>5%), check redundancy\n")
        if c >= 85 and d <= 3:
            out.write(f"  ✓  {hap}: Complete {c:.1f}%, Duplic {d:.1f}% — high quality\n")
    out.write("\n")

    # -------------------------------------------------------------------------
    # 3. Cross-haplotype comparison
    # -------------------------------------------------------------------------
    out.write("=== Cross-haplotype Divergence (size-based) ===\n\n")
    sizes = {h: stats_rows[h]['bp'] for h in haps if h in stats_rows}
    if sizes:
        mean_size = sum(sizes.values()) / len(sizes)
        out.write(f"  Mean assembly size: {mean_size:,.0f} bp\n")
        for hap, bp in sizes.items():
            diff_pct = 100.0 * (bp - mean_size) / mean_size
            flag = " ⚠" if abs(diff_pct) > 10 else "  ✓"
            out.write(f"  {flag} {hap}: {bp:,} bp  ({diff_pct:+.1f}% vs mean)\n")
        out.write("\n")

    # -------------------------------------------------------------------------
    # 4. Summary verdict
    # -------------------------------------------------------------------------
    out.write("=== Publication Readiness Assessment ===\n\n")
    completeness_vals = [busco_data[h].get('C', 0) for h in haps if busco_data.get(h)]
    if completeness_vals:
        avg_c = sum(completeness_vals) / len(completeness_vals)
        min_c = min(completeness_vals)
        out.write(f"  Average BUSCO completeness: {avg_c:.1f}%\n")
        out.write(f"  Minimum BUSCO completeness: {min_c:.1f}%\n")
        if avg_c >= 80:
            out.write("  → Assembly quality suitable for publication.\n")
        else:
            out.write("  → Assembly below typical publication threshold (80%).\n")
    out.write("\n")

    if args.output != '-':
        out.close()
        print(f"Report written to: {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
