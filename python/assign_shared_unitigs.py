#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
assign_shared_unitigs.py
Assign shared/ambiguous unitigs to haplotype(s).

Strategies:
  assign_best   : shared → 1份，给得分最高的单倍型（原始策略，BUSCO损失大）
  tiered_copy   : 按 k-mer 证据的共享范围复制
                  exclusive_H1 → [H1]
                  shared_H1_H2 → [H1, H2]
                  shared_all   → [H1, H2, H3, H4]
                  （无dosage时的回退策略，比assign_best好但可能偏大）

注: 推荐使用 fusion_assign.py（Step 5 默认调用）结合 dosage 证据。
    本脚本在 dosage 数据缺失时作为回退。
"""

import argparse
import sys
from collections import defaultdict


def parse_shared_haps(bin_label):
    """解析 shared_H1_H2 → ['H1','H2']"""
    if bin_label in ("H1", "H2", "H3", "H4"):
        return [bin_label]
    if bin_label == "shared_all" or bin_label == "ambiguous":
        return ["H1", "H2", "H3", "H4"]
    if bin_label.startswith("shared_"):
        parts = bin_label.replace("shared_", "").split("_")
        haps = []
        for p in parts:
            h = p if p.startswith("H") else f"H{p}"
            if h in ("H1", "H2", "H3", "H4"):
                haps.append(h)
        return haps if haps else ["H1", "H2", "H3", "H4"]
    return ["H1", "H2", "H3", "H4"]


def main():
    parser = argparse.ArgumentParser(
        description="Assign shared unitigs to haplotype(s)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--classification", required=True,
                        help="TSV from classify_unitigs_tetra.py")
    parser.add_argument("--output", required=True,
                        help="Output TSV: unitig -> haplotype(s), one row per assignment")
    parser.add_argument("--strategy", default="tiered_copy",
                        choices=["assign_best", "tiered_copy"],
                        help="Assignment strategy")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    results = []  # [(name, hap, origin)]
    exclusive_count = 0
    shared_count    = 0

    with open(args.classification) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 11:
                continue

            name      = parts[0]
            bin_label = parts[2]
            scores    = [float(parts[7]), float(parts[8]),
                         float(parts[9]), float(parts[10])]

            if bin_label in ("H1", "H2", "H3", "H4"):
                results.append((name, bin_label, "exclusive"))
                exclusive_count += 1
                continue

            shared_count += 1

            if args.strategy == "assign_best":
                best_idx = scores.index(max(scores))
                best_hap = f"H{best_idx + 1}" if max(scores) > 0 else "unassigned"
                results.append((name, best_hap, f"from_{bin_label}"))

            elif args.strategy == "tiered_copy":
                target_haps = parse_shared_haps(bin_label)
                if not target_haps:
                    # 无法判断 → 给得分最高的1个
                    best_idx = scores.index(max(scores))
                    target_haps = [f"H{best_idx + 1}" if max(scores) > 0 else "H1"]
                for hap in target_haps:
                    results.append((name, hap, f"tiered_{bin_label}"))

    # 写输出
    with open(args.output, 'w') as w:
        w.write(f"# Final unitig -> haplotype assignment\n")
        w.write(f"# strategy: {args.strategy}\n")
        w.write("#unitig\thaplotype\torigin\n")
        for name, hap, origin in results:
            w.write(f"{name}\t{hap}\t{origin}\n")

    # 统计
    hap_counts = defaultdict(int)
    for _, hap, _ in results:
        hap_counts[hap] += 1

    if args.verbose:
        print(f"\n=== Assignment Summary ({args.strategy}) ===", file=sys.stderr)
        print(f"  Exclusive: {exclusive_count}", file=sys.stderr)
        print(f"  Shared:    {shared_count}", file=sys.stderr)
        print(f"\n  Per-haplotype row counts:", file=sys.stderr)
        for hap in sorted(hap_counts):
            print(f"    {hap}: {hap_counts[hap]}", file=sys.stderr)
        print(f"  Output: {args.output}", file=sys.stderr)
        if args.strategy == "assign_best":
            print(f"\n  WARNING: assign_best causes BUSCO loss for conserved regions.",
                  file=sys.stderr)
            print(f"  Recommended: Run Step 1.5 (dosage) then use fusion strategy.",
                  file=sys.stderr)


if __name__ == "__main__":
    main()
