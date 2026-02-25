#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
dosage_classify.py
根据 HiFi reads 覆盖深度，将每个 unitig 分类为:
  haplotig    — 1个单倍型独有    [0.5X, 1.5X)
  diplotig    — 2个单倍型折叠   [1.5X, 2.5X)
  triplotig   — 3个单倍型折叠   [2.5X, 3.5X)
  tetraplotig — 4个单倍型折叠   [3.5X, 4.5X)  ← 保守基因区，绝不能丢
  collapsed   — 超高深度重复区  ≥4.5X
  low_cov     — 低覆盖，可能是组装噪音
"""

import argparse
import os
import sys
import glob
from collections import defaultdict


def load_fai(fai_path):
    """加载 .fai 索引，返回 {contig: length}"""
    lengths = {}
    if not os.path.exists(fai_path):
        return lengths
    with open(fai_path) as f:
        for line in f:
            p = line.split('\t')
            if len(p) >= 2:
                lengths[p[0]] = int(p[1])
    return lengths


def load_pandepth_mean(depth_dir):
    """
    从 pandepth 输出读取每个 contig 的平均深度。
    pandepth 输出格式: contig  window_start  window_end  depth
    聚合为每个 contig 的加权平均深度。
    """
    depth_data = defaultdict(list)  # {contig: [(length, depth), ...]}

    # 查找 pandepth 输出文件
    candidates = (
        glob.glob(os.path.join(depth_dir, "*.depth.txt")) +
        glob.glob(os.path.join(depth_dir, "*.windows.bed")) +
        glob.glob(os.path.join(depth_dir, "*.win*.txt")) +
        glob.glob(os.path.join(depth_dir, "*.stat"))
    )

    if not candidates:
        return {}

    # 优先处理窗口深度文件
    for filepath in candidates:
        try:
            with open(filepath) as f:
                for line in f:
                    if line.startswith('#') or not line.strip():
                        continue
                    p = line.split()
                    if len(p) >= 4:
                        # 格式: contig start end depth
                        try:
                            contig = p[0]
                            start  = int(p[1])
                            end    = int(p[2])
                            depth  = float(p[3])
                            window_len = end - start
                            depth_data[contig].append((window_len, depth))
                        except (ValueError, IndexError):
                            continue
        except Exception as e:
            print(f"  Warning: could not read {filepath}: {e}", file=sys.stderr)

    # 计算加权平均
    mean_depths = {}
    for contig, windows in depth_data.items():
        total_bp   = sum(w for w, d in windows)
        total_cov  = sum(w * d for w, d in windows)
        if total_bp > 0:
            mean_depths[contig] = total_cov / total_bp

    return mean_depths


def load_samtools_mean(depth_dir):
    """从 samtools depth fallback 文件读取平均深度"""
    mean_depths = {}
    for fname in glob.glob(os.path.join(depth_dir, "*.mean_depth.txt")):
        with open(fname) as f:
            for line in f:
                p = line.split()
                if len(p) >= 2:
                    try:
                        mean_depths[p[0]] = float(p[1])
                    except ValueError:
                        pass
    return mean_depths


def classify_by_depth(depth, base_value,
                      haplo_low=0.5, haplo_high=1.5,
                      diplo_high=2.5, triplo_high=3.5, tetra_high=4.5):
    """
    根据覆盖深度和 base_value 判断 dosage 类型。
    """
    ratio = depth / base_value if base_value > 0 else 0

    if depth < base_value * haplo_low:
        return "low_cov"
    elif ratio < haplo_high:
        return "haplotig"
    elif ratio < diplo_high:
        return "diplotig"
    elif ratio < triplo_high:
        return "triplotig"
    elif ratio < tetra_high:
        return "tetraplotig"
    else:
        return "collapsed"


def plot_histogram(mean_depths, base_value, output_path):
    """生成深度直方图，用于确认 BASE_VALUE"""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        import numpy as np

        depths = list(mean_depths.values())
        max_depth = base_value * 6
        depths_clipped = [min(d, max_depth) for d in depths]

        fig, ax = plt.subplots(figsize=(12, 6))

        # 按碱基数量加权的直方图
        bins = np.linspace(0, max_depth, 120)
        ax.hist(depths_clipped, bins=bins, color='steelblue',
                alpha=0.75, edgecolor='none')

        # 标注各个拷贝数预期位置
        for n, label, color in [
            (1, "Haplotig\n(1×)", '#2ecc71'),
            (2, "Diplotig\n(2×)", '#f39c12'),
            (3, "Triplotig\n(3×)", '#e74c3c'),
            (4, "Tetraplotig\n(4×)", '#9b59b6'),
        ]:
            x = base_value * n
            if x <= max_depth:
                ax.axvline(x, color=color, linestyle='--', linewidth=1.5, alpha=0.8)
                ax.text(x, ax.get_ylim()[1] * 0.9, label,
                        ha='center', va='top', fontsize=8, color=color)

        ax.axvline(base_value, color='#2ecc71', linestyle='-', linewidth=2,
                   label=f'BASE_VALUE={base_value}X')

        ax.set_xlabel('Mean Coverage Depth (X)', fontsize=12)
        ax.set_ylabel('Number of Unitigs', fontsize=12)
        ax.set_title('Unitig Depth Distribution\n'
                     '(Check: first peak position = BASE_VALUE)',
                     fontsize=13)
        ax.legend()
        ax.set_xlim(0, max_depth)

        # 标注实际峰值
        hist_vals, hist_bins = np.histogram(depths_clipped, bins=bins)
        peak_bin = hist_bins[np.argmax(hist_vals)]
        ax.annotate(f'Peak ≈ {peak_bin:.1f}X',
                    xy=(peak_bin, max(hist_vals)),
                    xytext=(peak_bin + base_value * 0.5, max(hist_vals) * 0.8),
                    arrowprops=dict(arrowstyle='->', color='red'),
                    color='red', fontsize=10)

        plt.tight_layout()
        plt.savefig(output_path, dpi=150, bbox_inches='tight')
        plt.close()
        print(f"  Histogram saved: {output_path}", file=sys.stderr)
        print(f"  ★ Peak at ≈ {peak_bin:.1f}X — compare with BASE_VALUE={base_value}X",
              file=sys.stderr)
    except ImportError:
        print("  matplotlib not available, skipping histogram", file=sys.stderr)
    except Exception as e:
        print(f"  Warning: could not plot histogram: {e}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Classify unitigs by HiFi depth (dosage analysis)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--depth-dir",    required=True,
                        help="Directory containing pandepth or samtools output")
    parser.add_argument("--fai",          required=True,
                        help="FAI index of all_unitigs.fasta")
    parser.add_argument("--base-value",   type=float, required=True,
                        help="Expected haploid depth (X). See depth histogram peak.")
    parser.add_argument("--haplo-low",    type=float, default=0.5)
    parser.add_argument("--haplo-high",   type=float, default=1.5)
    parser.add_argument("--diplo-high",   type=float, default=2.5)
    parser.add_argument("--triplo-high",  type=float, default=3.5)
    parser.add_argument("--tetra-high",   type=float, default=4.5)
    parser.add_argument("--output",       required=True,
                        help="Output: unitig_dosage_type.txt")
    parser.add_argument("--plot-dir",     default=None,
                        help="Directory for histogram plot")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    # 加载长度信息
    lengths = load_fai(args.fai)
    if args.verbose:
        print(f"  Loaded {len(lengths)} unitigs from FAI", file=sys.stderr)

    # 加载深度数据（优先 pandepth，其次 samtools fallback）
    mean_depths = load_pandepth_mean(args.depth_dir)
    if not mean_depths:
        if args.verbose:
            print("  pandepth output not found, trying samtools fallback...",
                  file=sys.stderr)
        mean_depths = load_samtools_mean(args.depth_dir)

    if not mean_depths:
        print("ERROR: No depth data found. Check depth_dir.", file=sys.stderr)
        sys.exit(1)

    if args.verbose:
        print(f"  Loaded depth for {len(mean_depths)} unitigs", file=sys.stderr)

    # 生成直方图（先于分类，便于确认 BASE_VALUE）
    if args.plot_dir:
        os.makedirs(args.plot_dir, exist_ok=True)
        hist_path = os.path.join(args.plot_dir, "depth_histogram.png")
        plot_histogram(mean_depths, args.base_value, hist_path)

    # 分类
    type_counts  = defaultdict(int)
    type_bp      = defaultdict(int)

    with open(args.output, 'w') as w:
        w.write("# Unitig dosage classification\n")
        w.write(f"# BASE_VALUE={args.base_value}X\n")
        w.write(f"# Boundaries: haplo=[{args.haplo_low}X,{args.haplo_high}X) "
                f"diplo=[{args.haplo_high}X,{args.diplo_high}X) "
                f"triplo=[{args.diplo_high}X,{args.triplo_high}X) "
                f"tetra=[{args.triplo_high}X,{args.tetra_high}X) "
                f"collapsed>={args.tetra_high}X\n")
        w.write("#unitig\tdosage_type\tmean_depth\tlength\tratio_to_base\n")

        # 对 FAI 中所有 unitig 输出（包含无深度数据的）
        all_unitigs = sorted(lengths.keys()) if lengths else sorted(mean_depths.keys())

        for unitig in all_unitigs:
            length = lengths.get(unitig, 0)
            depth  = mean_depths.get(unitig, 0.0)
            ratio  = depth / args.base_value if args.base_value > 0 else 0

            if depth == 0.0 and length > 0:
                dtype = "no_coverage"
            else:
                dtype = classify_by_depth(
                    depth, args.base_value,
                    args.haplo_low, args.haplo_high,
                    args.diplo_high, args.triplo_high, args.tetra_high
                )

            w.write(f"{unitig}\t{dtype}\t{depth:.2f}\t{length}\t{ratio:.3f}\n")
            type_counts[dtype] += 1
            type_bp[dtype] += length

    # 统计摘要
    total_unitigs = sum(type_counts.values())
    total_bp      = sum(type_bp.values())
    print(f"\n=== Dosage Classification Summary (BASE_VALUE={args.base_value}X) ===",
          file=sys.stderr)
    print(f"{'Type':<15} {'Count':>8} {'Total_Gb':>12} {'Pct':>8}", file=sys.stderr)
    print("-" * 48, file=sys.stderr)
    for dtype in ["haplotig", "diplotig", "triplotig", "tetraplotig",
                  "collapsed", "low_cov", "no_coverage"]:
        if type_counts[dtype] == 0:
            continue
        pct = 100.0 * type_counts[dtype] / total_unitigs if total_unitigs else 0
        print(f"{dtype:<15} {type_counts[dtype]:>8} "
              f"{type_bp[dtype]/1e9:>11.3f}G {pct:>7.1f}%", file=sys.stderr)
    print("-" * 48, file=sys.stderr)
    print(f"{'TOTAL':<15} {total_unitigs:>8} {total_bp/1e9:>11.3f}G",
          file=sys.stderr)

    if args.verbose:
        print(f"\n  Output: {args.output}", file=sys.stderr)
        print(f"\n  ★ tetraplotig unitigs (保守区/管家基因): "
              f"{type_counts['tetraplotig']} ({type_bp['tetraplotig']/1e6:.1f} Mb)",
              file=sys.stderr)
        print(f"  ★ These will be assigned to ALL 4 haplotypes in Step 4.5",
              file=sys.stderr)


if __name__ == "__main__":
    main()
