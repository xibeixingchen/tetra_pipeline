#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
soft_purge.py  (TetraPhase v4.1 — Step 7)
基于四倍体 BUSCO 矩阵仲裁 + Minimap2 自比对的软去冗余。

v4.1 核心改变
────────────
v4  逻辑: "同一 scaffold 出现两次 → 删短保长"（二倍体逻辑）
v4.1 逻辑: "同一单倍型内有两个 scaffold 含同一 Complete BUSCO 基因 → 错误"
           "不同单倍型各有一份 Complete → 正常四倍体，绝对不删"

新增参数
────────
  --busco-remove   busco_remove_candidates.tsv（busco_matrix_tetra.py 输出）
  --busco-protect  busco_protect_list.tsv（busco_matrix_tetra.py 输出）
  --busco          BUSCO full_table.tsv（v4 兼容，仅作额外保护）
"""

import argparse
import sys
from typing import Set


def load_busco_protect_v4(busco_file: str) -> Set[str]:
    """v4 格式：从 full_table.tsv 加载保护 scaffold（含任意 Complete/Duplicated 基因）。"""
    protected: Set[str] = set()
    if not busco_file:
        return protected
    try:
        with open(busco_file) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                p = line.split('\t')
                if len(p) > 2 and p[1] in ("Complete", "Duplicated"):
                    s = p[2].strip()
                    if s:
                        protected.add(s)
    except FileNotFoundError:
        print(f"  Warning: BUSCO file not found: {busco_file}", file=sys.stderr)
    return protected


def load_matrix_tsv(tsv_path: str, col: int = 1) -> Set[str]:
    """
    读取 busco_remove_candidates.tsv 或 busco_protect_list.tsv。
    格式: #haplotype  scaffold
    返回第 col 列（0-indexed）的 scaffold 名称集合。
    """
    items: Set[str] = set()
    if not tsv_path:
        return items
    try:
        with open(tsv_path) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                p = line.rstrip('\n').split('\t')
                if len(p) > col and p[col].strip():
                    items.add(p[col].strip())
    except FileNotFoundError:
        print(f"  Warning: file not found: {tsv_path}", file=sys.stderr)
    return items


def find_paf_redundant(paf_file: str, align_cov: float = 0.90) -> Set[str]:
    """
    从自比对 PAF 找到被更长 scaffold ≥align_cov 覆盖的 query（即冗余 scaffold）。
    """
    redundant: Set[str] = set()
    try:
        with open(paf_file) as f:
            for line in f:
                p = line.split('\t')
                if len(p) < 11:
                    continue
                qname  = p[0]
                qlen   = int(p[1])
                qstart = int(p[2])
                qend   = int(p[3])
                tname  = p[5]
                tlen   = int(p[6])
                if qname == tname:
                    continue
                if qlen > 0 and (qend - qstart) / qlen >= align_cov and qlen < tlen:
                    redundant.add(qname)
    except FileNotFoundError:
        print(f"  Warning: PAF file not found: {paf_file}", file=sys.stderr)
    return redundant


def main():
    parser = argparse.ArgumentParser(
        description="Soft purge with tetraploid BUSCO matrix arbitration (TetraPhase v4.1)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--paf",           required=True,
                        help="Self-alignment PAF (minimap2 -x asm5 -DP)")
    parser.add_argument("--fasta",         required=True,
                        help="Input scaffold FASTA for this haplotype")
    parser.add_argument("--output",        required=True,
                        help="Output purged FASTA")
    parser.add_argument("--busco-remove",  default=None,
                        help="busco_remove_candidates.tsv from busco_matrix_tetra.py")
    parser.add_argument("--busco-protect", default=None,
                        help="busco_protect_list.tsv from busco_matrix_tetra.py")
    parser.add_argument("--busco",         default=None,
                        help="BUSCO full_table.tsv (v4 compat, extra protect list)")
    parser.add_argument("--align-cov",     type=float, default=0.90,
                        help="Minimum alignment coverage to call PAF redundancy")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    # 建立保护集合
    protect_set: Set[str] = set()
    if args.busco_protect:
        p1 = load_matrix_tsv(args.busco_protect, col=1)
        protect_set.update(p1)
        if args.verbose:
            print(f"  BUSCO matrix protect: {len(p1)}", file=sys.stderr)
    if args.busco:
        p2 = load_busco_protect_v4(args.busco)
        protect_set.update(p2)
        if args.verbose:
            print(f"  BUSCO v4 protect: {len(p2)}", file=sys.stderr)

    # 建立主动删除集合（BUSCO 矩阵：同一单倍型内重复）
    explicit_remove: Set[str] = set()
    if args.busco_remove:
        explicit_remove = load_matrix_tsv(args.busco_remove, col=1) - protect_set
        if args.verbose:
            print(f"  BUSCO matrix remove candidates: {len(explicit_remove)}", file=sys.stderr)

    # PAF 冗余
    paf_redundant = find_paf_redundant(args.paf, align_cov=args.align_cov)
    paf_to_remove = paf_redundant - protect_set
    if args.verbose:
        print(f"  PAF redundant: {len(paf_redundant)}  → removing: {len(paf_to_remove)}",
              file=sys.stderr)

    # 最终删除集合
    remove_list = (explicit_remove | paf_to_remove) - protect_set

    # 写出过滤后 FASTA
    kept = removed = 0
    with open(args.fasta) as fin, open(args.output, 'w') as fout:
        write_flag = False
        for line in fin:
            if line.startswith('>'):
                seq_name = line[1:].split()[0]
                write_flag = seq_name not in remove_list
                if write_flag:
                    kept += 1
                else:
                    removed += 1
            if write_flag:
                fout.write(line)

    print(f"[Soft Purge v4.1] Protected: {len(protect_set)}  "
          f"Removed: {removed}  Kept: {kept}", file=sys.stderr)


if __name__ == "__main__":
    main()
