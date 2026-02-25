#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
busco_matrix_tetra.py  (TetraPhase v4.1 — Step 7)
四倍体 BUSCO 矩阵仲裁：识别并标记同一单倍型内的冗余 scaffold。

核心逻辑（v4 → v4.1 关键改变）
──────────────────────────────
v4 soft_purge.py 的判断: "同一 scaffold 出现两次 → 删短"（二倍体逻辑）
v4.1 判断: "同一单倍型内有两个 scaffold 含同一 Complete BUSCO 基因 → 真正错误"
           "不同单倍型各有一份 Complete → 正常四倍体，不删"

算法
────
1. 读取四条单倍型的 BUSCO full_table.tsv
2. 构建 gene × haplotype × [(scaffold, score, status)] 矩阵
3. 对每个基因、每条单倍型：
     if len(complete_hits) >= 2: 同一单倍型内重复 → 保留得分最高者，其余标记 remove
4. 一票否决：若某 scaffold 含该单倍型内唯一的 Complete 基因 → 绝对保留
5. 输出:
     busco_remove_candidates.tsv   — {hap: [scaffold_to_remove]}
     busco_protect_list.tsv        — 绝对保护的 scaffold（含唯一 BUSCO 基因）

与 soft_purge.py 的协作
──────────────────────
soft_purge.py 的 --busco 参数接受保护列表（v4 格式）。
v4.1 中 soft_purge.py 会额外读取 busco_remove_candidates.tsv 主动删除冗余。
"""

import argparse
import os
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Set, Tuple


HAPLOTYPES = ["H1", "H2", "H3", "H4"]


# ─────────────────────────────────────────────────────────────────────────────
# BUSCO full_table.tsv parser
# ─────────────────────────────────────────────────────────────────────────────

def load_busco_full_table(path: str) -> List[dict]:
    """
    Parse BUSCO full_table.tsv.
    Returns list of {gene_id, status, scaffold, start, end, strand, score, length}

    Handles both BUSCO v4 (9 cols) and v5 (8 cols) formats.
    Only returns Complete and Duplicated entries.
    """
    records: List[dict] = []
    if not path or not os.path.exists(path):
        return records

    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            gene_id  = p[0]
            status   = p[1]
            if status not in ("Complete", "Duplicated"):
                continue
            scaffold = p[2] if len(p) > 2 else ""
            start    = int(p[3]) if len(p) > 3 and p[3].isdigit() else 0
            end      = int(p[4]) if len(p) > 4 and p[4].isdigit() else 0
            strand   = p[5] if len(p) > 5 else "."
            score    = float(p[6]) if len(p) > 6 else 0.0
            length   = int(p[7]) if len(p) > 7 and p[7].isdigit() else 0

            records.append({
                "gene_id":  gene_id,
                "status":   status,
                "scaffold": scaffold,
                "start":    start,
                "end":      end,
                "strand":   strand,
                "score":    score,
                "length":   length,
            })
    return records


# ─────────────────────────────────────────────────────────────────────────────
# Build BUSCO matrix
# ─────────────────────────────────────────────────────────────────────────────

def build_matrix(
    hap_records: Dict[str, List[dict]]
) -> Dict[str, Dict[str, List[dict]]]:
    """
    Build gene × haplotype × [records] matrix.
    Returns {gene_id: {hap: [record, ...]}}
    """
    all_genes: Set[str] = set()
    for records in hap_records.values():
        for r in records:
            all_genes.add(r["gene_id"])

    matrix: Dict[str, Dict[str, List[dict]]] = {}
    for gene in all_genes:
        matrix[gene] = {hap: [] for hap in HAPLOTYPES}
        for hap in HAPLOTYPES:
            matrix[gene][hap] = [
                r for r in hap_records.get(hap, [])
                if r["gene_id"] == gene
            ]
    return matrix


# ─────────────────────────────────────────────────────────────────────────────
# Tetraploid arbitration
# ─────────────────────────────────────────────────────────────────────────────

def arbitrate(
    matrix: Dict[str, Dict[str, List[dict]]]
) -> Tuple[Dict[str, Set[str]], Dict[str, Set[str]]]:
    """
    Core v4.1 arbitration logic.

    Returns:
        remove_candidates  {hap: {scaffold_to_remove, ...}}
        protect_list       {hap: {scaffold_absolutely_protected, ...}}
    """
    remove_candidates: Dict[str, Set[str]] = {h: set() for h in HAPLOTYPES}
    protect_list: Dict[str, Set[str]]      = {h: set() for h in HAPLOTYPES}

    # Pass 1: identify within-haplotype duplicates
    for gene, hap_data in matrix.items():
        for hap in HAPLOTYPES:
            records = hap_data[hap]
            if len(records) < 2:
                continue
            # Sort by score descending → keep best, remove rest
            sorted_recs = sorted(records, key=lambda r: r["score"], reverse=True)
            best_scaffold = sorted_recs[0]["scaffold"]
            protect_list[hap].add(best_scaffold)
            for r in sorted_recs[1:]:
                if r["scaffold"] and r["scaffold"] != best_scaffold:
                    remove_candidates[hap].add(r["scaffold"])

    # Pass 2: one-veto — if a scaffold contains a gene that is the ONLY
    #          Complete entry for that gene in that haplotype, protect it
    # (i.e., if scaffold X is the only source of gene G in H1 → don't remove X)
    scaffold_unique_genes: Dict[str, Dict[str, Set[str]]] = {
        h: defaultdict(set) for h in HAPLOTYPES
    }
    for gene, hap_data in matrix.items():
        for hap in HAPLOTYPES:
            records = hap_data[hap]
            if len(records) == 1:
                scaffold_unique_genes[hap][records[0]["scaffold"]].add(gene)

    for hap in HAPLOTYPES:
        for scaffold in list(remove_candidates[hap]):
            if scaffold_unique_genes[hap].get(scaffold):
                # Contains a unique gene → veto removal
                remove_candidates[hap].discard(scaffold)
                protect_list[hap].add(scaffold)

    # Remove protected scaffolds from remove list
    for hap in HAPLOTYPES:
        remove_candidates[hap] -= protect_list[hap]

    return remove_candidates, protect_list


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Tetraploid BUSCO matrix arbitration (TetraPhase v4.1 Step 7)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    for hap in HAPLOTYPES:
        parser.add_argument(
            f"--busco-{hap.lower()}",
            metavar="TSV",
            default=None,
            help=f"BUSCO full_table.tsv for {hap}",
        )
    parser.add_argument("--remove-out",  required=True,
                        help="Output TSV: scaffolds to remove per haplotype")
    parser.add_argument("--protect-out", required=True,
                        help="Output TSV: scaffolds to protect per haplotype")
    parser.add_argument("--report",      default=None,
                        help="Optional: human-readable report")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    # Load BUSCO tables
    hap_records: Dict[str, List[dict]] = {}
    n_loaded = 0
    for hap in HAPLOTYPES:
        path = getattr(args, f"busco_{hap.lower()}", None)
        if path and os.path.exists(path):
            recs = load_busco_full_table(path)
            hap_records[hap] = recs
            n_loaded += 1
            if args.verbose:
                print(f"  {hap}: {len(recs):,} Complete/Duplicated entries", file=sys.stderr)
        else:
            hap_records[hap] = []
            if args.verbose:
                print(f"  {hap}: not provided", file=sys.stderr)

    if n_loaded == 0:
        print("Warning: no BUSCO tables loaded. Writing empty outputs.", file=sys.stderr)
        for path in (args.remove_out, args.protect_out):
            with open(path, "w") as f:
                f.write("#haplotype\tscaffold\n")
        sys.exit(0)

    # Build matrix
    print(f"Building BUSCO matrix ({n_loaded} haplotypes)...", file=sys.stderr)
    matrix = build_matrix(hap_records)
    print(f"  {len(matrix):,} BUSCO genes in matrix", file=sys.stderr)

    # Arbitrate
    print("Running tetraploid arbitration...", file=sys.stderr)
    remove_candidates, protect_list = arbitrate(matrix)

    total_remove  = sum(len(s) for s in remove_candidates.values())
    total_protect = sum(len(s) for s in protect_list.values())
    print(f"  Remove candidates: {total_remove}", file=sys.stderr)
    print(f"  Protect list:      {total_protect}", file=sys.stderr)

    # Write outputs
    with open(args.remove_out, "w") as f:
        f.write("# TetraPhase v4.1 BUSCO matrix arbitration — scaffolds to remove\n")
        f.write("# These scaffolds have within-haplotype BUSCO duplication\n")
        f.write("#haplotype\tscaffold\n")
        for hap in HAPLOTYPES:
            for scaffold in sorted(remove_candidates[hap]):
                f.write(f"{hap}\t{scaffold}\n")

    with open(args.protect_out, "w") as f:
        f.write("# TetraPhase v4.1 BUSCO matrix arbitration — scaffolds to protect\n")
        f.write("# These scaffolds contain unique BUSCO genes and must not be removed\n")
        f.write("#haplotype\tscaffold\n")
        for hap in HAPLOTYPES:
            for scaffold in sorted(protect_list[hap]):
                f.write(f"{hap}\t{scaffold}\n")

    # Optional report
    if args.report:
        with open(args.report, "w") as rpt:
            rpt.write("=" * 60 + "\n")
            rpt.write("  TetraPhase v4.1 BUSCO Matrix Arbitration Report\n")
            rpt.write("=" * 60 + "\n\n")
            rpt.write("=== Matrix Summary ===\n")
            normal = intra_dup = cross_ok = missing_all = 0
            for gene, hap_data in matrix.items():
                counts = [len(hap_data[h]) for h in HAPLOTYPES]
                if all(c == 1 for c in counts):
                    normal += 1
                elif any(c >= 2 for c in counts):
                    intra_dup += 1
                elif all(c == 0 for c in counts):
                    missing_all += 1
                else:
                    cross_ok += 1
            rpt.write(f"  Normal (each hap has exactly 1 copy): {normal:,}\n")
            rpt.write(f"  Within-haplotype duplicated (ERROR):  {intra_dup:,}\n")
            rpt.write(f"  Partial/other patterns:               {cross_ok:,}\n")
            rpt.write(f"  All 4 haplotypes missing:             {missing_all:,}\n\n")
            rpt.write("=== Arbitration Results ===\n")
            for hap in HAPLOTYPES:
                rpt.write(f"  {hap}:\n")
                rpt.write(f"    Remove candidates: {len(remove_candidates[hap])}\n")
                rpt.write(f"    Protected:         {len(protect_list[hap])}\n")
                if args.verbose and remove_candidates[hap]:
                    for s in sorted(remove_candidates[hap])[:10]:
                        rpt.write(f"      remove: {s}\n")
            rpt.write("\n=== Key Principle ===\n")
            rpt.write("  v4.1: within-haplotype Duplicated = error (remove shorter/lower-score)\n")
            rpt.write("  v4.1: cross-haplotype each having 1 copy = normal tetraploid\n")

    # Per-haplotype summary
    print("\n=== BUSCO Arbitration Summary ===", file=sys.stderr)
    print(f"{'Haplotype':<12} {'Remove':>8} {'Protect':>9}", file=sys.stderr)
    print("-" * 32, file=sys.stderr)
    for hap in HAPLOTYPES:
        print(f"  {hap:<10} {len(remove_candidates[hap]):>8} {len(protect_list[hap]):>9}",
              file=sys.stderr)
    print(f"\n  Remove list  → {args.remove_out}", file=sys.stderr)
    print(f"  Protect list → {args.protect_out}", file=sys.stderr)


if __name__ == "__main__":
    main()
