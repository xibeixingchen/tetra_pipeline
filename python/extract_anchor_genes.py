#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_anchor_genes.py  (TetraPhase v4.1 — Step 0)
从 GMAP GFF3 输出中提取高置信度基因-unitig 对应关系，生成转录本锚点文件。

用途
────
- Step 4.5 BP 阶段：注入强制锚点（高质量锚点 emission = 1.0）
- Step 6.5 诊断：BUSCO 矩阵增强、MCScanX 共线性基础

GMAP 调用方式（外部，Step 0 shell 脚本）：
    gmap -D gmap_db -d genome -f 2 -n 1 -t {threads} \\
         --no-chimeras --min-identity=0.85 --min-trimmed-coverage=0.85 \\
         cds.fasta > gmap.gff

GFF3 mRNA 行格式（-f 2）示例：
    utg000123l  gmap  mRNA  1  5200  .  +  .  ID=gene001.mrna1;Name=gene001;coverage=94.5;identity=97.3

输出 TSV 格式（transcriptome_anchors.tsv）：
    #unitig_name  gene_id  anchor_hap  identity  coverage  confidence
"""

import argparse
import re
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# GFF3 parser
# ---------------------------------------------------------------------------

def parse_attributes(attr_str: str) -> Dict[str, str]:
    """解析 GFF3 attribute 字段 (key=value; ...)"""
    attrs: Dict[str, str] = {}
    for part in attr_str.strip().rstrip(";").split(";"):
        part = part.strip()
        if "=" in part:
            k, _, v = part.partition("=")
            attrs[k.strip()] = v.strip()
    return attrs


def parse_gmap_gff(gff_path: str) -> List[Dict]:
    """
    解析 GMAP -f 2 输出的 GFF3 文件。
    只处理 mRNA 行（包含 coverage 和 identity 属性）。

    返回: list of dicts, 每个 dict 包含
        unitig, gene_id, identity, coverage, strand, start, end
    """
    records: List[Dict] = []
    seen_genes: Dict[str, Dict] = {}   # gene_id → best record (by identity)

    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue

            feature = fields[2].lower()
            if feature not in ("mrna", "transcript", "gene"):
                continue

            seqname = fields[0]    # unitig/scaffold name (reference)
            strand  = fields[6]
            start   = int(fields[3])
            end     = int(fields[4])
            attrs   = parse_attributes(fields[8])

            # Gene / transcript ID
            gene_id = (attrs.get("ID") or attrs.get("Name") or attrs.get("gene_id")
                       or f"gene_{seqname}_{start}")
            # Remove GMAP suffix like .mrna1 to get base gene ID
            gene_id = re.sub(r"\.(mrna|transcript)\d+$", "", gene_id, flags=re.IGNORECASE)

            # Identity and coverage (GMAP embeds these in mRNA attributes)
            identity_str = attrs.get("identity") or attrs.get("Identity") or "0"
            coverage_str = attrs.get("coverage") or attrs.get("Coverage") or "0"
            try:
                identity = float(identity_str.rstrip("%"))
                coverage = float(coverage_str.rstrip("%"))
            except ValueError:
                continue

            rec = {
                "unitig":   seqname,
                "gene_id":  gene_id,
                "identity": identity,
                "coverage": coverage,
                "strand":   strand,
                "start":    start,
                "end":      end,
            }

            # Keep best-identity record per gene
            if gene_id not in seen_genes or identity > seen_genes[gene_id]["identity"]:
                seen_genes[gene_id] = rec

    return list(seen_genes.values())


# ---------------------------------------------------------------------------
# Confidence assignment
# ---------------------------------------------------------------------------

def assign_confidence(identity: float, coverage: float,
                       high_id: float = 0.95, high_cov: float = 0.90,
                       med_id:  float = 0.85) -> str:
    """
    根据 GMAP 比对质量分配锚点置信度。

    high:   identity >= high_id  AND  coverage >= high_cov  → Step 4.5 强制锁定
    medium: identity >= med_id   (宽松) → Step 4.5 emission boost
    low:    低于上述阈值 → 不用作锚点
    """
    if identity >= high_id and coverage >= high_cov:
        return "high"
    if identity >= med_id:
        return "medium"
    return "low"


# ---------------------------------------------------------------------------
# Haplotype assignment from unitig name (best-effort)
# ---------------------------------------------------------------------------

def infer_haplotype(unitig_name: str) -> str:
    """
    若 unitig 名称包含单倍型信息（如 H1_utg…），则推断所属单倍型；
    否则返回 'ambiguous'。
    在 Step 4.6 之前调用时，unitig 通常还没有单倍型前缀，
    大多数情况下会返回 'ambiguous'。
    """
    m = re.search(r"(H[1-4])", unitig_name, re.IGNORECASE)
    if m:
        return m.group(1).upper()
    return "ambiguous"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Extract transcriptome anchor genes from GMAP GFF3 (TetraPhase v4.1 Step 0)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--gff",         required=True,
                        help="GMAP GFF3 output (-f 2 mode)")
    parser.add_argument("--out",         required=True,
                        help="Output: transcriptome_anchors.tsv")
    parser.add_argument("--min-identity",  type=float, default=0.85,
                        help="Minimum identity to include any anchor")
    parser.add_argument("--min-coverage",  type=float, default=0.85,
                        help="Minimum coverage to include any anchor")
    parser.add_argument("--high-identity", type=float, default=0.95,
                        help="Identity threshold for 'high' confidence")
    parser.add_argument("--high-coverage", type=float, default=0.90,
                        help="Coverage threshold for 'high' confidence")
    parser.add_argument("--fai",         default=None,
                        help="FAI index of assembly (optional, for unitig length lookup)")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    # Optional: unitig lengths from FAI
    unitig_lengths: Dict[str, int] = {}
    if args.fai:
        try:
            with open(args.fai) as f:
                for line in f:
                    p = line.split("\t")
                    if len(p) >= 2:
                        unitig_lengths[p[0]] = int(p[1])
        except Exception as e:
            print(f"  Warning: could not read FAI {args.fai}: {e}", file=sys.stderr)

    # Parse GFF
    if args.verbose:
        print(f"Parsing GMAP GFF3: {args.gff}", file=sys.stderr)

    all_records = parse_gmap_gff(args.gff)
    if args.verbose:
        print(f"  Total mRNA/gene records: {len(all_records):,}", file=sys.stderr)

    # Filter by minimum thresholds
    records = [
        r for r in all_records
        if r["identity"] >= args.min_identity * 100   # GMAP reports 0-100
        and r["coverage"] >= args.min_coverage * 100
    ]
    if args.verbose:
        print(f"  After min filter (id>={args.min_identity*100:.1f}%, "
              f"cov>={args.min_coverage*100:.1f}%): {len(records):,}", file=sys.stderr)

    # Count by confidence
    conf_counts: Dict[str, int] = defaultdict(int)
    for r in records:
        conf = assign_confidence(
            r["identity"], r["coverage"],
            args.high_identity * 100, args.high_coverage * 100,
            args.min_identity * 100,
        )
        r["confidence"] = conf
        r["anchor_hap"]  = infer_haplotype(r["unitig"])
        conf_counts[conf] += 1

    # Write output
    with open(args.out, "w") as w:
        w.write("# TetraPhase v4.1 transcriptome anchors (Step 0)\n")
        w.write(f"# source: {args.gff}\n")
        w.write(f"# high_id={args.high_identity}  high_cov={args.high_coverage}\n")
        w.write("# COLUMNS:\n")
        w.write("#   unitig_name : GFA node / scaffold name\n")
        w.write("#   gene_id     : GMAP gene identifier\n")
        w.write("#   anchor_hap  : inferred haplotype (usually ambiguous at Step 0)\n")
        w.write("#   identity    : GMAP alignment identity (0-100)\n")
        w.write("#   coverage    : GMAP transcript coverage (0-100)\n")
        w.write("#   confidence  : high / medium / low\n")
        w.write("#unitig_name\tgene_id\tanchor_hap\tidentity\tcoverage\tconfidence\n")

        written = 0
        for r in records:
            if r["confidence"] == "low":
                continue
            w.write(
                f"{r['unitig']}\t{r['gene_id']}\t{r['anchor_hap']}\t"
                f"{r['identity']:.2f}\t{r['coverage']:.2f}\t{r['confidence']}\n"
            )
            written += 1

    print(f"\n=== Transcriptome Anchor Summary ===", file=sys.stderr)
    print(f"  Total mRNA records parsed:  {len(all_records):,}", file=sys.stderr)
    print(f"  After quality filter:        {len(records):,}", file=sys.stderr)
    print(f"  High confidence (locked):    {conf_counts['high']:,}", file=sys.stderr)
    print(f"  Medium confidence (boost):   {conf_counts['medium']:,}", file=sys.stderr)
    print(f"  Written to output:           {written:,}", file=sys.stderr)
    print(f"  Output: {args.out}", file=sys.stderr)

    if written == 0:
        print("  WARNING: No anchors written. Check GMAP output and thresholds.",
              file=sys.stderr)


if __name__ == "__main__":
    main()
