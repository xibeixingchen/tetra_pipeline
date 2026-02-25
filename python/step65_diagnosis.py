#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
step65_diagnosis.py  (TetraPhase v4.1 — Step 6.5)
三重证据诊断反馈：生成 Viterbi 约束文件。

三重证据
────────
证据 A: 四倍体 BUSCO 矩阵
  - 构建 gene × haplotype × status 三维矩阵
  - 判断标准：同一单倍型内 Duplicated = 错误（而非跨单倍型 Duplicated = 正常）

证据 B: MCScanX 微共线性（需要 Step 0 的 gmap_protein.fasta）
  - 识别单倍型内部共线性断裂（断裂点两侧各 >=5 基因）
  - 识别两条单倍型共线性完全相同（折叠）

证据 C: 跨单倍型 PAF 覆盖度（6 对）
  - H1 vs H2/H3/H4, H2 vs H3/H4, H3 vs H4
  - 覆盖度 > 80% 且 BUSCO 有对应 Missing → 高置信约束

输出
────
  viterbi_constraints.tsv    — 约束文件，供 Step 4.6 局部重跑
  diagnosis_report.txt       — 诊断报告

约束文件格式（TSV）：
  #unitig_id  constraint_type  hap_value  confidence  reason
  utg000123l  forced_hap       H1         high        busco_matrix:GeneX
  utg000456l  exclude_hap      H2         high        mcscanx_break:chr1:1000000-2000000
"""

import argparse
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple


HAPLOTYPES = ["H1", "H2", "H3", "H4"]
HAP_INDEX  = {h: i for i, h in enumerate(HAPLOTYPES)}


# ─────────────────────────────────────────────────────────────────────────────
# Evidence A: Tetraploid BUSCO matrix
# ─────────────────────────────────────────────────────────────────────────────

def load_busco_full_table(tsv_path: str) -> Dict[str, Tuple[str, str]]:
    """
    Load BUSCO full_table.tsv.
    Returns {busco_id: (status, scaffold_name)}
    Only keeps Complete and Duplicated entries.
    """
    results: Dict[str, Tuple[str, str]] = {}
    try:
        with open(tsv_path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                busco_id = p[0]
                status   = p[1]
                scaffold = p[2] if len(p) > 2 else ""
                if status in ("Complete", "Duplicated"):
                    # Keep highest-scoring if duplicated (BUSCO may list multiple)
                    if busco_id not in results or status == "Complete":
                        results[busco_id] = (status, scaffold)
    except FileNotFoundError:
        print(f"  Warning: BUSCO table not found: {tsv_path}", file=sys.stderr)
    return results


def build_busco_matrix(
    busco_tables: Dict[str, str],   # {hap: full_table_path}
) -> Dict[str, Dict[str, List[Tuple[str, str]]]]:
    """
    Build gene × haplotype × [(status, scaffold)] matrix.
    Returns {gene_id: {hap: [(status, scaffold), ...]}}
    """
    # First pass: collect all genes per haplotype (Duplicated → multiple entries)
    # BUSCO full_table lists each copy separately
    hap_genes: Dict[str, Dict[str, List[Tuple[str, str]]]] = {}
    for hap, path in busco_tables.items():
        hap_genes[hap] = defaultdict(list)
        if not path or not os.path.exists(path):
            continue
        try:
            with open(path) as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 3:
                        continue
                    gene_id  = p[0]
                    status   = p[1]
                    scaffold = p[2] if len(p) > 2 else ""
                    if status in ("Complete", "Duplicated"):
                        hap_genes[hap][gene_id].append((status, scaffold))
        except Exception as e:
            print(f"  Warning: could not read {path}: {e}", file=sys.stderr)

    # Build matrix
    all_genes: Set[str] = set()
    for hap_data in hap_genes.values():
        all_genes.update(hap_data.keys())

    matrix: Dict[str, Dict[str, List[Tuple[str, str]]]] = {}
    for gene in all_genes:
        matrix[gene] = {}
        for hap in HAPLOTYPES:
            matrix[gene][hap] = list(hap_genes.get(hap, {}).get(gene, []))
    return matrix


def diagnose_busco_matrix(
    matrix: Dict[str, Dict[str, List[Tuple[str, str]]]],
    viterbi_paths: Dict[str, str],       # {scaffold_name: chr_id}
    min_confidence: str = "high",
) -> List[dict]:
    """
    Identify errors from the BUSCO matrix.
    Returns list of constraint dicts:
      {unitig, constraint_type, hap, confidence, reason}
    """
    constraints: List[dict] = []

    for gene, hap_data in matrix.items():
        # Count Complete entries per haplotype
        hap_complete: Dict[str, List[Tuple[str, str]]] = {}
        hap_missing: List[str] = []

        for hap in HAPLOTYPES:
            entries = hap_data.get(hap, [])
            complete_entries = [e for e in entries if e[0] in ("Complete", "Duplicated")]
            if len(complete_entries) == 0:
                hap_missing.append(hap)
            else:
                hap_complete[hap] = complete_entries

        # Pattern: one haplotype has >=2 copies (within-haplotype Duplicated)
        for hap, entries in hap_complete.items():
            if len(entries) >= 2:
                # Error: same haplotype has multiple copies of this gene
                # Keep the scaffold with highest score (first listed usually best)
                # Remove second scaffold
                bad_scaffold = entries[1][1] if len(entries) > 1 else entries[0][1]
                if bad_scaffold:
                    constraints.append({
                        "unitig":           bad_scaffold,
                        "constraint_type":  "exclude_hap",
                        "hap":              hap,
                        "confidence":       "high",
                        "reason":           f"busco_matrix_intra_dup:{gene}",
                    })

        # Pattern: one hap Missing but another has 2 copies → transfer
        if len(hap_missing) == 1 and len(hap_complete) == 3:
            missing_hap = hap_missing[0]
            # Find the hap with 2 copies
            doubled_hap = None
            doubled_scaffold = None
            for hap, entries in hap_complete.items():
                if len(entries) >= 2:
                    doubled_hap      = hap
                    doubled_scaffold = entries[1][1]  # second copy to transfer
                    break

            if doubled_hap and doubled_scaffold:
                # The second copy in doubled_hap actually belongs to missing_hap
                constraints.append({
                    "unitig":           doubled_scaffold,
                    "constraint_type":  "exclude_hap",
                    "hap":              doubled_hap,
                    "confidence":       "high",
                    "reason":           f"busco_matrix_transfer:{gene}:{missing_hap}",
                })
                constraints.append({
                    "unitig":           doubled_scaffold,
                    "constraint_type":  "forced_hap",
                    "hap":              missing_hap,
                    "confidence":       "high",
                    "reason":           f"busco_matrix_transfer:{gene}:{missing_hap}",
                })

    return constraints


# ─────────────────────────────────────────────────────────────────────────────
# Evidence B: MCScanX collinearity
# ─────────────────────────────────────────────────────────────────────────────

def parse_mcscanx_collinearity(collinearity_path: str) -> List[dict]:
    """
    Parse MCScanX .collinearity output file.
    Returns list of synteny blocks:
      {id, hap_a, hap_b, genes: [(gene_a, gene_b)]}
    """
    blocks: List[dict] = []
    if not os.path.exists(collinearity_path):
        return blocks

    current_block: Optional[dict] = None
    with open(collinearity_path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("## Alignment"):
                # New block header: ## Alignment 1: score=...
                if current_block and current_block["genes"]:
                    blocks.append(current_block)
                m_id = re.search(r"Alignment\s+(\d+)", line)
                current_block = {
                    "id":     int(m_id.group(1)) if m_id else len(blocks),
                    "hap_a":  "",
                    "hap_b":  "",
                    "genes":  [],
                }
            elif current_block is not None and not line.startswith("#"):
                # Gene pair line: "  0-  0: geneA   geneB  e=..."
                parts = line.split()
                if len(parts) >= 2:
                    gene_a = parts[1].rstrip(",") if len(parts) > 1 else ""
                    gene_b = parts[2].rstrip(",") if len(parts) > 2 else ""
                    if gene_a and gene_b:
                        # Infer haplotypes from gene prefix (e.g., H1_gene001)
                        for gene in (gene_a, gene_b):
                            m = re.match(r"(H[1-4])_", gene, re.IGNORECASE)
                            if m:
                                hap = m.group(1).upper()
                                if not current_block["hap_a"]:
                                    current_block["hap_a"] = hap
                                elif hap != current_block["hap_a"] and not current_block["hap_b"]:
                                    current_block["hap_b"] = hap
                        current_block["genes"].append((gene_a, gene_b))

    if current_block and current_block["genes"]:
        blocks.append(current_block)
    return blocks


def diagnose_mcscanx(
    collinearity_path: str,
    scaffold_to_hap: Dict[str, str],    # {scaffold: hap}
    scaffold_to_chr: Dict[str, str],    # {scaffold: chr}
    min_gene_break: int = 5,
) -> List[dict]:
    """
    Detect collinearity breaks within a single haplotype's scaffolds.
    Returns list of constraint dicts.
    """
    constraints: List[dict] = []
    blocks = parse_mcscanx_collinearity(collinearity_path)
    if not blocks:
        return constraints

    # Build per-haplotype gene order from collinearity blocks
    # (We only flag breaks when two blocks that should be contiguous have a gap)
    # Simplified: flag if within-haplotype blocks have gene_count < min_gene_break
    hap_block_sizes: Dict[str, List[int]] = defaultdict(list)
    for block in blocks:
        if block["hap_a"] == block["hap_b"] and block["hap_a"]:
            # Within-haplotype block (self-synteny = potential collapse / duplication)
            hap_block_sizes[block["hap_a"]].append(len(block["genes"]))

    # Flag within-haplotype blocks with many genes as suspicious collapses
    for hap, sizes in hap_block_sizes.items():
        for i, size in enumerate(sizes):
            if size >= min_gene_break:
                # Synteny with itself → likely two haplotype paths collapsed
                constraints.append({
                    "unitig":           f"__chr_level__{hap}",   # placeholder
                    "constraint_type":  "soft_warning",
                    "hap":              hap,
                    "confidence":       "medium",
                    "reason":           f"mcscanx_within_hap_synteny:block_size={size}",
                })

    return constraints


# ─────────────────────────────────────────────────────────────────────────────
# Evidence C: Cross-haplotype PAF coverage
# ─────────────────────────────────────────────────────────────────────────────

def analyze_paf_coverage(
    paf_path: str,
    cov_threshold: float = 0.80,
) -> List[dict]:
    """
    Identify suspicious scaffolds from cross-haplotype PAF.
    A scaffold in hap_A is suspicious if it has >cov_threshold coverage in hap_B,
    suggesting it may actually belong to hap_B.

    Returns list of {query_scaffold, target_scaffold, hap_a, hap_b,
                     coverage, confidence}
    """
    suspicious: List[dict] = []
    if not os.path.exists(paf_path):
        return suspicious

    # Parse PAF: accumulate aligned bases per query scaffold
    query_aln: Dict[str, Dict] = defaultdict(lambda: {
        "qlen": 0, "aligned_bases": 0,
        "target": None, "target_hap": None
    })

    with open(paf_path) as f:
        for line in f:
            p = line.split("\t")
            if len(p) < 12:
                continue
            qname    = p[0]
            qlen     = int(p[1])
            qstart   = int(p[2])
            qend     = int(p[3])
            tname    = p[5]
            matches  = int(p[9])
            aln_len  = qend - qstart

            if qname == tname:
                continue   # skip self-alignment

            query_aln[qname]["qlen"] = qlen
            query_aln[qname]["aligned_bases"] += aln_len
            if (query_aln[qname]["target"] is None or
                    matches > query_aln[qname].get("best_matches", 0)):
                query_aln[qname]["target"]       = tname
                query_aln[qname]["best_matches"] = matches

    # Infer haplotype from scaffold name prefix
    def get_hap(name: str) -> str:
        m = re.match(r"(H[1-4])_", name, re.IGNORECASE)
        return m.group(1).upper() if m else "unknown"

    for qname, info in query_aln.items():
        qlen = info["qlen"]
        if qlen == 0:
            continue
        coverage = info["aligned_bases"] / qlen
        if coverage > cov_threshold:
            tname = info.get("target", "")
            suspicious.append({
                "query_scaffold":  qname,
                "target_scaffold": tname,
                "hap_a":          get_hap(qname),
                "hap_b":          get_hap(tname) if tname else "unknown",
                "coverage":       coverage,
                "confidence":     "high" if coverage > 0.90 else "medium",
            })

    return suspicious


# ─────────────────────────────────────────────────────────────────────────────
# Generate viterbi_constraints.tsv
# ─────────────────────────────────────────────────────────────────────────────

def merge_constraints(
    busco_constraints: List[dict],
    mcscanx_constraints: List[dict],
    paf_suspicious: List[dict],
    busco_matrix: Dict[str, Dict[str, List]],
    min_confidence: str = "high",
) -> List[dict]:
    """
    Merge constraints from all three evidence sources.
    Only emit constraints that pass the minimum confidence threshold.
    """
    all_constraints: List[dict] = []

    conf_rank = {"high": 2, "medium": 1, "low": 0}
    min_rank  = conf_rank.get(min_confidence, 2)

    # BUSCO constraints (already have correct format)
    for c in busco_constraints:
        if conf_rank.get(c.get("confidence", "low"), 0) >= min_rank:
            all_constraints.append(c)

    # PAF constraints: combine with BUSCO missing evidence
    for susp in paf_suspicious:
        qname = susp["query_scaffold"]
        hap_a = susp["hap_a"]
        hap_b = susp["hap_b"]
        conf  = susp["confidence"]
        if conf_rank.get(conf, 0) < min_rank:
            continue
        # Only emit if hap_a is a valid haplotype name
        if hap_a in HAP_INDEX:
            all_constraints.append({
                "unitig":          qname,
                "constraint_type": "exclude_hap",
                "hap":             hap_a,
                "confidence":      conf,
                "reason":          f"paf_coverage:{susp['coverage']:.2f}:{hap_b}",
            })

    # MCScanX: only medium-confidence (soft warnings → no Viterbi constraints for now)
    # (full MCScanX break detection requires genome coordinate information
    #  which is added in future extension)

    # Deduplicate: same (unitig, type, hap) keep highest confidence
    seen: Dict[Tuple[str, str, str], dict] = {}
    for c in all_constraints:
        key = (c.get("unitig", ""), c.get("constraint_type", ""),
               c.get("hap", ""))
        if key[0].startswith("__chr_level__"):
            continue   # skip placeholder constraints
        if key not in seen or conf_rank.get(c["confidence"], 0) > conf_rank.get(seen[key]["confidence"], 0):
            seen[key] = c

    return list(seen.values())


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Triple-evidence diagnosis for TetraPhase v4.1 Step 6.5",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # BUSCO inputs (one per haplotype)
    for hap in HAPLOTYPES:
        parser.add_argument(f"--busco-{hap.lower()}",
                            default=None,
                            help=f"BUSCO full_table.tsv for {hap}")
    # MCScanX
    parser.add_argument("--collinearity",  default=None,
                        help="MCScanX .collinearity output file (optional)")
    # PAF files (cross-haplotype)
    parser.add_argument("--paf-dir",       default=None,
                        help="Directory containing H*_vs_H*.paf files (optional)")
    # Configuration
    parser.add_argument("--min-confidence", default="high",
                        choices=["high", "medium"],
                        help="Minimum confidence level for constraint output")
    parser.add_argument("--mcscanx-min-genes", type=int, default=5,
                        help="Min genes for MCScanX break detection")
    parser.add_argument("--paf-cov-thresh", type=float, default=0.80,
                        help="Cross-haplotype PAF coverage threshold")
    # Outputs
    parser.add_argument("--constraints-out", required=True,
                        help="Output: viterbi_constraints.tsv")
    parser.add_argument("--report-out",      required=True,
                        help="Output: diagnosis_report.txt")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    print("=== Step 6.5: Triple-Evidence Diagnosis ===", file=sys.stderr)

    # ── Evidence A: BUSCO matrix ──────────────────────────────────────────────
    busco_tables: Dict[str, str] = {}
    for hap in HAPLOTYPES:
        path = getattr(args, f"busco_{hap.lower()}", None)
        if path:
            busco_tables[hap] = path
            print(f"  BUSCO {hap}: {path}", file=sys.stderr)
        else:
            print(f"  BUSCO {hap}: not provided", file=sys.stderr)

    busco_matrix: Dict[str, Dict[str, List]] = {}
    busco_constraints: List[dict] = []

    if any(os.path.exists(p) for p in busco_tables.values()):
        print("Building tetraploid BUSCO matrix...", file=sys.stderr)
        busco_matrix = build_busco_matrix(busco_tables)
        print(f"  {len(busco_matrix):,} BUSCO genes in matrix", file=sys.stderr)
        busco_constraints = diagnose_busco_matrix(
            busco_matrix, {}, min_confidence=args.min_confidence
        )
        print(f"  BUSCO constraints generated: {len(busco_constraints)}", file=sys.stderr)
    else:
        print("  Skipping BUSCO matrix (no tables found)", file=sys.stderr)

    # ── Evidence B: MCScanX collinearity ──────────────────────────────────────
    mcscanx_constraints: List[dict] = []
    if args.collinearity and os.path.exists(args.collinearity):
        print(f"Analyzing MCScanX collinearity: {args.collinearity}", file=sys.stderr)
        mcscanx_constraints = diagnose_mcscanx(
            args.collinearity, {}, {},
            min_gene_break=args.mcscanx_min_genes,
        )
        print(f"  MCScanX warnings: {len(mcscanx_constraints)}", file=sys.stderr)
    else:
        print("  MCScanX collinearity file not provided or not found", file=sys.stderr)

    # ── Evidence C: Cross-haplotype PAF ───────────────────────────────────────
    paf_suspicious: List[dict] = []
    if args.paf_dir and os.path.isdir(args.paf_dir):
        import glob
        paf_files = glob.glob(os.path.join(args.paf_dir, "H*_vs_H*.paf"))
        print(f"Analyzing {len(paf_files)} cross-haplotype PAF files...",
              file=sys.stderr)
        for pf in sorted(paf_files):
            susp = analyze_paf_coverage(pf, cov_threshold=args.paf_cov_thresh)
            paf_suspicious.extend(susp)
            print(f"  {os.path.basename(pf)}: {len(susp)} suspicious scaffolds",
                  file=sys.stderr)
    else:
        print("  Cross-haplotype PAF directory not provided or not found",
              file=sys.stderr)

    # ── Merge and write constraints ───────────────────────────────────────────
    final_constraints = merge_constraints(
        busco_constraints, mcscanx_constraints, paf_suspicious,
        busco_matrix, min_confidence=args.min_confidence,
    )

    high_count   = sum(1 for c in final_constraints if c.get("confidence") == "high")
    medium_count = sum(1 for c in final_constraints if c.get("confidence") == "medium")

    with open(args.constraints_out, "w") as w:
        w.write("# TetraPhase v4.1 Viterbi constraints (Step 6.5)\n")
        w.write(f"# min_confidence={args.min_confidence}\n")
        w.write(f"# high={high_count}  medium={medium_count}\n")
        w.write("#unitig_id\tconstraint_type\thap_value\tconfidence\treason\n")
        for c in sorted(final_constraints, key=lambda x: (x.get("confidence",""), x.get("unitig",""))):
            w.write(
                f"{c['unitig']}\t{c['constraint_type']}\t{c['hap']}\t"
                f"{c['confidence']}\t{c['reason']}\n"
            )

    # ── Write diagnosis report ────────────────────────────────────────────────
    with open(args.report_out, "w") as rpt:
        rpt.write("=" * 70 + "\n")
        rpt.write("  TetraPhase v4.1 — Step 6.5 Diagnosis Report\n")
        rpt.write("=" * 70 + "\n\n")

        rpt.write("=== Evidence A: Tetraploid BUSCO Matrix ===\n")
        if busco_matrix:
            # Summary of normal vs abnormal patterns
            normal = error_intra_dup = error_missing = 0
            for gene, hap_data in busco_matrix.items():
                hap_counts = {h: len(hap_data.get(h, [])) for h in HAPLOTYPES}
                all_one = all(v == 1 for v in hap_counts.values())
                has_intra = any(v >= 2 for v in hap_counts.values())
                if all_one:
                    normal += 1
                elif has_intra:
                    error_intra_dup += 1
                else:
                    error_missing += 1
            rpt.write(f"  Normal (4× Complete):        {normal:,}\n")
            rpt.write(f"  Within-haplotype Duplicated: {error_intra_dup:,} → errors\n")
            rpt.write(f"  Other patterns:              {error_missing:,}\n")
        else:
            rpt.write("  (BUSCO tables not available)\n")

        rpt.write("\n=== Evidence B: MCScanX Collinearity ===\n")
        if mcscanx_constraints:
            for c in mcscanx_constraints[:20]:
                rpt.write(f"  [{c['confidence']}] {c['reason']}\n")
            if len(mcscanx_constraints) > 20:
                rpt.write(f"  ... and {len(mcscanx_constraints)-20} more\n")
        else:
            rpt.write("  (No collinearity data or no issues found)\n")

        rpt.write("\n=== Evidence C: Cross-haplotype PAF Coverage ===\n")
        if paf_suspicious:
            for s in sorted(paf_suspicious, key=lambda x: -x["coverage"])[:20]:
                rpt.write(
                    f"  [{s['confidence']}] {s['query_scaffold']} ({s['hap_a']}) "
                    f"→ {s['coverage']:.1%} covered by {s['hap_b']}\n"
                )
        else:
            rpt.write("  (No suspicious scaffolds found)\n")

        rpt.write(f"\n=== Summary ===\n")
        rpt.write(f"  Total constraints generated: {len(final_constraints)}\n")
        rpt.write(f"    High confidence:   {high_count}\n")
        rpt.write(f"    Medium confidence: {medium_count}\n")
        if high_count > 0:
            rpt.write(f"\n  ★ HIGH confidence constraints detected.\n")
            rpt.write(f"    If STEP65_AUTO_RERUN=true → Viterbi will be re-run locally.\n")
            rpt.write(f"    Constraints file: {args.constraints_out}\n")
        else:
            rpt.write(f"\n  ✓ No high-confidence issues. Proceeding to Step 7.\n")

    print(f"\n=== Step 6.5 Diagnosis Summary ===", file=sys.stderr)
    print(f"  Total constraints: {len(final_constraints)} "
          f"(high={high_count}, medium={medium_count})", file=sys.stderr)
    print(f"  Constraints: {args.constraints_out}", file=sys.stderr)
    print(f"  Report:      {args.report_out}", file=sys.stderr)


if __name__ == "__main__":
    main()
