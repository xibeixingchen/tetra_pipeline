#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
viterbi_threading.py  (TetraPhase v4.1 — Step 4.6)
四轮迭代 Viterbi 路径线程化：在 GFA 拓扑有向图上为四条单倍型寻找全局最优连续路径。

设计原则
────────
Step 4.5 BP 输出的是每个 unitig 独立的后验概率（scattered posteriors）。
Viterbi 将这些散点概率组织成"四条染色体臂"级别的连续路径，保证
每条单倍型从染色体头到尾物理连贯，消除散点跳变。

算法
────
1. 用 PAF 文件将 unitig 分配到染色体，并获取 T2T 坐标
2. 对每条染色体独立运行（多进程）：
   a. GFA 有向图拓扑排序（T2T 坐标打断 tie）
   b. 构建转移概率矩阵（GFA overlap 权重 × 单倍型延续/切换概率）
   c. 四轮迭代 Viterbi：
      Round 1 → H1:  全量 emission，找最优路径
      Round 2 → H2:  H1 已使用的 haplotig 节点 emission 置 LOG_ZERO
      Round 3 → H3:  H1+H2 已使用 haplotig 节点置零
      Round 4 → H4:  同上
   d. 特殊节点处理：
      n_copies=4 (tetraplotig) → 自动写入全部 4 路，不参与轮次竞争
      n_copies=2 (diplotig)    → 最多分配 2 路
      viterbi_constraints.tsv → FORCE_Hx / EXCLUDE_Hx 约束
3. 合并所有染色体结果 → viterbi_paths.tsv

输入
────
  --classification  bp_classification.tsv (Step 4.5 BP 输出，含 posterior)
  --edges           gfa_edges.tsv (parse_gfa.py 输出)
  --paf             unitigs_vs_t2t.paf (minimap2 asm5 对参考基因组比对)
  --constraints     viterbi_constraints.tsv (可选，Step 6.5 反馈约束)
  --output          viterbi_paths.tsv

输出格式
────────
  #unitig_id  assigned_haps  n_copies  confidence  chr_id  t2t_start  switch_flag
"""

import argparse
import math
import sys
from collections import defaultdict
from multiprocessing import Pool
from typing import Dict, FrozenSet, List, Optional, Set, Tuple

LOG_ZERO = -1e18
HAPLOTYPES = ["H1", "H2", "H3", "H4"]
HAP_INDEX  = {h: i for i, h in enumerate(HAPLOTYPES)}


# ─────────────────────────────────────────────────────────────────────────────
# Data loading
# ─────────────────────────────────────────────────────────────────────────────

def load_bp_classification(filepath: str) -> Dict[str, dict]:
    """
    Load bp_classification.tsv (from belief_propagation.py Step 4.5).
    Returns {unitig_name: {post: [p1..p4], n_copies: int, bin: str}}
    """
    data: Dict[str, dict] = {}
    has_post = False

    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                if "H1_post" in line:
                    has_post = True
                continue
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 11:
                continue

            name = p[0]
            try:
                length   = int(p[1])
                bin_label = p[2]
                if has_post and len(p) >= 15:
                    post     = [float(p[11]), float(p[12]), float(p[13]), float(p[14])]
                    n_copies = int(p[15]) if len(p) > 15 else 1
                else:
                    scores   = [float(p[7]), float(p[8]), float(p[9]), float(p[10])]
                    total    = sum(scores)
                    post     = [s / total for s in scores] if total > 0 else [0.25] * 4
                    n_copies = 1
            except (ValueError, IndexError):
                continue

            data[name] = {"post": post, "n_copies": n_copies, "bin": bin_label,
                          "length": length}
    return data


def load_edges(filepath: str) -> List[Tuple[str, str, str, str, int]]:
    """Load gfa_edges.tsv → list of (from, from_orient, to, to_orient, overlap)"""
    edges = []
    with open(filepath) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            try:
                edges.append((p[0], p[1], p[2], p[3], int(p[4])))
            except ValueError:
                pass
    return edges


def load_paf(filepath: str) -> Dict[str, dict]:
    """
    Best-hit PAF alignment per unitig.
    Returns {unitig: {chr: str, t2t_start: int, t2t_end: int, matches: int}}
    """
    aln: Dict[str, dict] = {}
    with open(filepath) as f:
        for line in f:
            p = line.split("\t")
            if len(p) < 12:
                continue
            qname   = p[0]
            matches = int(p[9])
            if qname not in aln or matches > aln[qname]["matches"]:
                aln[qname] = {
                    "chr":       p[5],
                    "t2t_start": int(p[7]),
                    "t2t_end":   int(p[8]),
                    "matches":   matches,
                }
    return aln


def load_constraints(filepath: str) -> Dict[str, List[dict]]:
    """
    Load viterbi_constraints.tsv.
    Returns {unitig_name: [{constraint_type, hap_value, confidence, reason}]}

    Constraint types:
      forced_hap   → set emission[hap] = 1.0 (all others = 0)
      exclude_hap  → set emission[hap] = LOG_ZERO
    """
    constraints: Dict[str, List[dict]] = defaultdict(list)
    if not filepath:
        return dict(constraints)
    try:
        with open(filepath) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                unitig  = p[0]
                c_type  = p[1]   # forced_hap / exclude_hap
                hap_val = p[2]   # H1/H2/H3/H4
                conf    = p[3] if len(p) > 3 else "high"
                reason  = p[4] if len(p) > 4 else ""
                if hap_val in HAP_INDEX and c_type in ("forced_hap", "exclude_hap"):
                    constraints[unitig].append({
                        "type":       c_type,
                        "hap":        hap_val,
                        "confidence": conf,
                        "reason":     reason,
                    })
    except FileNotFoundError:
        print(f"  Warning: constraints file not found: {filepath}", file=sys.stderr)
    return dict(constraints)


# ─────────────────────────────────────────────────────────────────────────────
# Transition matrix
# ─────────────────────────────────────────────────────────────────────────────

def build_log_transition(
    overlap_len: int,
    max_overlap: int,
    p_stay: float = 0.97,
    p_switch: float = 0.01,
    is_bubble_pair: bool = False,
) -> List[List[float]]:
    """
    Build 4×4 log transition matrix for a single GFA edge.

    w = 0.5 + 0.5 * (overlap / max_overlap)  → [0.5, 1.0]
    log_trans[h][h] = log(p_stay * w)
    log_trans[h][j] = log(p_switch * w)  for j != h
    bubble pair: diagonal = LOG_ZERO (same haplotype cannot traverse bubble)
    """
    w = 0.5 + 0.5 * (overlap_len / max_overlap) if max_overlap > 0 else 1.0
    matrix = [[LOG_ZERO] * 4 for _ in range(4)]
    for h in range(4):
        for j in range(4):
            if h == j:
                if is_bubble_pair:
                    matrix[h][j] = LOG_ZERO
                else:
                    matrix[h][j] = math.log(max(p_stay * w, 1e-30))
            else:
                matrix[h][j] = math.log(max(p_switch * w, 1e-30))
    return matrix


# ─────────────────────────────────────────────────────────────────────────────
# Bubble detection (reuse logic from belief_propagation.py)
# ─────────────────────────────────────────────────────────────────────────────

def detect_bubble_pairs(
    edges: List[Tuple[str, str, str, str, int]],
    node_set: Set[str],
) -> Set[FrozenSet[str]]:
    """
    Detect simple bubble pairs within a chromosome's node set.
    Returns set of frozensets {u1_name, u2_name} that are competing paths.
    """
    succ: Dict[str, Set[str]] = defaultdict(set)
    pred: Dict[str, Set[str]] = defaultdict(set)

    for fn, _, tn, _, _ in edges:
        if fn in node_set and tn in node_set:
            succ[fn].add(tn)
            pred[tn].add(fn)

    pairs: Set[FrozenSet[str]] = set()
    for s, preds_s in pred.items():
        preds_list = list(preds_s)
        for i in range(len(preds_list)):
            for j in range(i + 1, len(preds_list)):
                u1, u2 = preds_list[i], preds_list[j]
                if pred.get(u1, set()) & pred.get(u2, set()):
                    pairs.add(frozenset([u1, u2]))
    return pairs


# ─────────────────────────────────────────────────────────────────────────────
# Topological sort
# ─────────────────────────────────────────────────────────────────────────────

def topological_sort(
    nodes: List[str],
    edges: List[Tuple[str, str, str, str, int]],
    t2t_coords: Dict[str, int],
) -> List[str]:
    """
    Kahn's algorithm topological sort on a directed subgraph.
    T2T start coordinate is used to break ties (earlier on chromosome → earlier).
    Unmapped nodes are sorted by name and appended after mapped nodes.
    """
    node_set = set(nodes)
    in_degree: Dict[str, int] = {n: 0 for n in nodes}
    successors: Dict[str, List[str]] = defaultdict(list)

    for fn, _, tn, _, _ in edges:
        if fn in node_set and tn in node_set and fn != tn:
            successors[fn].append(tn)
            in_degree[tn] = in_degree.get(tn, 0) + 1

    # Seeds: nodes with in_degree 0, sorted by T2T coordinate
    queue = sorted(
        [n for n in nodes if in_degree[n] == 0],
        key=lambda n: t2t_coords.get(n, 999_999_999)
    )

    ordered: List[str] = []
    while queue:
        u = queue.pop(0)
        ordered.append(u)
        next_nodes = sorted(successors[u], key=lambda n: t2t_coords.get(n, 999_999_999))
        for v in next_nodes:
            in_degree[v] -= 1
            if in_degree[v] == 0:
                queue.append(v)
                # Re-sort to maintain T2T order
                queue.sort(key=lambda n: t2t_coords.get(n, 999_999_999))

    # Handle cycles: append remaining nodes sorted by T2T coordinate
    remaining = [n for n in nodes if n not in set(ordered)]
    remaining.sort(key=lambda n: t2t_coords.get(n, 999_999_999))
    ordered.extend(remaining)

    return ordered


# ─────────────────────────────────────────────────────────────────────────────
# Viterbi DP (single round for one haplotype)
# ─────────────────────────────────────────────────────────────────────────────

def viterbi_dp(
    topo_order: List[str],
    classif: Dict[str, dict],
    edges: List[Tuple[str, str, str, str, int]],
    hap_idx: int,
    used_haplotigs: Set[str],
    constraints: Dict[str, List[dict]],
    p_stay: float,
    p_switch: float,
) -> List[str]:
    """
    Single-round Viterbi DP for haplotype hap_idx.

    Returns the ordered list of unitigs on this haplotype's path.

    Emission for each node:
      - tetraplotig (n_copies=4): always use posterior[hap_idx]
      - used haplotig: LOG_ZERO (already claimed by previous round)
      - forced_hap constraint: 1.0 for the forced hap, 0 for others
      - exclude_hap constraint: 0 for excluded hap

    Transition: only "stay on this haplotype" matters here, since we're
    computing the best path FOR hap_idx specifically.  We use a simplified
    per-edge log weight (overlap-weighted).
    """
    if not topo_order:
        return []

    node_set  = set(topo_order)
    hap_name  = HAPLOTYPES[hap_idx]

    # Build edge lookup: predecessors for each node
    pred_edges: Dict[str, List[Tuple[str, int]]] = defaultdict(list)
    for fn, _, tn, _, ov in edges:
        if fn in node_set and tn in node_set:
            pred_edges[tn].append((fn, ov))

    max_overlap = max((ov for _, _, _, _, ov in edges if ov > 0), default=1)

    # Compute log-emission for each node for this haplotype
    log_emit: Dict[str, float] = {}
    for name in topo_order:
        rec = classif.get(name)
        if rec is None:
            log_emit[name] = LOG_ZERO
            continue

        n_copies = rec["n_copies"]
        post     = rec["post"]

        # Apply constraints
        constrs = constraints.get(name, [])
        forced_hap = None
        excluded_haps: Set[str] = set()
        for c in constrs:
            if c["type"] == "forced_hap":
                forced_hap = c["hap"]
            elif c["type"] == "exclude_hap":
                excluded_haps.add(c["hap"])

        if forced_hap is not None:
            # Only this hap gets emission 1.0
            emit_val = 1.0 if forced_hap == hap_name else 0.0
        elif hap_name in excluded_haps:
            emit_val = 0.0
        elif name in used_haplotigs and n_copies == 1:
            # Haplotig already claimed by an earlier round
            emit_val = 0.0
        elif n_copies == 4:
            # Tetraplotig: always contributes to all rounds
            emit_val = post[hap_idx]
        else:
            emit_val = post[hap_idx]

        log_emit[name] = math.log(max(emit_val, 1e-30))

    # DP: dp[node] = (max_log_score, predecessor_node_or_None)
    dp: Dict[str, Tuple[float, Optional[str]]] = {}
    for name in topo_order:
        preds = pred_edges.get(name, [])
        base_score = log_emit[name]

        if not preds:
            # No predecessors → starting node
            dp[name] = (base_score, None)
        else:
            best_score = LOG_ZERO
            best_pred  = None
            for pred_name, overlap_len in preds:
                if pred_name not in dp:
                    continue
                pred_score = dp[pred_name][0]
                # Transition: log(p_stay * w) where w depends on overlap
                w = 0.5 + 0.5 * (overlap_len / max_overlap)
                trans_log = math.log(max(p_stay * w, 1e-30))
                combined = pred_score + trans_log + base_score
                if combined > best_score:
                    best_score = combined
                    best_pred  = pred_name

            if best_score <= LOG_ZERO:
                # No reachable predecessor → treat as chain start
                dp[name] = (base_score, None)
            else:
                dp[name] = (best_score, best_pred)

    # Find best terminal node
    best_end   = max(topo_order, key=lambda n: dp.get(n, (LOG_ZERO, None))[0])
    best_score = dp.get(best_end, (LOG_ZERO, None))[0]

    if best_score <= LOG_ZERO:
        return []

    # Traceback
    path: List[str] = []
    cur: Optional[str] = best_end
    while cur is not None:
        path.append(cur)
        cur = dp[cur][1]
    path.reverse()

    return path


# ─────────────────────────────────────────────────────────────────────────────
# Per-chromosome Viterbi (worker function for multiprocessing)
# ─────────────────────────────────────────────────────────────────────────────

def viterbi_one_chromosome(args_tuple) -> Tuple[str, Dict[str, List[str]]]:
    """
    Run 4-round iterative Viterbi for one chromosome.

    Returns (chr_id, {unitig_name: [assigned_haps]})
    """
    (chr_id, chr_nodes, chr_edges, classif,
     t2t_coords, constraints, p_stay, p_switch) = args_tuple

    if not chr_nodes:
        return chr_id, {}

    # Topological sort
    topo = topological_sort(chr_nodes, chr_edges, t2t_coords)

    # Pre-assign tetraplotig nodes (n_copies=4) to all 4 haplotypes
    assignments: Dict[str, List[str]] = defaultdict(list)
    used_haplotigs: Set[str] = set()

    for name in chr_nodes:
        rec = classif.get(name)
        if rec and rec["n_copies"] >= 4:
            assignments[name] = list(HAPLOTYPES)

    # 4-round iterative Viterbi for haplotigs / diplotigs
    copies_used: Dict[str, int] = defaultdict(int)   # track how many rounds claimed each node

    for round_idx, hap_name in enumerate(HAPLOTYPES):
        hap_idx = HAP_INDEX[hap_name]
        path = viterbi_dp(
            topo, classif, chr_edges,
            hap_idx=hap_idx,
            used_haplotigs=used_haplotigs,
            constraints=constraints,
            p_stay=p_stay,
            p_switch=p_switch,
        )

        for name in path:
            rec = classif.get(name)
            if rec is None:
                continue
            n_copies = rec["n_copies"]
            if n_copies >= 4:
                # Already assigned above
                continue
            if name in used_haplotigs:
                continue

            assignments[name].append(hap_name)
            copies_used[name] += 1

            # Mark as used if max copies reached
            max_rounds = min(n_copies, 4)
            if copies_used[name] >= max_rounds:
                used_haplotigs.add(name)

    return chr_id, dict(assignments)


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Viterbi path threading for tetraploid haplotype assembly (v4.1)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--classification", required=True,
                        help="bp_classification.tsv from Step 4.5")
    parser.add_argument("--edges",          required=True,
                        help="gfa_edges.tsv from parse_gfa.py")
    parser.add_argument("--paf",            required=True,
                        help="unitigs_vs_t2t.paf (minimap2 asm5 vs reference)")
    parser.add_argument("--output",         required=True,
                        help="Output: viterbi_paths.tsv")
    parser.add_argument("--constraints",    default=None,
                        help="viterbi_constraints.tsv from Step 6.5 (optional)")
    parser.add_argument("--p-stay",         type=float, default=0.97,
                        help="Same-haplotype transition probability")
    parser.add_argument("--p-switch",       type=float, default=0.01,
                        help="Haplotype switch probability per edge")
    parser.add_argument("--threads",        type=int,   default=8,
                        help="Number of parallel processes (per chromosome)")
    parser.add_argument("-v", "--verbose",  action="store_true")
    args = parser.parse_args()

    # Load data
    print("Loading classification...", file=sys.stderr)
    classif = load_bp_classification(args.classification)
    print(f"  {len(classif):,} unitigs", file=sys.stderr)

    print("Loading GFA edges...", file=sys.stderr)
    all_edges = load_edges(args.edges)
    print(f"  {len(all_edges):,} edges", file=sys.stderr)

    print("Loading PAF alignments...", file=sys.stderr)
    paf = load_paf(args.paf)
    print(f"  {len(paf):,} aligned unitigs", file=sys.stderr)

    print("Loading constraints...", file=sys.stderr)
    constraints = load_constraints(args.constraints)
    print(f"  {sum(len(v) for v in constraints.values()):,} constraint entries "
          f"on {len(constraints):,} unitigs", file=sys.stderr)

    # Group unitigs by chromosome
    chr_nodes: Dict[str, List[str]] = defaultdict(list)
    t2t_coords: Dict[str, int] = {}
    for name in classif:
        a = paf.get(name)
        if a:
            chr_nodes[a["chr"]].append(name)
            t2t_coords[name] = a["t2t_start"]
        else:
            # Unmapped: put in a pseudo-chromosome "unmapped"
            chr_nodes["unmapped"].append(name)

    print(f"\n  Chromosomes to process: {len(chr_nodes)}", file=sys.stderr)
    for c in sorted(chr_nodes):
        print(f"    {c}: {len(chr_nodes[c]):,} unitigs", file=sys.stderr)

    # Build per-chromosome edge lists
    all_node_names = set(classif.keys())
    chr_for_node: Dict[str, str] = {}
    for c, nodes in chr_nodes.items():
        for n in nodes:
            chr_for_node[n] = c

    chr_edges: Dict[str, List[Tuple[str, str, str, str, int]]] = defaultdict(list)
    for fn, fo, tn, to_, ov in all_edges:
        c1 = chr_for_node.get(fn)
        c2 = chr_for_node.get(tn)
        if c1 and c1 == c2:
            chr_edges[c1].append((fn, fo, tn, to_, ov))

    # Prepare worker tasks
    tasks = [
        (
            chr_id,
            chr_nodes[chr_id],
            chr_edges.get(chr_id, []),
            classif,
            {n: t2t_coords.get(n, 0) for n in chr_nodes[chr_id]},
            constraints,
            args.p_stay,
            args.p_switch,
        )
        for chr_id in sorted(chr_nodes.keys())
    ]

    # Run Viterbi (parallel per chromosome)
    print("\nRunning Viterbi path threading...", file=sys.stderr)
    all_assignments: Dict[str, List[str]] = {}

    if args.threads > 1 and len(tasks) > 1:
        with Pool(processes=min(args.threads, len(tasks))) as pool:
            for chr_id, asgn in pool.imap_unordered(viterbi_one_chromosome, tasks):
                all_assignments.update(asgn)
                n_assigned = sum(1 for v in asgn.values() if v)
                print(f"  {chr_id}: {n_assigned}/{len(chr_nodes[chr_id])} assigned",
                      file=sys.stderr)
    else:
        for task in tasks:
            chr_id, asgn = viterbi_one_chromosome(task)
            all_assignments.update(asgn)
            n_assigned = sum(1 for v in asgn.values() if v)
            print(f"  {chr_id}: {n_assigned}/{len(chr_nodes[chr_id])} assigned",
                  file=sys.stderr)

    # Handle unitigs not on any path (unmapped + no path found)
    unassigned = [n for n in classif if n not in all_assignments]
    for name in unassigned:
        rec = classif[name]
        if rec["n_copies"] >= 4:
            all_assignments[name] = list(HAPLOTYPES)
        else:
            # Assign to best-posterior haplotype
            best_h = HAPLOTYPES[rec["post"].index(max(rec["post"]))]
            all_assignments[name] = [best_h]

    # Write output
    with open(args.output, "w") as w:
        w.write("# TetraPhase v4.1 Viterbi paths (Step 4.6)\n")
        w.write(f"# p_stay={args.p_stay}  p_switch={args.p_switch}\n")
        w.write("#unitig_id\tassigned_haps\tn_copies\tconfidence\tchr_id\tt2t_start\n")
        for name in sorted(all_assignments.keys()):
            haps     = ",".join(sorted(set(all_assignments[name])))
            rec      = classif.get(name, {"n_copies": 1, "post": [0.25]*4})
            n_copies = rec["n_copies"]
            post     = rec["post"]
            # Confidence: mean posterior of assigned haplotypes
            assigned_idx = [HAP_INDEX[h] for h in all_assignments[name] if h in HAP_INDEX]
            conf = (sum(post[i] for i in assigned_idx) / len(assigned_idx)
                    if assigned_idx else 0.0)
            chr_id    = chr_for_node.get(name, "unmapped")
            t2t_start = t2t_coords.get(name, 0)
            w.write(f"{name}\t{haps}\t{n_copies}\t{conf:.4f}\t{chr_id}\t{t2t_start}\n")

    # Summary
    hap_counts: Dict[str, int] = defaultdict(int)
    for haps in all_assignments.values():
        for h in haps:
            hap_counts[h] += 1

    total = len(all_assignments)
    print(f"\n=== Viterbi Path Summary ===", file=sys.stderr)
    print(f"  Total unitigs assigned: {total:,}", file=sys.stderr)
    print(f"  Unassigned (fallback):  {len(unassigned):,}", file=sys.stderr)
    print(f"  Per-haplotype:", file=sys.stderr)
    for h in HAPLOTYPES:
        print(f"    {h}: {hap_counts[h]:,}", file=sys.stderr)
    print(f"  Output: {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
