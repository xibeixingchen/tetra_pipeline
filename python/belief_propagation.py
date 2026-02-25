#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
belief_propagation.py  (TetraPhase v4 — Step 4.5)
GFA-graph-based belief propagation to refine unitig haplotype posteriors.

核心思想
────────
EM 软分类 (Step 4) 的输出是每个 unitig 独立的后验概率。
但 GFA 的边 (L lines) 告诉我们：相邻的 unitig 更可能属于同一单倍型。
Belief Propagation 利用这种空间平滑信息，让高置信锚点 "感染" 邻居，
消除孤立的低置信分配错误。

算法
────
1. 从 gfa_edges.tsv 构建无向邻接图（按 overlap 长度加权）
2. 检测气泡结构：找到 A→B→D 和 A→C→D 形式的分叉再汇合
   - 气泡内的 B 和 C 互为竞争关系，不互相"感染"，需要反向消息
3. 识别锚点 (anchor): max(posterior) > ANCHOR_THRESHOLD 的节点不更新
4. 迭代消息传递:
     new_post[u] ∝ post[u] × (1 + α × Σ_v w(u,v) × msg(v))
     msg(v→u): 如果 (u,v) 是气泡内竞争对，发反向消息（负相关）
               否则发正向消息（同类支持）
5. 收敛判断: max(|new_post - post|) < tol

输入
────
  --classification   Step 4 输出的 TSV (含 H1_post..H4_post 列)
  --edges            parse_gfa.py 输出的 gfa_edges.tsv

输出
────
  refined_classification.tsv: 格式与输入相同，但后验概率已经过 BP 更新
  (原始后验保留为 H1_prior..H4_prior 列，便于对比)
"""

import argparse
import math
import sys
from collections import defaultdict
from typing import Dict, FrozenSet, List, Optional, Set, Tuple


# ─────────────────────────────────────────────────────────────────────────────
# Data loading
# ─────────────────────────────────────────────────────────────────────────────

class UnitiqRecord:
    __slots__ = (
        'name', 'length', 'bin', 'counts', 'scores',
        'prior',    # original posterior from EM (before BP)
        'post',     # current posterior (updated by BP)
        'n_copies', 'confidence', 'extra_cols',
    )
    def __init__(self):
        self.name = ''; self.length = 0; self.bin = ''
        self.counts: List[int]   = [0, 0, 0, 0]
        self.scores: List[float] = [0.0, 0.0, 0.0, 0.0]
        self.prior:  List[float] = [0.25, 0.25, 0.25, 0.25]
        self.post:   List[float] = [0.25, 0.25, 0.25, 0.25]
        self.n_copies   = 0
        self.confidence = 0.0
        self.extra_cols: List[str] = []


def load_classification(filepath: str) -> Tuple[List[UnitiqRecord], List[str]]:
    """
    Load the TSV produced by classify_unitigs_tetra.py (v4 format).
    Returns (records, header_comment_lines).
    """
    records: List[UnitiqRecord] = []
    header_comments: List[str] = []
    has_post_cols = False

    with open(filepath) as f:
        for line in f:
            if line.startswith('#'):
                header_comments.append(line)
                if 'H1_post' in line:
                    has_post_cols = True
                continue
            if not line.strip():
                continue

            p = line.rstrip('\n').split('\t')
            if len(p) < 11:
                continue   # skip malformed rows

            r = UnitiqRecord()
            r.name   = p[0]
            r.length = int(p[1])
            r.bin    = p[2]
            r.counts = [int(p[3]), int(p[4]), int(p[5]), int(p[6])]
            r.scores = [float(p[7]), float(p[8]), float(p[9]), float(p[10])]

            if has_post_cols and len(p) >= 15:
                # v4 format: cols 11-14 = posterior
                r.prior = [float(p[11]), float(p[12]), float(p[13]), float(p[14])]
                r.post  = list(r.prior)   # start BP from EM posterior
                r.n_copies   = int(p[15])   if len(p) > 15 else 0
                r.confidence = float(p[16]) if len(p) > 16 else 0.0
            else:
                # v3 format: no posterior columns; initialise from scores
                total = sum(r.scores)
                if total > 0:
                    post = [s / total for s in r.scores]
                else:
                    post = [0.25] * 4
                r.prior = list(post)
                r.post  = list(post)

            records.append(r)

    if not has_post_cols:
        print("  Warning: no H1_post columns found — initialising posteriors "
              "from k-mer scores. Run Step 4 with --gfa-nodes for full EM output.",
              file=sys.stderr)

    return records, header_comments


def load_edges(filepath: str) -> List[Tuple[str, str, str, str, int]]:
    """
    Load gfa_edges.tsv.
    Returns list of (from_node, from_orient, to_node, to_orient, overlap_len).
    """
    edges = []
    with open(filepath) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 5:
                continue
            try:
                edges.append((p[0], p[1], p[2], p[3], int(p[4])))
            except ValueError:
                pass
    return edges


# ─────────────────────────────────────────────────────────────────────────────
# Graph construction
# ─────────────────────────────────────────────────────────────────────────────

def build_adjacency(
    records: List[UnitiqRecord],
    edges: List[Tuple[str, str, str, str, int]],
    min_overlap: int = 0,
) -> Tuple[Dict[int, List[Tuple[int, float]]], Dict[str, int]]:
    """
    Build weighted undirected adjacency list (indices into records list).
    Weight = overlap_len (or 1.0 if overlap = 0, meaning weight equally).
    Edges with overlap < min_overlap are ignored.

    Returns:
        adj       {node_idx: [(nbr_idx, weight), ...]}
        name2idx  {name: idx}
    """
    name2idx: Dict[str, int] = {r.name: i for i, r in enumerate(records)}
    adj: Dict[int, List[Tuple[int, float]]] = defaultdict(list)

    for from_n, _, to_n, _, overlap in edges:
        if overlap < min_overlap:
            continue
        u = name2idx.get(from_n)
        v = name2idx.get(to_n)
        if u is None or v is None or u == v:
            continue
        w = float(overlap) if overlap > 0 else 1.0
        adj[u].append((v, w))
        adj[v].append((u, w))   # undirected

    return dict(adj), name2idx


# ─────────────────────────────────────────────────────────────────────────────
# Bubble detection
# ─────────────────────────────────────────────────────────────────────────────

def detect_simple_bubbles(
    edges: List[Tuple[str, str, str, str, int]],
    name2idx: Dict[str, int],
) -> Set[FrozenSet[int]]:
    """
    Detect simple (2-path) bubble pairs in the directed GFA graph.

    A simple bubble:  p → u1 → s   AND  p → u2 → s
    u1 and u2 are competing paths between the same p and s.

    Returns a set of frozensets {u1_idx, u2_idx} — pairs of nodes that are
    in mutual competition and should NOT reinforce each other during BP.
    """
    # Build directed successor / predecessor maps (by node name → index)
    succ: Dict[int, Set[int]] = defaultdict(set)   # forward edges
    pred: Dict[int, Set[int]] = defaultdict(set)   # backward edges

    for from_n, _, to_n, _, _ in edges:
        u = name2idx.get(from_n)
        v = name2idx.get(to_n)
        if u is None or v is None or u == v:
            continue
        succ[u].add(v)
        pred[v].add(u)

    bubble_pairs: Set[FrozenSet[int]] = set()

    # For each node s (potential bubble outlet):
    # if s has ≥2 predecessors that share at least one common predecessor
    for s, preds_s in pred.items():
        preds_list = list(preds_s)
        for i in range(len(preds_list)):
            for j in range(i + 1, len(preds_list)):
                u1, u2 = preds_list[i], preds_list[j]
                # They form a bubble if they share any common predecessor p
                preds_u1 = pred.get(u1, set())
                preds_u2 = pred.get(u2, set())
                if preds_u1 & preds_u2:
                    bubble_pairs.add(frozenset([u1, u2]))

    return bubble_pairs


# ─────────────────────────────────────────────────────────────────────────────
# Belief Propagation
# ─────────────────────────────────────────────────────────────────────────────



# ─────────────────────────────────────────────────────────────────────────────
# v4.1: Transcriptome anchor loading and injection
# ─────────────────────────────────────────────────────────────────────────────

HAP_INDEX = {"H1": 0, "H2": 1, "H3": 2, "H4": 3}


def load_transcriptome_anchors(filepath: str) -> Dict[str, dict]:
    """
    Load transcriptome_anchors.tsv produced by extract_anchor_genes.py.
    Returns {unitig_name: {gene_id, anchor_hap, identity, coverage, confidence}}
    """
    anchors: Dict[str, dict] = {}
    if not filepath:
        return anchors
    try:
        with open(filepath) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                unitig = p[0]
                try:
                    rec = {
                        "gene_id":    p[1],
                        "anchor_hap": p[2],
                        "identity":   float(p[3]),
                        "coverage":   float(p[4]),
                        "confidence": p[5],
                    }
                except (ValueError, IndexError):
                    continue
                # Keep best-identity anchor per unitig
                if unitig not in anchors or rec["identity"] > anchors[unitig]["identity"]:
                    anchors[unitig] = rec
    except FileNotFoundError:
        print(f"  Warning: anchors file not found: {filepath}", file=sys.stderr)
    return anchors


def inject_transcriptome_anchors(
    records: List[UnitiqRecord],
    anchors: Dict[str, dict],
    boost: float = 0.30,
    verbose: bool = False,
) -> Set[int]:
    """
    Inject transcriptome anchors into BP records before message passing.

    high confidence + known hap  → force posterior toward specific haplotype
    high confidence + ambiguous  → add to locked set (EM-style anchor)
    medium confidence            → emission boost (do not lock)

    Returns set of indices that were locked (added to anchors_locked set).
    """
    name2idx: Dict[str, int] = {r.name: i for i, r in enumerate(records)}
    locked: Set[int] = set()

    n_high_forced = n_high_ambig = n_medium = 0

    for unitig, anc in anchors.items():
        idx = name2idx.get(unitig)
        if idx is None:
            continue

        r = records[idx]
        conf = anc["confidence"]
        hap  = anc["anchor_hap"]

        if conf == "high":
            if hap in HAP_INDEX:
                # Force posterior strongly toward the known haplotype
                h = HAP_INDEX[hap]
                new_post = [0.01, 0.01, 0.01, 0.01]
                new_post[h] = 0.97
                r.post  = new_post
                r.prior = list(new_post)
                locked.add(idx)
                n_high_forced += 1
            else:
                # Ambiguous high-confidence: lock (don't update) but keep existing posterior
                locked.add(idx)
                n_high_ambig += 1

        elif conf == "medium":
            # Boost: multiply all posteriors by (1 + boost * score_direction)
            # We boost the current max-posterior haplotype direction
            max_h = r.post.index(max(r.post))
            new_post = [
                r.post[h] * (1.0 + boost if h == max_h else 1.0)
                for h in range(4)
            ]
            total = sum(new_post)
            r.post  = [p / total for p in new_post]
            r.prior = list(r.post)
            n_medium += 1

    if verbose:
        print(f"  Transcriptome anchors injected:", file=sys.stderr)
        print(f"    High (hap forced): {n_high_forced}", file=sys.stderr)
        print(f"    High (ambiguous):  {n_high_ambig}", file=sys.stderr)
        print(f"    Medium (boost):    {n_medium}", file=sys.stderr)
        print(f"    Total locked:      {len(locked)}", file=sys.stderr)

    return locked

def run_belief_propagation(
    records: List[UnitiqRecord],
    adj: Dict[int, List[Tuple[int, float]]],
    bubble_pairs: Set[FrozenSet[int]],
    n_iter: int = 10,
    alpha: float = 0.3,
    anchor_thresh: float = 0.90,
    tol: float = 1e-5,
    verbose: bool = False,
    extra_locked: Optional[Set[int]] = None,
) -> int:
    """
    Iterative belief propagation on the GFA graph.

    Updates records[i].post in-place.
    Returns the number of iterations actually performed.

    Parameters
    ----------
    alpha          : message weight (0 = ignore neighbours, 1 = fully trust them)
    anchor_thresh  : nodes with max(posterior) >= this value are locked (not updated)
    bubble_pairs   : competing node pairs → apply anti-reinforcement messages
    """
    n = len(records)

    # Pre-compute anchor mask (EM threshold + transcriptome extra_locked)
    anchors = [max(r.post) >= anchor_thresh for r in records]
    if extra_locked:
        for idx in extra_locked:
            if 0 <= idx < len(records):
                anchors[idx] = True
    n_anchors = sum(anchors)

    if verbose:
        print(f"  BP: {n} nodes, {n_anchors} anchors locked, "
              f"{len(bubble_pairs)} bubble pairs, "
              f"alpha={alpha}, max_iter={n_iter}", file=sys.stderr)

    # Pre-build bubble lookup: node → set of its bubble competitors
    bubble_competitors: Dict[int, Set[int]] = defaultdict(set)
    for pair in bubble_pairs:
        pair_list = list(pair)
        if len(pair_list) == 2:
            bubble_competitors[pair_list[0]].add(pair_list[1])
            bubble_competitors[pair_list[1]].add(pair_list[0])

    actual_iters = 0

    for iteration in range(n_iter):
        max_delta = 0.0
        new_posts = [list(r.post) for r in records]

        for u_idx in range(n):
            if anchors[u_idx]:
                continue
            neighbors = adj.get(u_idx, [])
            if not neighbors:
                continue

            # Aggregate messages from neighbours
            msg = [0.0, 0.0, 0.0, 0.0]
            total_weight = 0.0

            for v_idx, w in neighbors:
                v_post = records[v_idx].post
                sign   = -1.0 if v_idx in bubble_competitors[u_idx] else 1.0
                for h in range(4):
                    msg[h] += sign * w * v_post[h]
                total_weight += w

            if total_weight > 0:
                msg = [m / total_weight for m in msg]

            # Update: self-evidence × (1 + α × aggregated message)
            old_post = records[u_idx].post
            updated  = [max(old_post[h] * (1.0 + alpha * msg[h]), 1e-9)
                        for h in range(4)]
            s = sum(updated)
            updated = [u / s for u in updated]

            new_posts[u_idx] = updated
            # Track convergence
            delta = max(abs(updated[h] - old_post[h]) for h in range(4))
            if delta > max_delta:
                max_delta = delta

        # Apply updates
        for i, r in enumerate(records):
            if not anchors[i]:
                r.post = new_posts[i]

        actual_iters += 1

        if verbose:
            print(f"    iter {iteration+1}: max_delta={max_delta:.6f}", file=sys.stderr)

        if max_delta < tol:
            if verbose:
                print(f"  Converged after {actual_iters} iterations.", file=sys.stderr)
            break

    # Update confidence and bin labels after BP
    for r in records:
        sp = sorted(r.post, reverse=True)
        r.confidence = sp[0] - sp[1]

    return actual_iters


# ─────────────────────────────────────────────────────────────────────────────
# Posterior → bin label (same logic as classify_unitigs_tetra.py)
# ─────────────────────────────────────────────────────────────────────────────

def post_to_bin(post: List[float], min_p: float = 0.15) -> str:
    active = [i for i, p in enumerate(post) if p >= min_p]
    if not active:
        active = [post.index(max(post))]
    if len(active) == 1:   return f"H{active[0]+1}"
    if len(active) == 2:   return f"shared_H{active[0]+1}_H{active[1]+1}"
    if len(active) == 3:
        return f"shared_H{active[0]+1}_H{active[1]+1}_H{active[2]+1}"
    return "shared_all"


# ─────────────────────────────────────────────────────────────────────────────
# Output
# ─────────────────────────────────────────────────────────────────────────────

def write_output(
    records: List[UnitiqRecord],
    header_comments: List[str],
    filepath: str,
    min_post: float,
) -> None:
    with open(filepath, 'w') as f:
        for c in header_comments:
            f.write(c)
        f.write("# belief_propagation.py applied\n")
        f.write(
            "#name\tlength\tbin\t"
            "H1_count\tH2_count\tH3_count\tH4_count\t"
            "H1_score\tH2_score\tH3_score\tH4_score\t"
            "H1_post\tH2_post\tH3_post\tH4_post\t"
            "n_copies\tem_confidence\t"
            "H1_prior\tH2_prior\tH3_prior\tH4_prior\n"   # original EM posteriors
        )
        for r in records:
            new_bin = post_to_bin(r.post, min_post)
            f.write(
                f"{r.name}\t{r.length}\t{new_bin}\t"
                f"{r.counts[0]}\t{r.counts[1]}\t{r.counts[2]}\t{r.counts[3]}\t"
                f"{r.scores[0]:.2f}\t{r.scores[1]:.2f}\t"
                f"{r.scores[2]:.2f}\t{r.scores[3]:.2f}\t"
                f"{r.post[0]:.4f}\t{r.post[1]:.4f}\t"
                f"{r.post[2]:.4f}\t{r.post[3]:.4f}\t"
                f"{r.n_copies}\t{r.confidence:.4f}\t"
                f"{r.prior[0]:.4f}\t{r.prior[1]:.4f}\t"
                f"{r.prior[2]:.4f}\t{r.prior[3]:.4f}\n"
            )


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Belief propagation on GFA graph to refine haplotype posteriors",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--classification", required=True,
                        help="TSV from classify_unitigs_tetra.py (v4 format with posteriors)")
    parser.add_argument("--edges", required=True,
                        help="gfa_edges.tsv from parse_gfa.py")
    parser.add_argument("--output", required=True,
                        help="Output: refined classification TSV")
    # BP hyperparameters
    parser.add_argument("--iterations",     type=int,   default=10,
                        help="Maximum BP iterations")
    parser.add_argument("--alpha",          type=float, default=0.30,
                        help="Message weight (0=no neighbours, 1=fully trust neighbours)")
    parser.add_argument("--anchor-thresh",  type=float, default=0.90,
                        help="max(posterior) >= this → node locked as anchor")
    parser.add_argument("--anchors",         default=None,
                        help="transcriptome_anchors.tsv from extract_anchor_genes.py (v4.1)")
    parser.add_argument("--anchor-boost",   type=float, default=0.30,
                        help="Emission boost coefficient for medium-confidence transcriptome anchors")
    parser.add_argument("--min-overlap",    type=int,   default=0,
                        help="Minimum edge overlap length (bp) to include in graph")
    parser.add_argument("--min-post",       type=float, default=0.15,
                        help="Posterior floor for bin label assignment")
    parser.add_argument("--tol",            type=float, default=1e-5,
                        help="Convergence tolerance (max posterior change per iter)")
    parser.add_argument("-v", "--verbose",  action="store_true")
    args = parser.parse_args()

    # ── Load data ─────────────────────────────────────────────────────────────
    if args.verbose:
        print(f"Loading classification from {args.classification}...", file=sys.stderr)
    records, header_comments = load_classification(args.classification)
    print(f"  {len(records):,} unitigs loaded", file=sys.stderr)

    if args.verbose:
        print(f"Loading GFA edges from {args.edges}...", file=sys.stderr)
    edges = load_edges(args.edges)
    print(f"  {len(edges):,} edges loaded", file=sys.stderr)

    # ── Build graph ───────────────────────────────────────────────────────────
    if args.verbose:
        print("Building adjacency graph...", file=sys.stderr)
    adj, name2idx = build_adjacency(records, edges, min_overlap=args.min_overlap)
    connected = sum(1 for i in range(len(records)) if i in adj and adj[i])
    print(f"  {connected:,} nodes with at least one edge", file=sys.stderr)

    # ── Detect bubbles ────────────────────────────────────────────────────────
    if args.verbose:
        print("Detecting bubble structures...", file=sys.stderr)
    bubble_pairs = detect_simple_bubbles(edges, name2idx)
    print(f"  {len(bubble_pairs):,} competing bubble pairs detected", file=sys.stderr)

    # ── v4.1: Load and inject transcriptome anchors ───────────────────────────
    extra_locked: Set[int] = set()
    if getattr(args, 'anchors', None):
        if args.verbose:
            print(f"Loading transcriptome anchors from {args.anchors}...", file=sys.stderr)
        t_anchors = load_transcriptome_anchors(args.anchors)
        print(f"  {len(t_anchors):,} transcriptome anchors loaded", file=sys.stderr)
        extra_locked = inject_transcriptome_anchors(
            records, t_anchors,
            boost=getattr(args, 'anchor_boost', 0.30),
            verbose=args.verbose,
        )
    else:
        print("  --anchors not provided → no transcriptome anchor injection", file=sys.stderr)

    # ── Run Belief Propagation ────────────────────────────────────────────────
    print("Running belief propagation...", file=sys.stderr)
    n_iters = run_belief_propagation(
        records, adj, bubble_pairs,
        n_iter=args.iterations,
        alpha=args.alpha,
        anchor_thresh=args.anchor_thresh,
        tol=args.tol,
        verbose=args.verbose,
        extra_locked=extra_locked,
    )
    print(f"  BP completed in {n_iters} iteration(s).", file=sys.stderr)

    # ── Statistics: before vs after ───────────────────────────────────────────
    n_changed = 0
    conf_before = conf_after = 0.0
    for r in records:
        sp_prior = sorted(r.prior, reverse=True)
        sp_post  = sorted(r.post,  reverse=True)
        if post_to_bin(r.prior, args.min_post) != post_to_bin(r.post, args.min_post):
            n_changed += 1
        conf_before += sp_prior[0] - sp_prior[1]
        conf_after  += sp_post[0]  - sp_post[1]
    n = len(records)
    print(f"\n=== Belief Propagation Summary ===", file=sys.stderr)
    print(f"  Bin label changed:  {n_changed} / {n} "
          f"({100.*n_changed/n:.1f}%)", file=sys.stderr)
    print(f"  Mean confidence before BP: {conf_before/n:.4f}", file=sys.stderr)
    print(f"  Mean confidence after  BP: {conf_after /n:.4f}", file=sys.stderr)

    # ── Bin distribution after BP ─────────────────────────────────────────────
    bin_c: defaultdict = defaultdict(int)
    for r in records:
        bin_c[post_to_bin(r.post, args.min_post)] += 1

    print("\n  Bin distribution after BP:", file=sys.stderr)
    for b in sorted(bin_c, key=lambda x: -bin_c[x]):
        pct = 100. * bin_c[b] / n
        print(f"    {b:<27} {bin_c[b]:>7}  ({pct:.1f}%)", file=sys.stderr)

    # ── Write output ──────────────────────────────────────────────────────────
    write_output(records, header_comments, args.output, args.min_post)
    print(f"\n  Refined posteriors → {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
