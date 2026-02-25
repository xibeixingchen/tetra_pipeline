#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fusion_assign_t2t.py  (TetraPhase v4)
T2T-anchored haplotype assignment using posterior probabilities from Step 4.5 (BP).

v4 vs v3:
  - Reads H1_post…H4_post columns (from belief_propagation.py output).
    Falls back to k-mer scores if posterior columns are absent (v3 compat).
  - n_copies column from EM drives the copy-number assignment directly,
    eliminating the need for the separate dosage file lookup at assignment time.
    Dosage file is still used for tetraplotig detection.
  - Assignment confidence is tracked per row for downstream QC.

Core logic (same as v3, but using probabilities):
  1. Mapped unitigs: cluster by overlapping T2T windows → fill copy-number
     slots by BP posterior rank (greedy, highest-post first).
  2. tetraplotig / collapsed → all four haplotypes.
  3. Unmapped unitigs: assigned by n_copies + BP posterior rank.
"""

import argparse
import sys
from collections import defaultdict

HAPLOTYPES = ["H1", "H2", "H3", "H4"]


# ─────────────────────────────────────────────────────────────────────────────
# Loaders
# ─────────────────────────────────────────────────────────────────────────────

def load_classification(filepath: str) -> dict:
    """
    Load bp_classification.tsv (from belief_propagation.py).
    Returns {unitig: {'post': [p1,p2,p3,p4], 'n_copies': int, 'bin': str}}

    Backward-compatible: if no H1_post column, initialises from k-mer scores.
    """
    data = {}
    has_post_cols = False

    with open(filepath) as f:
        for line in f:
            if line.startswith('#'):
                if 'H1_post' in line:
                    has_post_cols = True
                continue
            if not line.strip():
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 11:
                continue

            name = p[0]
            bin_label = p[2]

            if has_post_cols and len(p) >= 15:
                # v4 format
                post     = [float(p[11]), float(p[12]), float(p[13]), float(p[14])]
                n_copies = int(p[15]) if len(p) > 15 else 1
            else:
                # v3 format: normalise raw scores → pseudo-posterior
                scores  = [float(p[7]), float(p[8]), float(p[9]), float(p[10])]
                s_total = sum(scores)
                if s_total > 0:
                    post = [s / s_total for s in scores]
                else:
                    post = [0.25] * 4
                n_copies = 1  # conservative

            data[name] = {'post': post, 'n_copies': n_copies, 'bin': bin_label}
    return data


def load_dosage(filepath: str) -> dict:
    """Returns {unitig: (dosage_type, mean_depth)}."""
    dosage = {}
    with open(filepath) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) >= 3:
                try:
                    dosage[p[0]] = (p[1], float(p[2]))
                except ValueError:
                    dosage[p[0]] = (p[1], 0.0)
    return dosage


def load_paf(filepath: str) -> dict:
    """Best PAF alignment per query → {qname: {tname, tstart, tend, matches, qlen}}"""
    aln = {}
    with open(filepath) as f:
        for line in f:
            p = line.split('\t')
            if len(p) < 12:
                continue
            qname   = p[0]
            matches = int(p[9])
            if qname not in aln or matches > aln[qname]['matches']:
                aln[qname] = {
                    'tname':  p[5],
                    'tstart': int(p[7]),
                    'tend':   int(p[8]),
                    'matches': matches,
                    'qlen':   int(p[1]),
                }
    return aln


# ─────────────────────────────────────────────────────────────────────────────
# Helpers
# ─────────────────────────────────────────────────────────────────────────────

def is_tetra(dosage_type: str) -> bool:
    return dosage_type in ("tetraplotig", "collapsed")


def ranked_haps(post: list) -> list:
    """Haplotypes sorted by posterior, highest first."""
    return sorted(HAPLOTYPES, key=lambda h: post[HAPLOTYPES.index(h)], reverse=True)


# ─────────────────────────────────────────────────────────────────────────────
# Locus-level assignment
# ─────────────────────────────────────────────────────────────────────────────

def process_locus(locus, classif, dosage, output_rows):
    """
    Assign haplotypes to a cluster of unitigs overlapping the same T2T window.

    locus: [(qname, tstart, tend)]
    """
    # 1. tetraplotig → all four haplotypes immediately
    for qname, _, _ in locus:
        dtype = dosage.get(qname, ("unknown",))[0]
        if is_tetra(dtype):
            for h in HAPLOTYPES:
                output_rows.append(f"{qname}\t{h}\tt2t_anchor_tetra\n")

    # 2. Others: greedy by posterior, respecting n_copies
    pending = [u for u in locus
               if not is_tetra(dosage.get(u[0], ("unknown",))[0])]

    # Sort by max posterior descending → most confident first
    pending.sort(
        key=lambda x: max(classif[x[0]]['post']) if x[0] in classif else 0,
        reverse=True,
    )

    for qname, _, _ in pending:
        rec      = classif.get(qname)
        if rec is None:
            continue
        post     = rec['post']
        n_copies = rec['n_copies']
        dtype    = dosage.get(qname, ("unknown",))[0]

        # Override n_copies with dosage-derived value for diplotig/triplotig
        dosage_copies = {'haplotig': 1, 'diplotig': 2, 'triplotig': 3}.get(dtype, n_copies)
        copies = max(1, min(4, dosage_copies))

        for h in ranked_haps(post)[:copies]:
            output_rows.append(f"{qname}\t{h}\tt2t_anchor_{dtype}_p{post[HAPLOTYPES.index(h)]:.2f}\n")


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="T2T-anchored haplotype assignment (v4: uses BP posteriors)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--paf",        required=True,
                        help="PAF: unitigs vs T2T reference (minimap2 -x asm5)")
    parser.add_argument("--classification", required=True,
                        help="bp_classification.tsv from belief_propagation.py "
                             "(or unitig_classification.tsv for v3 compat)")
    parser.add_argument("--dosage",     required=True,
                        help="unitig_dosage_type.txt from dosage_classify.py")
    parser.add_argument("--output",     required=True,
                        help="Output assignment TSV")
    args = parser.parse_args()

    print("Loading inputs...", file=sys.stderr)
    classif = load_classification(args.classification)
    dosage  = load_dosage(args.dosage)
    aln     = load_paf(args.paf)

    print(f"  {len(classif):,} unitigs in classification", file=sys.stderr)
    print(f"  {len(dosage):,} unitigs in dosage", file=sys.stderr)
    print(f"  {len(aln):,} unitigs with T2T alignment", file=sys.stderr)

    all_unitigs = set(classif.keys()) | set(dosage.keys())

    # Group mapped unitigs by chromosome
    chr_bins: defaultdict = defaultdict(list)
    for qname, a in aln.items():
        chr_bins[a['tname']].append((qname, a['tstart'], a['tend']))
    for c in chr_bins:
        chr_bins[c].sort(key=lambda x: x[1])

    output_rows = []

    # Mapped unitigs: merge-overlap locus clustering
    for tname, unitigs in chr_bins.items():
        locus: list = []
        cur_end = -1
        for entry in unitigs:
            qname, start, end = entry
            if start > cur_end and locus:
                process_locus(locus, classif, dosage, output_rows)
                locus   = [entry]
                cur_end = end
            else:
                locus.append(entry)
                cur_end = max(cur_end, end)
        if locus:
            process_locus(locus, classif, dosage, output_rows)

    # Unmapped unitigs
    mapped   = set(aln.keys())
    unmapped = all_unitigs - mapped
    print(f"  Mapped:   {len(mapped):,}  Unmapped: {len(unmapped):,}", file=sys.stderr)

    for qname in sorted(unmapped):
        dtype = dosage.get(qname, ("unknown",))[0]
        rec   = classif.get(qname)

        if is_tetra(dtype):
            for h in HAPLOTYPES:
                output_rows.append(f"{qname}\t{h}\tunmapped_tetra\n")
        else:
            if rec:
                post     = rec['post']
                n_copies = rec['n_copies']
            else:
                post     = [0.25] * 4
                n_copies = 1
            copies_from_dosage = {'haplotig': 1, 'diplotig': 2, 'triplotig': 3}.get(dtype, n_copies)
            copies = max(1, min(4, copies_from_dosage))
            for h in ranked_haps(post)[:copies]:
                output_rows.append(f"{qname}\t{h}\tunmapped_{dtype}\n")

    # Write
    with open(args.output, 'w') as w:
        w.write("#unitig\thaplotype\tdecision_basis\n")
        w.writelines(output_rows)

    # Stats
    hap_cnt: defaultdict = defaultdict(int)
    for row in output_rows:
        if not row.startswith('#'):
            hap_cnt[row.split('\t')[1]] += 1
    print("  Assignments per haplotype:", file=sys.stderr)
    for h in HAPLOTYPES:
        print(f"    {h}: {hap_cnt[h]:,}", file=sys.stderr)
    print(f"  Output: {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
