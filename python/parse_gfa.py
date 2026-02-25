#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
parse_gfa.py
Extract node depths (dp tags) and edge connectivity from hifiasm GFA files.

hifiasm outputs one *.p_utg.gfa per chromosome assembly.
This script aggregates all GFA files into two flat TSVs:

  gfa_nodes.tsv:  name  length  depth
  gfa_edges.tsv:  from  from_orient  to  to_orient  overlap_len

Why we need this:
  - dp:i: tags encode sequencing depth per unitig → used by EM to infer
    copy-number (haplotig=1×, diplotig=2×, tetraplotig=4×)
  - L lines encode physical adjacency → used by Belief Propagation to
    propagate haplotype assignments along connected paths

Usage:
  python parse_gfa.py --gfa-dir /path/to/hificcl_output \
                      --nodes-out gfa_nodes.tsv \
                      --edges-out gfa_edges.tsv
"""

import argparse
import glob
import os
import re
import sys


def parse_gfa_file(gfa_path: str, node_callback, edge_callback) -> tuple[int, int]:
    """
    Stream-parse a single GFA file.
    Calls node_callback(name, length, depth) for each S line.
    Calls edge_callback(from_node, from_orient, to_node, to_orient, overlap_len) for each L line.
    Returns (n_nodes, n_edges).
    """
    n_nodes = n_edges = 0

    with open(gfa_path) as f:
        for raw_line in f:
            if not raw_line:
                continue
            record_type = raw_line[0]

            if record_type == 'S':
                parts = raw_line.rstrip('\n').split('\t')
                if len(parts) < 3:
                    continue
                name = parts[1]
                seq  = parts[2]
                length = len(seq) if seq != '*' else 0

                # Extract depth from optional tags (dp:i: or dp:f:)
                depth = 0.0
                for tag in parts[3:]:
                    if tag.startswith('dp:i:'):
                        try:
                            depth = float(tag[5:])
                        except ValueError:
                            pass
                        break
                    elif tag.startswith('dp:f:'):
                        try:
                            depth = float(tag[5:])
                        except ValueError:
                            pass
                        break

                node_callback(name, length, depth)
                n_nodes += 1

            elif record_type == 'L':
                parts = raw_line.rstrip('\n').split('\t')
                if len(parts) < 6:
                    continue
                from_node   = parts[1]
                from_orient = parts[2]
                to_node     = parts[3]
                to_orient   = parts[4]
                cigar       = parts[5]

                # Parse overlap length from CIGAR (e.g. "150M" → 150)
                overlap_len = 0
                if cigar != '*':
                    m = re.match(r'(\d+)M', cigar)
                    if m:
                        overlap_len = int(m.group(1))

                edge_callback(from_node, from_orient, to_node, to_orient, overlap_len)
                n_edges += 1

    return n_nodes, n_edges


def main():
    parser = argparse.ArgumentParser(
        description="Extract node depths and edges from hifiasm GFA files",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--gfa-dir",
        help="Directory to recursively search for *.p_utg.gfa files",
    )
    source.add_argument(
        "--gfa-files",
        nargs='+',
        metavar="GFA",
        help="Explicit list of GFA file paths",
    )
    parser.add_argument("--nodes-out", required=True,
                        help="Output TSV: node name / length / depth")
    parser.add_argument("--edges-out", required=True,
                        help="Output TSV: edge connectivity")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    # Collect GFA file list
    gfa_files: list[str] = []
    if args.gfa_dir:
        gfa_files = sorted(
            glob.glob(os.path.join(args.gfa_dir, "**", "*.p_utg.gfa"), recursive=True)
        )
        if not gfa_files:
            print(f"Warning: no *.p_utg.gfa found under {args.gfa_dir}", file=sys.stderr)
    if args.gfa_files:
        gfa_files.extend(args.gfa_files)

    if not gfa_files:
        print("Error: no GFA files to process", file=sys.stderr)
        sys.exit(1)

    if args.verbose:
        print(f"Found {len(gfa_files)} GFA file(s)", file=sys.stderr)

    # De-duplicate nodes and edges across multiple GFA files
    seen_nodes: set[str] = set()
    seen_edges: set[tuple] = set()
    total_raw_nodes = total_raw_edges = 0

    with open(args.nodes_out, 'w') as nf, open(args.edges_out, 'w') as ef:
        nf.write("#name\tlength\tdepth\n")
        ef.write("#from\tfrom_orient\tto\tto_orient\toverlap_len\n")

        def on_node(name, length, depth):
            nonlocal total_raw_nodes
            total_raw_nodes += 1
            if name not in seen_nodes:
                seen_nodes.add(name)
                nf.write(f"{name}\t{length}\t{depth:.2f}\n")

        def on_edge(from_node, from_orient, to_node, to_orient, overlap_len):
            nonlocal total_raw_edges
            total_raw_edges += 1
            key = (from_node, from_orient, to_node, to_orient)
            if key not in seen_edges:
                seen_edges.add(key)
                ef.write(f"{from_node}\t{from_orient}\t{to_node}\t{to_orient}\t{overlap_len}\n")

        for gfa_path in gfa_files:
            if args.verbose:
                print(f"  Parsing {gfa_path} ...", file=sys.stderr)
            nn, ne = parse_gfa_file(gfa_path, on_node, on_edge)
            if args.verbose:
                print(f"    {nn} nodes, {ne} edges", file=sys.stderr)

    print(
        f"GFA parse complete: "
        f"{len(seen_nodes)} unique nodes ({total_raw_nodes} raw), "
        f"{len(seen_edges)} unique edges ({total_raw_edges} raw)",
        file=sys.stderr,
    )
    if args.verbose:
        print(f"  Nodes → {args.nodes_out}", file=sys.stderr)
        print(f"  Edges → {args.edges_out}", file=sys.stderr)


if __name__ == "__main__":
    main()
