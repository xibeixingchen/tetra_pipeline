#!/bin/bash
# ==============================================================================
# Step 7: PurgeGrass-style 三重证据去冗余
#
# 证据来源:
#   1. BUSCO 基因重复检测
#   2. 自比对 (self-alignment coverage > PURGE_ALIGN_COV)
#   3. 跨单倍型比对
#
# Checkpoints:
#   step7_busco_${HAP}         BUSCO 4个
#   step7_selfalign_${HAP}     自比对 PAF 4个
#   step7_crossalign_${PAIR}   跨单倍型比对 6对
#   step7_analysis             综合分析决策 (Python)
#   step7_purge_${HAP}         执行清除 4个
#   step7_report               生成报告
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 7: PurgeGrass-style Redundancy Removal"

for HAP in H1 H2 H3 H4; do
    [ ! -f "${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta" ] && \
        { log_error "Missing scaffold for ${HAP}"; exit 1; }
    ${SAMTOOLS} faidx "${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta" 2>/dev/null || true
done

# ============================================================
# Part 1: BUSCO
# ============================================================
log_step "Part 1: BUSCO Analysis"
command -v "${BUSCO}" &>/dev/null || { log_warn "busco not found, skipping BUSCO-based purging"; BUSCO=""; }

run_busco() {
    local HAP=$1
    local TAG="step7_busco_${HAP}"
    local OUTDIR="${DIR_07_PURGE}/busco"

    if is_done "${TAG}"; then log_info "  [skip] BUSCO ${HAP}"; return; fi

    log_info "  Running BUSCO for ${HAP}..."
    mkdir -p "${OUTDIR}"
    ${BUSCO} -i "${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta" \
        -l "${BUSCO_LINEAGE}" \
        -o "busco_${HAP}" \
        --out_path "${OUTDIR}" \
        -m genome -c 8 \
        --offline \
        --download_path "${BUSCO_DOWNLOADS}" \
        -f \
        > "${DIR_LOGS}/busco_step7_${HAP}.log" 2>&1
    mark_done "${TAG}"
    log_info "  ${HAP}: BUSCO done."
}

if [ -n "${BUSCO}" ]; then
    for HAP in H1 H2 H3 H4; do run_busco "${HAP}" & done
    wait
    log_info "BUSCO completed for all haplotypes."
fi

# ============================================================
# Part 2: 自比对
# ============================================================
log_step "Part 2: Self-alignment"
for HAP in H1 H2 H3 H4; do
    TAG="step7_selfalign_${HAP}"
    PAF="${DIR_07_PURGE}/alignment/${HAP}_self.paf"
    INPUT="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"

    if ! is_done "${TAG}"; then
        log_info "  ${HAP}: self-alignment..."
        rm -f "${PAF}"
        ${MINIMAP2} -x asm5 -DP -t "${THREADS}" "${INPUT}" "${INPUT}" \
            > "${PAF}" 2>/dev/null
        mark_done "${TAG}"
    else
        log_info "  [skip] self-align ${HAP}"
    fi
    RD=$(awk '$1!=$6 && $10>10000 {sum+=$10} END {printf "%.1f", sum/1e6}' "${PAF}")
    log_info "  ${HAP}: ${RD} Mb inter-contig redundant alignments"
done

# ============================================================
# Part 3: 跨单倍型比对
# ============================================================
log_step "Part 3: Cross-haplotype alignment"
PAIRS="H1:H2 H1:H3 H1:H4 H2:H3 H2:H4 H3:H4"
for PAIR in ${PAIRS}; do
    H_A=$(echo "${PAIR}" | cut -d: -f1)
    H_B=$(echo "${PAIR}" | cut -d: -f2)
    TAG="step7_crossalign_${H_A}_${H_B}"
    PAF="${DIR_07_PURGE}/alignment/${H_A}_vs_${H_B}.paf"

    if ! is_done "${TAG}"; then
        log_info "  ${H_A} vs ${H_B}..."
        rm -f "${PAF}"
        ${MINIMAP2} -x asm5 -t "${THREADS}" \
            "${DIR_06_SCAFFOLDING}/${H_A}/ragtag.scaffold.fasta" \
            "${DIR_06_SCAFFOLDING}/${H_B}/ragtag.scaffold.fasta" \
            > "${PAF}" 2>/dev/null
        mark_done "${TAG}"
    else
        log_info "  [skip] cross-align ${H_A} vs ${H_B}"
    fi
done
log_info "Cross-haplotype alignments done."

# ============================================================
# Part 4: 综合分析决策 (Python)
# ============================================================
log_step "Part 4: Integrated Analysis"

if ! is_done "step7_analysis"; then
    export PURGE_ALIGN_COV PURGE_MIN_UNIQUE DIR_07_PURGE DIR_06_SCAFFOLDING BUSCO_LINEAGE

    python3 << 'PYEOF'
import os, sys
from collections import defaultdict

purge_dir    = os.environ['DIR_07_PURGE']
scaffold_dir = os.environ['DIR_06_SCAFFOLDING']
busco_dir    = f"{purge_dir}/busco"
align_dir    = f"{purge_dir}/alignment"
analysis_dir = f"{purge_dir}/analysis"
busco_lineage = os.environ.get('BUSCO_LINEAGE', 'eudicots_odb10')
ALIGN_COV    = float(os.environ.get('PURGE_ALIGN_COV', 0.70))
MIN_UNIQUE   = int(os.environ.get('PURGE_MIN_UNIQUE', 300000))

os.makedirs(analysis_dir, exist_ok=True)
haplotypes = ["H1", "H2", "H3", "H4"]

scaffold_lengths = {}
for hap in haplotypes:
    fai = f"{scaffold_dir}/{hap}/ragtag.scaffold.fasta.fai"
    scaffold_lengths[hap] = {}
    if os.path.exists(fai):
        with open(fai) as f:
            for line in f:
                p = line.split('\t')
                scaffold_lengths[hap][p[0]] = int(p[1])

busco_data = defaultdict(lambda: defaultdict(list))
for hap in haplotypes:
    table = f"{busco_dir}/busco_{hap}/run_{busco_lineage}/full_table.tsv"
    if not os.path.exists(table):
        print(f"  Warning: {table} not found", file=sys.stderr)
        continue
    with open(table) as f:
        for line in f:
            if line.startswith('#'): continue
            fields = line.strip().split('\t')
            if len(fields) < 3: continue
            gene, status = fields[0], fields[1]
            if status not in ("Complete", "Duplicated"): continue
            scaffold = fields[2]
            score    = float(fields[6]) if len(fields) > 6 else 0
            busco_data[gene][hap].append((scaffold, score))

scaffolds_to_remove = defaultdict(set)
scaffolds_to_keep   = defaultdict(set)

print("  Analyzing BUSCO duplicates...", file=sys.stderr)
for gene, hap_data in busco_data.items():
    for hap, hits in hap_data.items():
        if len(hits) <= 1: continue
        hits_sorted = sorted(hits, key=lambda x: x[1], reverse=True)
        scaffolds_to_keep[hap].add(hits_sorted[0][0])
        for scaffold, score in hits_sorted[1:]:
            if scaffold != hits_sorted[0][0]:
                scaffolds_to_remove[hap].add(scaffold)

for hap in haplotypes:
    print(f"  {hap}: {len(scaffolds_to_remove[hap])} flagged by BUSCO dup", file=sys.stderr)

print("  Analyzing self-alignments...", file=sys.stderr)
for hap in haplotypes:
    paf = f"{align_dir}/{hap}_self.paf"
    if not os.path.exists(paf): continue
    covered = defaultdict(int)
    with open(paf) as f:
        for line in f:
            fields = line.split('\t')
            if len(fields) < 12: continue
            qname, qlen = fields[0], int(fields[1])
            qstart, qend = int(fields[2]), int(fields[3])
            tname = fields[5]
            matches = int(fields[9])
            if qname == tname or matches < 10000: continue
            covered[qname] += (qend - qstart)
    for scaffold, cov_bp in covered.items():
        slen = scaffold_lengths[hap].get(scaffold, 0)
        if slen == 0: continue
        cov  = cov_bp / slen
        uniq = slen - cov_bp
        if cov > ALIGN_COV and uniq < MIN_UNIQUE:
            if scaffold not in scaffolds_to_keep[hap]:
                scaffolds_to_remove[hap].add(scaffold)

for hap in haplotypes:
    scaffolds_to_remove[hap] -= scaffolds_to_keep[hap]

print("\n  Final decisions:", file=sys.stderr)
for hap in haplotypes:
    total_bp = sum(scaffold_lengths[hap].values())
    rem_bp   = sum(scaffold_lengths[hap].get(s, 0) for s in scaffolds_to_remove[hap])
    keep_bp  = total_bp - rem_bp
    print(f"  {hap}: {total_bp/1e9:.3f} Gb -> {keep_bp/1e9:.3f} Gb "
          f"(removing {len(scaffolds_to_remove[hap])} scaffolds, {rem_bp/1e6:.1f} Mb)", file=sys.stderr)

    keep_scaffolds = set(scaffold_lengths[hap].keys()) - scaffolds_to_remove[hap]
    with open(f"{analysis_dir}/{hap}_keep.list", 'w') as f:
        for s in sorted(keep_scaffolds): f.write(s + '\n')
    with open(f"{analysis_dir}/{hap}_remove.tsv", 'w') as f:
        f.write("scaffold\tlength\n")
        for s in sorted(scaffolds_to_remove[hap]):
            f.write(f"{s}\t{scaffold_lengths[hap].get(s,0)}\n")

print("\n  Analyzing missing genes...", file=sys.stderr)
for hap in haplotypes:
    table = f"{busco_dir}/busco_{hap}/run_{busco_lineage}/full_table.tsv"
    if not os.path.exists(table): continue
    missing = set()
    with open(table) as f:
        for line in f:
            if line.startswith('#'): continue
            fields = line.strip().split('\t')
            if len(fields) >= 2 and fields[1] == "Missing":
                missing.add(fields[0])
    candidates = []
    for gene in missing:
        if gene not in busco_data: continue
        for other_hap, hits in busco_data[gene].items():
            if other_hap == hap: continue
            for scaffold, score in hits:
                candidates.append((other_hap, scaffold, gene, score))
    with open(f"{analysis_dir}/{hap}_rescue_candidates.tsv", 'w') as f:
        f.write("source_hap\tscaffold\tgene\tscore\n")
        for c in sorted(candidates, key=lambda x: -x[3]):
            f.write('\t'.join(map(str, c)) + '\n')
    print(f"  {hap}: {len(missing)} missing, {len(candidates)} rescue candidates", file=sys.stderr)
PYEOF
    mark_done "step7_analysis"
else
    log_info "[skip] integrated analysis"
fi

# ============================================================
# Part 5: 执行清除
# ============================================================
log_step "Part 5: Execute Purging"
for HAP in H1 H2 H3 H4; do
    TAG="step7_purge_${HAP}"
    INPUT="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    KEEP="${DIR_07_PURGE}/analysis/${HAP}_keep.list"
    OUTPUT="${DIR_07_PURGE}/purged/genome_${HAP}_purged.fasta"

    if is_done "${TAG}"; then
        log_info "  [skip] purge ${HAP}"; continue
    fi
    rm -f "${OUTPUT}"
    if [ -f "${KEEP}" ] && [ -s "${KEEP}" ]; then
        ${SEQKIT} grep -f "${KEEP}" "${INPUT}" > "${OUTPUT}"
    else
        log_warn "  ${HAP}: no keep list, copying original"
        cp "${INPUT}" "${OUTPUT}"
    fi
    ${SAMTOOLS} faidx "${OUTPUT}"
    ORIG_BP=$(${SEQKIT} stats -T "${INPUT}"  2>/dev/null | tail -1 | cut -f5)
    NEW_BP=$(${SEQKIT} stats  -T "${OUTPUT}" 2>/dev/null | tail -1 | cut -f5)
    log_info "  ${HAP}: ${ORIG_BP} -> ${NEW_BP} bp"
    mark_done "${TAG}"
done

# ============================================================
# Part 6: MCScanX (可选)
# ============================================================
if [ "${MCSCANX_ENABLED}" == "true" ]; then
    log_step "Part 6: MCScanX Synteny"
    MCSCANX_DIR="${DIR_07_PURGE}/mcscanx"
    mkdir -p "${MCSCANX_DIR}"
    if command -v "${MCSCANX}" &>/dev/null && command -v makeblastdb &>/dev/null; then
        for HAP in H1 H2 H3 H4; do
            TAG="step7_mcscanx_${HAP}"
            if is_done "${TAG}"; then log_info "  [skip] MCScanX ${HAP}"; continue; fi
            FA="${DIR_07_PURGE}/purged/genome_${HAP}_purged.fasta"
            BLAST_OUT="${MCSCANX_DIR}/${HAP}.blast"
            log_info "  ${HAP}: building BLAST database..."
            makeblastdb -in "${FA}" -dbtype nucl -out "${MCSCANX_DIR}/${HAP}_db" > /dev/null 2>&1
            blastn -query "${FA}" -db "${MCSCANX_DIR}/${HAP}_db" \
                -outfmt 6 -evalue 1e-5 -num_threads "${THREADS}" \
                -out "${BLAST_OUT}" 2>/dev/null
            ${MCSCANX} "${MCSCANX_DIR}/${HAP}" \
                -s ${MCSCANX_SYNTENY_N} \
                > "${DIR_LOGS}/mcscanx_${HAP}.log" 2>&1 || \
                log_warn "  ${HAP}: MCScanX failed (non-fatal)"
            mark_done "${TAG}"
        done
    else
        log_warn "MCScanX or BLAST not found"
    fi
else
    log_info "MCScanX disabled (set MCSCANX_ENABLED=true to enable)"
fi

# ============================================================
# Part 7: 报告
# ============================================================
if ! is_done "step7_report"; then
    REPORT="${DIR_07_PURGE}/purge_report.txt"
    { echo "=== PurgeGrass-style Redundancy Removal Report ==="
      echo "Date: $(date)"
      echo "Parameters:"
      echo "  Alignment coverage threshold: ${PURGE_ALIGN_COV}"
      echo "  Minimum unique region:        ${PURGE_MIN_UNIQUE} bp"
      echo "  BUSCO lineage:                ${BUSCO_LINEAGE}"
      echo ""
      printf "%-8s %15s %15s %12s %8s\n" "HAP" "Before_bp" "After_bp" "Removed_bp" "Pct"
      printf "%-8s %15s %15s %12s %8s\n" "---" "---------" "--------" "----------" "---"
    } > "${REPORT}"
    for HAP in H1 H2 H3 H4; do
        ORIG="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
        PURGED="${DIR_07_PURGE}/purged/genome_${HAP}_purged.fasta"
        [ ! -f "${PURGED}" ] && continue
        B=$(${SEQKIT} stats -T "${ORIG}"   2>/dev/null | tail -1 | cut -f5)
        A=$(${SEQKIT} stats -T "${PURGED}" 2>/dev/null | tail -1 | cut -f5)
        R=$((B - A))
        P=$(echo "scale=1; ${R}*100/${B}" | bc 2>/dev/null || echo "?")
        printf "%-8s %15d %15d %12d %7s%%\n" "${HAP}" "${B}" "${A}" "${R}" "${P}" >> "${REPORT}"
    done
    cat "${REPORT}"
    mark_done "step7_report"
else
    log_info "[skip] report"
fi

log_info "Step 7 completed. Purged: ${DIR_07_PURGE}/purged/"
log_info "Next: run step_08_final_assembly.sh"
