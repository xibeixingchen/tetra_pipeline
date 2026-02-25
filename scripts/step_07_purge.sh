#!/bin/bash
# ==============================================================================
# Step 7: 四倍体 BUSCO 矩阵仲裁 + 软去冗余  (TetraPhase v4.1)
#
# v4.1 vs v4 核心升级:
#   1. busco_matrix_tetra.py 预先仲裁：构建 gene×haplotype 矩阵
#      - 判断标准改为"同一单倍型内 Duplicated = 错误"
#      - 生成 busco_remove_candidates.tsv + busco_protect_list.tsv
#   2. soft_purge.py 接收上述两个列表，主动删除矩阵确认的冗余，
#      同时用 PAF 自比对做额外清理
#   3. tetraplotig 类 scaffold 经保护列表保证不被删除
#
# Checkpoints:
#   step7_busco_${HAP}       各单倍型 BUSCO (4×)
#   step7_busco_matrix       busco_matrix_tetra.py 仲裁
#   step7_selfalign_${HAP}   自比对 PAF (4×)
#   step7_purge_${HAP}       软去冗余 (4×)
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.."; pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 7: Tetraploid BUSCO Matrix Arbitration + Soft Purge (v4.1)"

# 验证输入
for HAP in H1 H2 H3 H4; do
    SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    [ ! -f "${SCAFFOLD}" ] && { log_error "Missing scaffold for ${HAP}: ${SCAFFOLD}"; exit 1; }
    "${SAMTOOLS}" faidx "${SCAFFOLD}" 2>/dev/null || true
done

mkdir -p "${DIR_07_PURGE}"/{busco,alignment,purged,matrix}

# ==============================================================================
# Part 1: BUSCO（各单倍型并发）
# ==============================================================================
log_info "Part 1: Running BUSCO on all 4 haplotypes..."

BUSCO_PIDS=()
for HAP in H1 H2 H3 H4; do
    TAG="step7_busco_${HAP}"
    SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    BUSCO_OUT="${DIR_07_PURGE}/busco"

    if is_done "${TAG}"; then
        log_info "  [skip] BUSCO ${HAP}"
        continue
    fi

    if command -v "${BUSCO:-busco}" &>/dev/null; then
        log_info "  Submitting BUSCO for ${HAP}..."
        (
            "${BUSCO:-busco}" \
                -i "${SCAFFOLD}" \
                -l "${BUSCO_LINEAGE}" \
                -o "busco_${HAP}" \
                --out_path "${BUSCO_OUT}" \
                -m genome -c 8 \
                --offline \
                --download_path "${BUSCO_DOWNLOADS}" \
                -f \
                > "${DIR_LOGS}/busco_step7_${HAP}.log" 2>&1 \
            && mark_done "${TAG}"
        ) &
        BUSCO_PIDS+=($!)
    else
        log_warn "  busco not found — creating empty table for ${HAP}"
        TABLE_DIR="${BUSCO_OUT}/busco_${HAP}/run_${BUSCO_LINEAGE}"
        mkdir -p "${TABLE_DIR}"
        printf "# No BUSCO run (busco not found)\n" > "${TABLE_DIR}/full_table.tsv"
        mark_done "${TAG}"
    fi
done

if [ ${#BUSCO_PIDS[@]} -gt 0 ]; then
    wait "${BUSCO_PIDS[@]}" 2>/dev/null || true
    log_info "  All BUSCO runs finished"
fi

# BUSCO 摘要
for HAP in H1 H2 H3 H4; do
    BLOG="${DIR_LOGS}/busco_step7_${HAP}.log"
    [ -f "${BLOG}" ] && grep -m1 "C:" "${BLOG}" | sed "s/^/  ${HAP}: /" || true
done

# ==============================================================================
# Part 2: 四倍体 BUSCO 矩阵仲裁
# ==============================================================================
BUSCO_REMOVE="${DIR_07_PURGE}/matrix/busco_remove_candidates.tsv"
BUSCO_PROTECT="${DIR_07_PURGE}/matrix/busco_protect_list.tsv"
MATRIX_REPORT="${DIR_07_PURGE}/matrix/busco_matrix_report.txt"

if ! is_done "step7_busco_matrix"; then
    log_info "Part 2: Building tetraploid BUSCO matrix..."

    # 收集 full_table.tsv 路径
    MATRIX_ARGS=()
    for HAP in H1 H2 H3 H4; do
        TABLE="${DIR_07_PURGE}/busco/busco_${HAP}/run_${BUSCO_LINEAGE}/full_table.tsv"
        if [ -f "${TABLE}" ] && [ -s "${TABLE}" ]; then
            MATRIX_ARGS+=("--busco-${HAP,,}" "${TABLE}")
        else
            log_warn "  BUSCO table not found for ${HAP}: ${TABLE}"
        fi
    done

    if [ ${#MATRIX_ARGS[@]} -gt 0 ]; then
        "${PYTHON:-python3}" "${PYTHON_DIR}/busco_matrix_tetra.py" \
            "${MATRIX_ARGS[@]}" \
            --remove-out  "${BUSCO_REMOVE}" \
            --protect-out "${BUSCO_PROTECT}" \
            --report      "${MATRIX_REPORT}" \
            -v \
            2>&1 | tee "${DIR_LOGS}/step7_busco_matrix.log"

        N_REMOVE=$(grep -vc '^#' "${BUSCO_REMOVE}"  2>/dev/null || echo 0)
        N_PROTECT=$(grep -vc '^#' "${BUSCO_PROTECT}" 2>/dev/null || echo 0)
        log_info "  Remove candidates: ${N_REMOVE}  Protected: ${N_PROTECT}"
    else
        log_warn "  No BUSCO tables available — creating empty matrix files"
        printf "#haplotype\tscaffold\n" > "${BUSCO_REMOVE}"
        printf "#haplotype\tscaffold\n" > "${BUSCO_PROTECT}"
    fi
    mark_done "step7_busco_matrix"
else
    log_info "[skip] BUSCO matrix arbitration"
fi

# ==============================================================================
# Part 3: 自比对 PAF
# ==============================================================================
log_info "Part 3: Self-alignment for PAF redundancy detection..."

for HAP in H1 H2 H3 H4; do
    TAG="step7_selfalign_${HAP}"
    SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    PAF="${DIR_07_PURGE}/alignment/${HAP}_self.paf"

    if is_done "${TAG}"; then
        log_info "  [skip] self-align ${HAP}"
        continue
    fi

    log_info "  Self-aligning ${HAP}..."
    rm -f "${PAF}"
    "${MINIMAP2}" -x asm5 -DP -t "${THREADS}" \
        "${SCAFFOLD}" "${SCAFFOLD}" \
        > "${PAF}" 2>/dev/null
    REDUND=$(awk '$1!=$6 && $10>10000 {sum+=$10} END {printf "%.1f", sum/1e6}' "${PAF}" || echo 0)
    log_info "  ${HAP}: ${REDUND} Mb inter-contig overlaps (before purge)"
    mark_done "${TAG}"
done

# ==============================================================================
# Part 4: 软去冗余（v4.1 BUSCO 矩阵 + PAF）
# ==============================================================================
log_info "Part 4: Soft purge with tetraploid BUSCO matrix arbitration..."

for HAP in H1 H2 H3 H4; do
    TAG="step7_purge_${HAP}"
    SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    PAF="${DIR_07_PURGE}/alignment/${HAP}_self.paf"
    PURGED="${DIR_07_PURGE}/purged/genome_${HAP}_purged.fasta"

    # BUSCO full_table（供 v4 兼容路径使用）
    BUSCO_TABLE="${DIR_07_PURGE}/busco/busco_${HAP}/run_${BUSCO_LINEAGE}/full_table.tsv"

    if is_done "${TAG}"; then
        log_info "  [skip] purge ${HAP}"
        continue
    fi

    log_info "  Purging ${HAP}..."
    rm -f "${PURGED}"

    # 构建参数
    PURGE_ARGS=(
        --paf    "${PAF}"
        --fasta  "${SCAFFOLD}"
        --output "${PURGED}"
        --align-cov "${PURGE_ALIGN_COV:-0.90}"
    )

    # v4.1: 优先使用矩阵仲裁文件
    [ -f "${BUSCO_REMOVE}"  ] && [ -s "${BUSCO_REMOVE}"  ] && \
        PURGE_ARGS+=("--busco-remove"  "${BUSCO_REMOVE}")
    [ -f "${BUSCO_PROTECT}" ] && [ -s "${BUSCO_PROTECT}" ] && \
        PURGE_ARGS+=("--busco-protect" "${BUSCO_PROTECT}")

    # v4 compat: 额外保护（若 matrix 文件不存在则回退到旧格式）
    if [ -f "${BUSCO_TABLE}" ] && [ -s "${BUSCO_TABLE}" ]; then
        PURGE_ARGS+=("--busco" "${BUSCO_TABLE}")
    fi

    "${PYTHON:-python3}" "${SCRIPT_DIR}/python/soft_purge.py" \
        "${PURGE_ARGS[@]}" \
        -v \
        2>&1 | tee "${DIR_LOGS}/step7_purge_${HAP}.log"

    "${SAMTOOLS}" faidx "${PURGED}"

    ORIG_BP=$("${SEQKIT}" stats -T "${SCAFFOLD}" 2>/dev/null | tail -1 | cut -f5 || echo "?")
    NEW_BP=$("${SEQKIT}"  stats -T "${PURGED}"   2>/dev/null | tail -1 | cut -f5 || echo "?")
    log_info "  ${HAP}: ${ORIG_BP} → ${NEW_BP} bp"
    mark_done "${TAG}"
done

# ==============================================================================
# 汇总
# ==============================================================================
log_step "Step 7 Summary"
printf "%-8s %15s %15s %10s\n" "HAP" "Before_bp" "After_bp" "Removed_pct"
printf "%-8s %15s %15s %10s\n" "---" "---------" "--------" "-----------"

TOTAL_BEFORE=0
TOTAL_AFTER=0
for HAP in H1 H2 H3 H4; do
    SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    PURGED="${DIR_07_PURGE}/purged/genome_${HAP}_purged.fasta"
    [ ! -f "${PURGED}" ] && continue
    B=$("${SEQKIT}" stats -T "${SCAFFOLD}" 2>/dev/null | tail -1 | cut -f5 || echo 0)
    A=$("${SEQKIT}" stats -T "${PURGED}"   2>/dev/null | tail -1 | cut -f5 || echo 0)
    P="?"
    if [ "${B:-0}" -gt 0 ] 2>/dev/null; then
        P=$(awk "BEGIN {printf \"%.1f\", (${B}-${A})*100/${B}}" 2>/dev/null || echo "?")
        TOTAL_BEFORE=$((TOTAL_BEFORE + B))
        TOTAL_AFTER=$((TOTAL_AFTER + A))
    fi
    printf "%-8s %15s %15s %9s%%\n" "${HAP}" "${B}" "${A}" "${P}"
done

if [ "${TOTAL_BEFORE}" -gt 0 ] 2>/dev/null; then
    TOTAL_P=$(awk "BEGIN {printf \"%.1f\", (${TOTAL_BEFORE}-${TOTAL_AFTER})*100/${TOTAL_BEFORE}}" 2>/dev/null || echo "?")
    printf "%-8s %15s %15s %9s%%\n" "TOTAL" "${TOTAL_BEFORE}" "${TOTAL_AFTER}" "${TOTAL_P}"
fi

log_info "Step 7 completed. Purged genomes: ${DIR_07_PURGE}/purged/"
log_info "Next: run step_08_final_qc.sh"
