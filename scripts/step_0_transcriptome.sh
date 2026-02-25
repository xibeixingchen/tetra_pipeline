#!/bin/bash
# ==============================================================================
# Step 0: 转录组预处理 (TetraPhase v4.1 — 新增步骤)
#
# 目的:
#   为后续步骤提供三类输出:
#   1. transcriptome_anchors.tsv  → Step 4.5 BP 锚点注入
#   2. gmap_protein.fasta         → Step 6.5 MCScanX 共线性分析
#   3. gmap.gff                   → 基因位置信息
#
# 流程:
#   CDS/转录本 FASTA
#     └─ GMAP 建库 (gmap_build)
#     └─ GMAP 比对 (gmap -f 2, min identity 0.85, coverage 0.85)
#         └─ gmap.gff
#             └─ gffread → gmap_protein.fasta (Step 6.5 DIAMOND + MCScanX 用)
#             └─ extract_anchor_genes.py → transcriptome_anchors.tsv (Step 4.5 用)
#
# 输入:
#   ${TRANSCRIPTOME_CDS}       CDS 或转录本 FASTA（config.sh 中配置）
#   all_unitigs.fasta          组装结果（Step 1 产出）
#
# 输出:
#   ${DIR_00_TRANSCRIPTOME}/gff/gmap.gff
#   ${DIR_00_TRANSCRIPTOME}/protein/gmap_protein.fasta
#   ${DIR_00_TRANSCRIPTOME}/anchors/transcriptome_anchors.tsv
#
# Checkpoints:
#   step0_gmap_db        GMAP 数据库构建
#   step0_gmap_align     GMAP 比对
#   step0_extract_prot   gffread 提取蛋白质
#   step0_anchors        extract_anchor_genes.py 生成锚点文件
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.."; pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 0: Transcriptome Preprocessing (v4.1)"

# ── 输入检查 ─────────────────────────────────────────────────────────────────
ALL_UNITIGS="${DIR_01_HIFICCL}/unitigs/all_unitigs.fasta"

if [ -z "${TRANSCRIPTOME_CDS:-}" ] || [ "${TRANSCRIPTOME_CDS}" == "/path/to/cds.fasta" ]; then
    log_error "TRANSCRIPTOME_CDS not set in config.sh"
    log_error "Please set TRANSCRIPTOME_CDS to your CDS or transcript FASTA path."
    exit 1
fi
[ ! -f "${TRANSCRIPTOME_CDS}" ] && { log_error "CDS file not found: ${TRANSCRIPTOME_CDS}"; exit 1; }
[ ! -f "${ALL_UNITIGS}" ]       && { log_error "all_unitigs.fasta not found (run Step 1 first)"; exit 1; }

# 工具检查
command -v "${GMAP_BUILD:-gmap_build}" &>/dev/null || { log_error "gmap_build not found"; exit 1; }
command -v "${GMAP:-gmap}" &>/dev/null             || { log_error "gmap not found"; exit 1; }
command -v "${GFFREAD:-gffread}" &>/dev/null        || { log_error "gffread not found"; exit 1; }

GMAP_DB_DIR="${DIR_00_TRANSCRIPTOME}/gmap_db"
GMAP_DB_NAME="assembly_gmap"
GFF_OUT="${DIR_00_TRANSCRIPTOME}/gff/gmap.gff"
PROTEIN_OUT="${DIR_00_TRANSCRIPTOME}/protein/gmap_protein.fasta"
ANCHORS_OUT="${DIR_00_TRANSCRIPTOME}/anchors/transcriptome_anchors.tsv"

# ── Part 1: GMAP 数据库构建 ───────────────────────────────────────────────────
if ! is_done "step0_gmap_db"; then
    log_info "Building GMAP database from assembly..."
    mkdir -p "${GMAP_DB_DIR}"

    "${GMAP_BUILD:-gmap_build}" \
        -D "${GMAP_DB_DIR}" \
        -d "${GMAP_DB_NAME}" \
        "${ALL_UNITIGS}" \
        > "${DIR_LOGS}/step0_gmap_build.log" 2>&1

    log_info "GMAP database built: ${GMAP_DB_DIR}/${GMAP_DB_NAME}"
    mark_done "step0_gmap_db"
else
    log_info "[skip] GMAP database already built"
fi

# ── Part 2: GMAP 比对 ─────────────────────────────────────────────────────────
if ! is_done "step0_gmap_align"; then
    log_info "Aligning CDS to assembly with GMAP (threads=${THREADS})..."
    mkdir -p "$(dirname "${GFF_OUT}")"
    rm -f "${GFF_OUT}"

    # -f 2 = GFF3 output (包含 coverage 和 identity 属性，供 extract_anchor_genes.py 解析)
    # -n 1 = 每条 query 只输出最优比对（唯一最佳位置），避免多个位置重复计数
    # --no-chimeras = 不输出跨多条 scaffold 的嵌合比对
    # --min-identity / --min-trimmed-coverage: 宽松阈值，提取后再过滤
    "${GMAP:-gmap}" \
        -D "${GMAP_DB_DIR}" \
        -d "${GMAP_DB_NAME}" \
        -t "${THREADS}" \
        -f 2 \
        -n 1 \
        --no-chimeras \
        --min-identity=0.85 \
        --min-trimmed-coverage=0.85 \
        "${TRANSCRIPTOME_CDS}" \
        > "${GFF_OUT}" \
        2> "${DIR_LOGS}/step0_gmap_align.log"

    N_MRNA=$(grep -c "	mRNA	" "${GFF_OUT}" 2>/dev/null || echo 0)
    log_info "GMAP alignment done: ${N_MRNA} mRNA features in GFF"
    [ "${N_MRNA}" -eq 0 ] && {
        log_warn "No mRNA features found! Check GMAP output and CDS file."
        log_warn "Log: ${DIR_LOGS}/step0_gmap_align.log"
    }
    mark_done "step0_gmap_align"
else
    log_info "[skip] GMAP alignment already done"
    N_MRNA=$(grep -c "	mRNA	" "${GFF_OUT}" 2>/dev/null || echo "?")
    log_info "  Existing GFF: ${N_MRNA} mRNA features"
fi

# ── Part 3: gffread 提取蛋白质序列 ────────────────────────────────────────────
if ! is_done "step0_extract_prot"; then
    log_info "Extracting protein sequences with gffread..."
    mkdir -p "$(dirname "${PROTEIN_OUT}")"
    rm -f "${PROTEIN_OUT}"

    # -y: 输出蛋白质序列
    # -g: 参考基因组（all_unitigs.fasta）
    # -M: 合并重叠的转录本
    "${GFFREAD:-gffread}" \
        "${GFF_OUT}" \
        -M \
        -g "${ALL_UNITIGS}" \
        -y "${PROTEIN_OUT}" \
        2> "${DIR_LOGS}/step0_gffread.log"

    N_PROT=$(grep -c "^>" "${PROTEIN_OUT}" 2>/dev/null || echo 0)
    log_info "Protein sequences extracted: ${N_PROT}"
    [ "${N_PROT}" -eq 0 ] && log_warn "No proteins extracted! Check gffread log."
    mark_done "step0_extract_prot"
else
    log_info "[skip] Protein extraction already done"
    N_PROT=$(grep -c "^>" "${PROTEIN_OUT}" 2>/dev/null || echo "?")
    log_info "  Existing protein FASTA: ${N_PROT} sequences"
fi

# ── Part 4: 生成转录本锚点文件 ────────────────────────────────────────────────
if ! is_done "step0_anchors"; then
    log_info "Generating transcriptome anchor file..."
    mkdir -p "$(dirname "${ANCHORS_OUT}")"
    rm -f "${ANCHORS_OUT}"

    "${PYTHON:-python3}" "${PYTHON_DIR}/extract_anchor_genes.py" \
        --gff           "${GFF_OUT}" \
        --out           "${ANCHORS_OUT}" \
        --fai           "${ALL_UNITIGS}.fai" \
        --min-identity  "0.85" \
        --min-coverage  "0.85" \
        --high-identity "${TRANSCRIPTOME_ANCHOR_MIN_ID:-0.95}" \
        --high-coverage "${TRANSCRIPTOME_ANCHOR_MIN_COV:-0.90}" \
        -v \
        2>&1 | tee "${DIR_LOGS}/step0_anchors.log"

    N_HIGH=$(grep -c "	high$" "${ANCHORS_OUT}" 2>/dev/null || echo 0)
    N_MED=$(grep -c "	medium$" "${ANCHORS_OUT}" 2>/dev/null || echo 0)
    log_info "Anchors: ${N_HIGH} high confidence, ${N_MED} medium confidence"
    mark_done "step0_anchors"
else
    log_info "[skip] Anchor file already generated"
    N_HIGH=$(grep -c "	high$" "${ANCHORS_OUT}" 2>/dev/null || echo "?")
    N_MED=$(grep -c "	medium$" "${ANCHORS_OUT}" 2>/dev/null || echo "?")
    log_info "  High: ${N_HIGH}  Medium: ${N_MED}"
fi

# ── 索引检查 ─────────────────────────────────────────────────────────────────
[ ! -f "${ALL_UNITIGS}.fai" ] && {
    log_info "Indexing all_unitigs.fasta..."
    "${SAMTOOLS}" faidx "${ALL_UNITIGS}"
}

# ── 输出摘要 ─────────────────────────────────────────────────────────────────
echo ""
echo "=== Step 0 Summary ==="
echo "  CDS input:          ${TRANSCRIPTOME_CDS}"
echo "  GMAP GFF:           ${GFF_OUT}"
echo "  Protein FASTA:      ${PROTEIN_OUT}"
echo "  Transcriptome anchors: ${ANCHORS_OUT}"
echo ""
echo "  → These files will be used by:"
echo "    Step 4.5 (anchor injection):  ${ANCHORS_OUT}"
echo "    Step 6.5 (MCScanX synteny):   ${PROTEIN_OUT}"
echo ""

log_info "Step 0 completed. Proceed to Steps 1→015→2→3→4→4.5→4.6."
