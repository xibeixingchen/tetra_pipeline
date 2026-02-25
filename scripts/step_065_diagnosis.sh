#!/bin/bash
# ==============================================================================
# Step 6.5: 三重证据诊断反馈层  (TetraPhase v4.1 — 新增步骤)
#
# 功能:
#   在脚手架之后、purge 之前，基于三类独立证据检测分相错误，
#   生成 viterbi_constraints.tsv 并可选触发 Step 4.6 局部重跑。
#
# 三重证据:
#   A. 四倍体 BUSCO 矩阵   — 识别同一单倍型内 within-haplotype Duplicated
#   B. MCScanX 微共线性   — 识别共线性断裂和折叠路径
#   C. 跨单倍型 PAF 覆盖  — 识别高覆盖可疑 scaffold
#
# 输入:
#   Step 6 scaffolded FASTA (H1-H4)
#   Step 0 protein FASTA (MCScanX 用)
#
# 输出:
#   ${DIR_065_DIAGNOSIS}/constraints/viterbi_constraints.tsv
#   ${DIR_065_DIAGNOSIS}/diagnosis_report.txt
#   (可选) Step 4.6 局部重跑 → Step 5 → Step 6 局部更新
#
# Checkpoints:
#   step065_busco_${HAP}   四条单倍型 BUSCO (4×)
#   step065_busco_matrix   BUSCO 矩阵仲裁
#   step065_diamond        DIAMOND 全对全比对 (MCScanX 前置)
#   step065_mcscanx        MCScanX 共线性分析
#   step065_cross_paf      跨单倍型 PAF 比对 (6对)
#   step065_diagnosis      step65_diagnosis.py 三证据融合
#   step065_rerun          Step 4.6 局部重跑（仅当 STEP65_AUTO_RERUN=true）
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.."; pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 6.5: Triple-Evidence Diagnosis (v4.1)"

# ── 路径定义 ─────────────────────────────────────────────────────────────────
BUSCO_DIR="${DIR_065_DIAGNOSIS}/busco"
PAF_DIR="${DIR_065_DIAGNOSIS}/paf"
MCSCANX_DIR="${DIR_065_DIAGNOSIS}/mcscanx"
CONSTRAINTS_OUT="${DIR_065_DIAGNOSIS}/constraints/viterbi_constraints.tsv"
REPORT_OUT="${DIR_065_DIAGNOSIS}/diagnosis_report.txt"
PROTEIN_FASTA="${DIR_00_TRANSCRIPTOME}/protein/gmap_protein.fasta"

mkdir -p "${BUSCO_DIR}" "${PAF_DIR}" "${MCSCANX_DIR}" \
         "${DIR_065_DIAGNOSIS}/constraints"

# ── 输入检查 ─────────────────────────────────────────────────────────────────
for HAP in H1 H2 H3 H4; do
    SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    [ ! -f "${SCAFFOLD}" ] && {
        log_error "Missing scaffold for ${HAP}: ${SCAFFOLD}"
        log_error "Run Step 6 first."
        exit 1
    }
done

# ==============================================================================
# Part A: 四倍体 BUSCO（各单倍型独立，可并发）
# ==============================================================================
log_info "Part A: Running BUSCO on all 4 haplotypes..."

BUSCO_TABLES=()
if command -v "${BUSCO:-busco}" &>/dev/null; then
    BUSCO_PIDS=()
    for HAP in H1 H2 H3 H4; do
        TAG="step065_busco_${HAP}"
        SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
        BUSCO_OUT_DIR="${BUSCO_DIR}/busco_${HAP}"
        TABLE="${BUSCO_OUT_DIR}/run_${BUSCO_LINEAGE}/full_table.tsv"

        if is_done "${TAG}"; then
            log_info "  [skip] BUSCO ${HAP}"
        else
            log_info "  Running BUSCO for ${HAP}..."
            (
                "${BUSCO:-busco}" \
                    -i  "${SCAFFOLD}" \
                    -l  "${BUSCO_LINEAGE}" \
                    -o  "busco_${HAP}" \
                    --out_path "${BUSCO_DIR}" \
                    -m  genome -c 8 \
                    --offline \
                    --download_path "${BUSCO_DOWNLOADS}" \
                    -f \
                    > "${DIR_LOGS}/step065_busco_${HAP}.log" 2>&1 \
                && mark_done "${TAG}"
            ) &
            BUSCO_PIDS+=($!)
        fi
    done
    # 等待所有 BUSCO 并发完成
    if [ ${#BUSCO_PIDS[@]} -gt 0 ]; then
        wait "${BUSCO_PIDS[@]}" 2>/dev/null || true
    fi

    # 收集 BUSCO table 路径
    for HAP in H1 H2 H3 H4; do
        TABLE="${BUSCO_DIR}/busco_${HAP}/run_${BUSCO_LINEAGE}/full_table.tsv"
        if [ -f "${TABLE}" ]; then
            BUSCO_TABLES+=("--busco-${HAP,,}" "${TABLE}")
            SUMMARY=$(grep "C:" "${DIR_LOGS}/step065_busco_${HAP}.log" 2>/dev/null | tail -1 || true)
            log_info "  ${HAP}: ${SUMMARY:-no summary}"
        else
            log_warn "  ${HAP}: BUSCO table not found at ${TABLE}"
        fi
    done
else
    log_warn "busco not found — skipping Part A (BUSCO matrix)"
fi

# BUSCO 矩阵仲裁
BUSCO_REMOVE="${DIR_065_DIAGNOSIS}/busco/busco_remove_candidates.tsv"
BUSCO_PROTECT="${DIR_065_DIAGNOSIS}/busco/busco_protect_list.tsv"
BUSCO_MATRIX_REPORT="${DIR_065_DIAGNOSIS}/busco/busco_matrix_report.txt"

if ! is_done "step065_busco_matrix" && [ ${#BUSCO_TABLES[@]} -gt 0 ]; then
    log_info "Building tetraploid BUSCO matrix..."
    "${PYTHON:-python3}" "${PYTHON_DIR}/busco_matrix_tetra.py" \
        "${BUSCO_TABLES[@]}" \
        --remove-out "${BUSCO_REMOVE}" \
        --protect-out "${BUSCO_PROTECT}" \
        --report "${BUSCO_MATRIX_REPORT}" \
        -v \
        2>&1 | tee "${DIR_LOGS}/step065_busco_matrix.log"
    mark_done "step065_busco_matrix"
    N_REMOVE=$(grep -vc '^#' "${BUSCO_REMOVE}" 2>/dev/null || echo 0)
    N_PROTECT=$(grep -vc '^#' "${BUSCO_PROTECT}" 2>/dev/null || echo 0)
    log_info "  BUSCO matrix: ${N_REMOVE} remove candidates, ${N_PROTECT} protected"
else
    log_info "[skip] BUSCO matrix arbitration"
fi

# ==============================================================================
# Part B: MCScanX 共线性（蛋白质 + DIAMOND，v4.1 优化版）
#
# 改进点 vs v4:
#   ① DIAMOND blastp (蛋白质) 替代 blastn (全基因组核苷酸)  → 快 20-100×
#   ② 一次 makedb + 一次 blastp，6对共用同一数据库            → 省去重复建库
#   ③ --more-sensitive 模式，提升远缘同源检测能力
#   ④ 计时日志，方便判断瓶颈
# ==============================================================================
COLLINEARITY_FILE="${MCSCANX_DIR}/all_haps.collinearity"

if [ "${MCSCANX_ENABLED:-true}" == "true" ] && [ -f "${PROTEIN_FASTA}" ]; then
    log_info "Part B: MCScanX collinearity (DIAMOND blastp, protein-based)..."

    COMBINED_PROTEIN="${MCSCANX_DIR}/all_haps_protein.fasta"
    DIAMOND_DB="${MCSCANX_DIR}/all_haps_diamond"
    DIAMOND_OUT="${MCSCANX_DIR}/all_haps.blast"
    MCSCANX_INPUT="${MCSCANX_DIR}/all_haps"

    # ── Step B1: 合并蛋白质 + 添加单倍型前缀 ──────────────────────────────
    if ! is_done "step065_diamond"; then
        log_info "  B1: Merging protein sequences with haplotype prefixes..."
        rm -f "${COMBINED_PROTEIN}"
        for HAP in H1 H2 H3 H4; do
            awk -v h="${HAP}" \
                '/^>/{print ">" h "_" substr($0,2); next} {print}' \
                "${PROTEIN_FASTA}" >> "${COMBINED_PROTEIN}" 2>/dev/null || true
        done
        N_PROT=$(grep -c "^>" "${COMBINED_PROTEIN}" 2>/dev/null || echo 0)
        log_info "  Combined proteins: ${N_PROT}"

        # ── Step B2: DIAMOND makedb（一次性建库，所有比对共用） ────────────
        if command -v "${DIAMOND:-diamond}" &>/dev/null; then
            log_info "  B2: Building DIAMOND database (single build for all haplotype pairs)..."
            T0=$(date +%s)
            "${DIAMOND:-diamond}" makedb \
                --in      "${COMBINED_PROTEIN}" \
                --db      "${DIAMOND_DB}" \
                --threads "${THREADS}" \
                --quiet \
                2> "${DIR_LOGS}/step065_diamond_makedb.log"
            log_info "  Database built in $(( $(date +%s) - T0 ))s: ${DIAMOND_DB}.dmnd"

            # ── Step B3: DIAMOND blastp 全对全 ────────────────────────────
            # 一次 blastp 搞定所有单倍型对（而非多次串行），利用 --threads 并发
            log_info "  B3: Running DIAMOND blastp all-vs-all..."
            log_info "      (protein, --more-sensitive, ${THREADS} threads)"
            T1=$(date +%s)
            "${DIAMOND:-diamond}" blastp \
                --db      "${DIAMOND_DB}" \
                --query   "${COMBINED_PROTEIN}" \
                --out     "${DIAMOND_OUT}" \
                --outfmt 6 \
                --evalue  1e-5 \
                --threads "${THREADS}" \
                --more-sensitive \
                --quiet \
                2> "${DIR_LOGS}/step065_diamond_blastp.log"
            DT=$(( $(date +%s) - T1 ))
            N_HITS=$(wc -l < "${DIAMOND_OUT}" || echo 0)
            log_info "  DIAMOND done in ${DT}s  →  ${N_HITS} hits"
            mark_done "step065_diamond"
        else
            log_warn "  diamond not found — skipping MCScanX"
            log_warn "  Install: conda install -c bioconda diamond"
        fi
    else
        N_HITS=$(wc -l < "${DIAMOND_OUT}" 2>/dev/null || echo "?")
        log_info "  [skip] DIAMOND already done (${N_HITS} hits)"
    fi

    # ── Step B4: MCScanX ───────────────────────────────────────────────────
    if is_done "step065_diamond" && ! is_done "step065_mcscanx"; then
        if command -v "${MCSCANX:-MCScanX}" &>/dev/null; then
            log_info "  B4: Running MCScanX (s=${MCSCANX_SYNTENY_N:-5})..."
            T2=$(date +%s)
            cp "${DIAMOND_OUT}" "${MCSCANX_INPUT}.blast"
            "${MCSCANX:-MCScanX}" "${MCSCANX_INPUT}" \
                -s "${MCSCANX_SYNTENY_N:-5}" \
                > "${DIR_LOGS}/step065_mcscanx.log" 2>&1 || true
            log_info "  MCScanX done in $(( $(date +%s) - T2 ))s"
            # MCScanX writes to ${MCSCANX_INPUT}.collinearity
            if [ -f "${MCSCANX_INPUT}.collinearity" ]; then
                cp "${MCSCANX_INPUT}.collinearity" "${COLLINEARITY_FILE}"
                N_BLOCKS=$(grep -c "^## Alignment" "${COLLINEARITY_FILE}" 2>/dev/null || echo 0)
                log_info "  Collinearity blocks: ${N_BLOCKS}"
                mark_done "step065_mcscanx"
            else
                log_warn "  MCScanX collinearity file not generated (see log)"
            fi
        else
            log_warn "  MCScanX not found — skipping"
            log_warn "  Install: https://github.com/wyp1125/MCScanX"
        fi
    else
        if is_done "step065_mcscanx"; then
            N_BLOCKS=$(grep -c "^## Alignment" "${COLLINEARITY_FILE}" 2>/dev/null || echo "?")
            log_info "  [skip] MCScanX already done (${N_BLOCKS} blocks)"
        fi
    fi
else
    log_info "Part B: MCScanX skipped (MCSCANX_ENABLED=${MCSCANX_ENABLED:-true} or protein FASTA missing)"
fi

# ==============================================================================
# Part C: 跨单倍型 PAF 比对（6 对）
# ==============================================================================
log_info "Part C: Cross-haplotype PAF alignments (6 pairs)..."

HAPS=(H1 H2 H3 H4)
PAF_PIDS=()

for i in 0 1 2 3; do
    for j in $(seq $((i+1)) 3); do
        HA="${HAPS[$i]}"
        HB="${HAPS[$j]}"
        TAG="step065_paf_${HA}_${HB}"
        PAF_OUT="${PAF_DIR}/${HA}_vs_${HB}.paf"
        FA="${DIR_06_SCAFFOLDING}/${HA}/ragtag.scaffold.fasta"
        FB="${DIR_06_SCAFFOLDING}/${HB}/ragtag.scaffold.fasta"

        if is_done "${TAG}"; then
            log_info "  [skip] ${HA} vs ${HB}"
            continue
        fi

        if [ -f "${FA}" ] && [ -f "${FB}" ]; then
            log_info "  Aligning ${HA} vs ${HB}..."
            (
                "${MINIMAP2}" -x asm5 -t 8 \
                    "${FB}" "${FA}" \
                    > "${PAF_OUT}" \
                    2> "${DIR_LOGS}/step065_paf_${HA}_${HB}.log" \
                && mark_done "${TAG}"
            ) &
            PAF_PIDS+=($!)
        else
            log_warn "  Missing scaffold for ${HA} or ${HB}, skipping pair"
        fi
    done
done

if [ ${#PAF_PIDS[@]} -gt 0 ]; then
    wait "${PAF_PIDS[@]}" 2>/dev/null || true
    log_info "  Cross-haplotype PAF alignment done"
fi

# ==============================================================================
# Part D: 三证据融合 → viterbi_constraints.tsv
# ==============================================================================
if ! is_done "step065_diagnosis"; then
    log_info "Part D: Merging three-evidence diagnosis..."

    # 构建参数
    DIAG_ARGS=()

    # BUSCO tables
    for HAP in H1 H2 H3 H4; do
        TABLE="${BUSCO_DIR}/busco_${HAP}/run_${BUSCO_LINEAGE}/full_table.tsv"
        [ -f "${TABLE}" ] && DIAG_ARGS+=("--busco-${HAP,,}" "${TABLE}")
    done

    # MCScanX collinearity
    [ -f "${COLLINEARITY_FILE}" ] && DIAG_ARGS+=("--collinearity" "${COLLINEARITY_FILE}")

    # Cross-haplotype PAF directory
    [ -d "${PAF_DIR}" ] && DIAG_ARGS+=("--paf-dir" "${PAF_DIR}")

    "${PYTHON:-python3}" "${PYTHON_DIR}/step65_diagnosis.py" \
        "${DIAG_ARGS[@]}" \
        --min-confidence    "${STEP65_MIN_CONFIDENCE:-high}" \
        --mcscanx-min-genes "${MCSCANX_MIN_GENE_BREAK:-5}" \
        --paf-cov-thresh    "${STEP65_PAF_COV_THRESH:-0.80}" \
        --constraints-out   "${CONSTRAINTS_OUT}" \
        --report-out        "${REPORT_OUT}" \
        -v \
        2>&1 | tee "${DIR_LOGS}/step065_diagnosis.log"

    mark_done "step065_diagnosis"

    N_HIGH=$(grep -v '^#' "${CONSTRAINTS_OUT}" 2>/dev/null | awk -F'\t' '$4=="high"' | wc -l || echo 0)
    N_MED=$(grep  -v '^#' "${CONSTRAINTS_OUT}" 2>/dev/null | awk -F'\t' '$4=="medium"' | wc -l || echo 0)
    log_info "  Constraints: ${N_HIGH} high, ${N_MED} medium"
else
    log_info "[skip] Diagnosis already done"
    N_HIGH=$(grep -v '^#' "${CONSTRAINTS_OUT}" 2>/dev/null | awk -F'\t' '$4=="high"' | wc -l || echo 0)
fi

# ── 显示诊断报告摘要 ─────────────────────────────────────────────────────────
if [ -f "${REPORT_OUT}" ]; then
    echo ""
    grep -A 10 "=== Summary ===" "${REPORT_OUT}" 2>/dev/null || cat "${REPORT_OUT}" | tail -15
    echo ""
fi

# ==============================================================================
# Part E: 可选 Step 4.6 局部重跑（仅当 STEP65_AUTO_RERUN=true 且有高置信约束）
# ==============================================================================
# 复制约束文件到 Step 4.6 读取位置
cp "${CONSTRAINTS_OUT}" "${DIR_04_CLASSIFICATION}/viterbi_constraints.tsv" 2>/dev/null || true

if [ "${STEP65_AUTO_RERUN:-false}" == "true" ] && [ "${N_HIGH:-0}" -gt 0 ]; then
    if ! is_done "step065_rerun"; then
        log_info "HIGH confidence constraints found (${N_HIGH}). Triggering Step 4.6 local rerun..."
        bash "${SCRIPT_DIR}/scripts/step_046_viterbi.sh" \
            --local-rerun \
            --constraints "${CONSTRAINTS_OUT}" \
            2>&1 | tee "${DIR_LOGS}/step065_rerun_viterbi.log"

        log_info "Updating Step 5 extraction after local Viterbi rerun..."
        # 清除 step5 checkpoint 以强制重新提取
        clear_done "step5_extraction"
        bash "${SCRIPT_DIR}/scripts/step_05_extract_haplotypes_t2t.sh" \
            2>&1 | tee "${DIR_LOGS}/step065_rerun_step5.log"

        log_info "Re-scaffolding affected haplotypes..."
        clear_done "step6_scaffold_H1"
        clear_done "step6_scaffold_H2"
        clear_done "step6_scaffold_H3"
        clear_done "step6_scaffold_H4"
        bash "${SCRIPT_DIR}/scripts/step_06_scaffolding.sh" \
            2>&1 | tee "${DIR_LOGS}/step065_rerun_step6.log"

        mark_done "step065_rerun"
        log_info "Local rerun complete."
    else
        log_info "[skip] Local rerun already done"
    fi
elif [ "${N_HIGH:-0}" -gt 0 ]; then
    log_warn "HIGH confidence constraints found (${N_HIGH}) but STEP65_AUTO_RERUN=false"
    log_warn "Set STEP65_AUTO_RERUN=true in config.sh to enable automatic correction."
    log_warn "Constraints saved to: ${CONSTRAINTS_OUT}"
else
    log_info "No high-confidence constraints. Proceeding to Step 7."
fi

log_info "Step 6.5 completed."
log_info "  Constraints: ${CONSTRAINTS_OUT}"
log_info "  Report:      ${REPORT_OUT}"
log_info "Next: run step_07_purge.sh"
