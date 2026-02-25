#!/bin/bash
# ==============================================================================
# Step 4.6: Viterbi 路径线程化  (TetraPhase v4.1 — 新增步骤)
#
# 功能:
#   将 Step 4.5 BP 输出的散点后验概率，通过 Viterbi 动态规划，
#   线程化为四条染色体臂级别的连续单倍型路径，取代原有的贪心分配。
#
# 算法:
#   - 按染色体分组，每条染色体独立 Viterbi（多进程并发）
#   - GFA 拓扑排序（T2T 坐标打断 tie）
#   - 四轮迭代：Round 1→H1, 2→H2, 3→H3, 4→H4
#   - tetraplotig (n_copies=4) 自动写入全部 4 路
#   - 接受 viterbi_constraints.tsv（Step 6.5 回写约束，首次运行时为空）
#
# Input:
#   bp_classification.tsv   (Step 4.5)
#   gfa_edges.tsv           (Step 1)
#   unitigs_vs_t2t.paf      (Step 5 复用；若不存在则在此生成)
#   viterbi_constraints.tsv (Step 6.5 局部重跑时注入，首次可不存在)
#
# Output:
#   viterbi_paths.tsv    → Step 5 读取，取代原有 t2t_assignment.tsv
#
# Checkpoints:
#   step046_paf           minimap2 比对（若 PAF 不存在时）
#   step046_viterbi       主 Viterbi DP 运行
#   step046_viterbi_local 局部重跑（Step 6.5 触发时）
#
# 重要: 可以被 Step 6.5 携带约束文件局部重跑（仅受影响染色体）
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.."; pwd)"
source "${SCRIPT_DIR}/config/config.sh"

# ── 参数解析：支持 --local-rerun（Step 6.5 回调） ────────────────────────────
LOCAL_RERUN=false
CONSTRAINTS_FILE="${DIR_04_CLASSIFICATION}/viterbi_constraints.tsv"

while [[ $# -gt 0 ]]; do
    case $1 in
        --local-rerun)     LOCAL_RERUN=true; shift ;;
        --constraints)     CONSTRAINTS_FILE="$2"; shift 2 ;;
        *) log_error "Unknown option: $1"; exit 1 ;;
    esac
done

if [ "${LOCAL_RERUN}" == "true" ]; then
    log_step "Step 4.6: Viterbi Path Threading — LOCAL RERUN (Step 6.5)"
else
    log_step "Step 4.6: Viterbi Path Threading (v4.1)"
fi

# ── 路径定义 ─────────────────────────────────────────────────────────────────
ALL_UNITIGS="${DIR_01_HIFICCL}/unitigs/all_unitigs.fasta"
BP_TSV="${DIR_04_CLASSIFICATION}/bp_classification.tsv"
GFA_EDGES="${DIR_01_HIFICCL}/gfa_edges.tsv"
PAF_FILE="${DIR_04_CLASSIFICATION}/unitigs_vs_t2t.paf"
VITERBI_OUT="${DIR_04_CLASSIFICATION}/viterbi_paths.tsv"
VITERBI_SCRIPT="${PYTHON_DIR}/viterbi_threading.py"

[ ! -f "${BP_TSV}" ]            && { log_error "bp_classification.tsv not found (run Step 4.5 first)"; exit 1; }
[ ! -f "${VITERBI_SCRIPT}" ]    && { log_error "viterbi_threading.py not found"; exit 1; }
[ ! -f "${ALL_UNITIGS}" ]       && { log_error "all_unitigs.fasta not found"; exit 1; }

# GFA edges 允许为空（Viterbi 降级到纯 T2T 坐标排序）
N_EDGES=0
[ -f "${GFA_EDGES}" ] && N_EDGES=$(grep -vc '^#' "${GFA_EDGES}" 2>/dev/null || echo 0)
log_info "GFA edges available: ${N_EDGES}"

# ── Part 1: minimap2 比对（若 PAF 不存在） ────────────────────────────────────
if [ ! -f "${PAF_FILE}" ] || [ ! -s "${PAF_FILE}" ]; then
    if ! is_done "step046_paf"; then
        log_info "Mapping unitigs to T2T reference (minimap2 asm5)..."
        "${MINIMAP2}" -x asm5 -t "${THREADS}" \
            "${REFERENCE}" "${ALL_UNITIGS}" \
            > "${PAF_FILE}" \
            2> "${DIR_LOGS}/step046_minimap2.log"
        N_PAF=$(wc -l < "${PAF_FILE}" || echo 0)
        log_info "  ${N_PAF} alignments in PAF"
        mark_done "step046_paf"
    fi
else
    N_PAF=$(wc -l < "${PAF_FILE}" || echo 0)
    log_info "[skip] PAF exists: ${N_PAF} lines"
fi

# ── Part 2: Viterbi DP ────────────────────────────────────────────────────────
CHECKPOINT_TAG="step046_viterbi"
if [ "${LOCAL_RERUN}" == "true" ]; then
    CHECKPOINT_TAG="step046_viterbi_local"
    # 局部重跑不跳过（Step 6.5 显式触发）
    clear_done "${CHECKPOINT_TAG}"
fi

if ! is_done "${CHECKPOINT_TAG}"; then
    log_info "Running Viterbi path threading..."
    log_info "  P_stay=${VITERBI_P_STAY:-0.97}  P_switch=${VITERBI_P_SWITCH:-0.01}"
    log_info "  Threads=${VITERBI_THREADS:-8}"
    [ -f "${CONSTRAINTS_FILE}" ] && log_info "  Constraints: ${CONSTRAINTS_FILE}" \
                                 || log_info "  No constraints file (first run)"

    # 构建约束文件参数
    CONSTRAINTS_ARG=""
    if [ -f "${CONSTRAINTS_FILE}" ] && [ -s "${CONSTRAINTS_FILE}" ]; then
        N_CONSTRS=$(grep -vc '^#' "${CONSTRAINTS_FILE}" 2>/dev/null || echo 0)
        log_info "  ${N_CONSTRS} constraints loaded from ${CONSTRAINTS_FILE}"
        CONSTRAINTS_ARG="--constraints ${CONSTRAINTS_FILE}"
    fi

    rm -f "${VITERBI_OUT}"

    # shellcheck disable=SC2086
    "${PYTHON:-python3}" "${VITERBI_SCRIPT}" \
        --classification "${BP_TSV}" \
        --edges          "${GFA_EDGES}" \
        --paf            "${PAF_FILE}" \
        --output         "${VITERBI_OUT}" \
        --p-stay         "${VITERBI_P_STAY:-0.97}" \
        --p-switch       "${VITERBI_P_SWITCH:-0.01}" \
        --threads        "${VITERBI_THREADS:-8}" \
        ${CONSTRAINTS_ARG} \
        -v \
        2>&1 | tee "${DIR_LOGS}/step046_viterbi${LOCAL_RERUN:+_local}.log"

    mark_done "${CHECKPOINT_TAG}"
else
    log_info "[skip] Viterbi threading already done"
fi

# ── 统计 ─────────────────────────────────────────────────────────────────────
if [ -f "${VITERBI_OUT}" ]; then
    N_TOTAL=$(grep -vc '^#' "${VITERBI_OUT}" 2>/dev/null || echo 0)
    log_info "  Total unitigs in viterbi_paths.tsv: ${N_TOTAL}"
    for HAP in H1 H2 H3 H4; do
        N_HAP=$(grep -v '^#' "${VITERBI_OUT}" | awk -F'\t' -v h="${HAP}" \
            '$2 ~ h {count++} END {print count+0}')
        log_info "    ${HAP}: ${N_HAP}"
    done
fi

log_info "Step 4.6 completed. Output: ${VITERBI_OUT}"
log_info "Next: run step_05_extract_haplotypes_t2t.sh"
