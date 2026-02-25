#!/bin/bash
# ==============================================================================
# Step 4.5: GFA-graph Belief Propagation + 转录组锚点注入  (TetraPhase v4.1)
#
# v4.1 升级:
#   新增 --anchors 参数传递 transcriptome_anchors.tsv
#   high confidence 锚点 → emission=1.0（强制锁定单倍型方向）
#   medium confidence 锚点 → emission boost +BP_TRANSCRIPTOME_BOOST
#
# Input:
#   Step 4 output:     unitig_classification.tsv (posterior columns)
#   Step 1 GFA edges:  gfa_edges.tsv
#   Step 0 anchors:    transcriptome_anchors.tsv (v4.1 新增)
#
# Output:
#   bp_classification.tsv (refined posteriors with transcriptome anchors)
#
# Checkpoints:
#   step045_bp
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.."; pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 4.5: GFA Belief Propagation + Transcriptome Anchor Injection (v4.1)"

INPUT_TSV="${DIR_04_CLASSIFICATION}/unitig_classification.tsv"
GFA_EDGES="${DIR_01_HIFICCL}/gfa_edges.tsv"
OUTPUT_TSV="${DIR_04_CLASSIFICATION}/bp_classification.tsv"
ANCHORS_TSV="${DIR_00_TRANSCRIPTOME}/anchors/transcriptome_anchors.tsv"
BP_SCRIPT="${PYTHON_DIR}/belief_propagation.py"

[ ! -f "${INPUT_TSV}" ]  && { log_error "Step 4 output not found: ${INPUT_TSV}"; exit 1; }
[ ! -f "${BP_SCRIPT}" ]  && { log_error "belief_propagation.py not found"; exit 1; }

# ── GFA 边数检查 ─────────────────────────────────────────────────────────────
N_EDGES=0
[ -f "${GFA_EDGES}" ] && N_EDGES=$(grep -vc '^#' "${GFA_EDGES}" 2>/dev/null || echo 0)

if [ "${N_EDGES}" -eq 0 ]; then
    log_warn "GFA edges file empty or missing (${GFA_EDGES})"
    log_warn "Skipping BP — copying Step 4 output directly"
    cp "${INPUT_TSV}" "${OUTPUT_TSV}"
    mark_done "step045_bp"
    log_info "Step 4.5 skipped (no GFA edges). Output = Step 4 classification."
    exit 0
fi

log_info "GFA edges: ${N_EDGES}"

# ── 转录组锚点检查 ────────────────────────────────────────────────────────────
ANCHORS_ARG=""
if [ -f "${ANCHORS_TSV}" ] && [ -s "${ANCHORS_TSV}" ]; then
    N_HIGH=$(grep -c "	high$" "${ANCHORS_TSV}" 2>/dev/null || echo 0)
    N_MED=$(grep -c "	medium$" "${ANCHORS_TSV}" 2>/dev/null || echo 0)
    log_info "Transcriptome anchors: ${N_HIGH} high, ${N_MED} medium"
    ANCHORS_ARG="--anchors ${ANCHORS_TSV} --anchor-boost ${BP_TRANSCRIPTOME_BOOST:-0.30}"
else
    log_warn "Transcriptome anchors not found at ${ANCHORS_TSV}"
    log_warn "Run Step 0 first to generate anchors. Proceeding without transcriptome injection."
fi

log_info "BP parameters:"
log_info "  Iterations:     ${BP_ITERATIONS}"
log_info "  Alpha:          ${BP_ALPHA}"
log_info "  Anchor thresh:  ${BP_ANCHOR_THRESHOLD}"
log_info "  Min overlap:    ${BP_MIN_OVERLAP} bp"
[ -n "${ANCHORS_ARG}" ] && log_info "  Anchor boost:   ${BP_TRANSCRIPTOME_BOOST:-0.30}"

if ! is_done "step045_bp"; then
    rm -f "${OUTPUT_TSV}"

    # shellcheck disable=SC2086
    "${PYTHON:-python3}" "${BP_SCRIPT}" \
        --classification "${INPUT_TSV}" \
        --edges          "${GFA_EDGES}" \
        --output         "${OUTPUT_TSV}" \
        --iterations     "${BP_ITERATIONS}" \
        --alpha          "${BP_ALPHA}" \
        --anchor-thresh  "${BP_ANCHOR_THRESHOLD}" \
        --min-overlap    "${BP_MIN_OVERLAP}" \
        --min-post       "${EM_MIN_POST}" \
        ${ANCHORS_ARG} \
        -v \
        2>&1 | tee "${DIR_LOGS}/step045_bp.log"

    mark_done "step045_bp"
else
    log_info "[skip] Belief Propagation already done"
fi

# ── 统计 ─────────────────────────────────────────────────────────────────────
N_TOTAL=$(grep -vc '^#' "${INPUT_TSV}"  2>/dev/null || echo 0)
N_OUT=$(grep -vc   '^#' "${OUTPUT_TSV}" 2>/dev/null || echo 0)
log_info "  Input rows:  ${N_TOTAL}"
log_info "  Output rows: ${N_OUT}"

CHANGED=$(grep "Bin label changed:" "${DIR_LOGS}/step045_bp.log" 2>/dev/null | tail -1 || echo "(see log)")
log_info "  ${CHANGED}"

N_ANCHOR_INJECTED=$(grep -E "High \(hap forced\):|High \(ambiguous\):|Medium \(boost\):" \
    "${DIR_LOGS}/step045_bp.log" 2>/dev/null | head -3 || true)
if [ -n "${N_ANCHOR_INJECTED}" ]; then
    log_info "  Transcriptome anchors injected:"
    echo "${N_ANCHOR_INJECTED}" | sed 's/^/    /'
fi

log_info "Step 4.5 completed. Output: ${OUTPUT_TSV}"
log_info "Next: run step_046_viterbi.sh"
