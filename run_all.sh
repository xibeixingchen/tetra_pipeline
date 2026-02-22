#!/bin/bash
# ==============================================================================
# TetraPhase 一键运行入口 (8步 + 断点续跑)
#
# 用法:
#   bash run_all.sh                  从头运行（自动跳过已完成步骤）
#   bash run_all.sh --from 3         从Step 3开始
#   bash run_all.sh --only 2         只运行Step 2
#   bash run_all.sh --list           查看所有checkpoint完成情况
#   bash run_all.sh --reset 2        清除Step 2的checkpoint（强制重跑Step 2）
#   bash run_all.sh --reset all      清除全部checkpoint（从头重跑）
# ==============================================================================
set -e
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

FROM_STEP=1; ONLY_STEP=""; DO_LIST=false; RESET_STEP=""

while [[ $# -gt 0 ]]; do
    case $1 in
        --from)   FROM_STEP="$2";  shift 2 ;;
        --only)   ONLY_STEP="$2";  shift 2 ;;
        --list)   DO_LIST=true;    shift   ;;
        --reset)  RESET_STEP="$2"; shift 2 ;;
        -h|--help)
            grep "^#   " "$0" | sed 's/^#   /  /'
            echo ""
            echo "  Steps: 1=hificcl 2=phasing 3=kmers 4=classify"
            echo "         5=extract 6=scaffold 7=purge 8=final_qc"
            exit 0 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

init_dirs

if ${DO_LIST}; then
    list_checkpoints
    exit 0
fi

if [ -n "${RESET_STEP}" ]; then
    if [ "${RESET_STEP}" == "all" ]; then
        log_info "Clearing ALL checkpoints..."
        rm -rf "${CHECKPOINT_DIR}"
        log_info "Done. Run: bash run_all.sh"
    else
        log_info "Clearing Step ${RESET_STEP} checkpoints..."
        find "${CHECKPOINT_DIR}" -name "step${RESET_STEP}_*.done" -delete 2>/dev/null || true
        log_info "Cleared. Run: bash run_all.sh --from ${RESET_STEP}"
    fi
    exit 0
fi

log_step "TetraPhase pipeline"
log_info "WORKDIR:   ${WORKDIR}"
[ -n "${ONLY_STEP}" ] && log_info "Only step: ${ONLY_STEP}" || log_info "From step: ${FROM_STEP}"

START=$(date +%s)

run_step() {
    local N="$1"
    [ -n "${ONLY_STEP}" ] && [ "${N}" -ne "${ONLY_STEP}" ] && return 0
    [ -z "${ONLY_STEP}" ] && [ "${N}" -lt "${FROM_STEP}" ]  && return 0
    SCRIPT=$(ls "${SCRIPT_DIR}/scripts/step_0${N}_"*.sh 2>/dev/null | head -1)
    [ -z "${SCRIPT}" ] && { log_error "Script not found for Step ${N}"; exit 1; }
    log_step "▶ Step ${N}: $(basename ${SCRIPT})"
    T0=$(date +%s)
    bash "${SCRIPT}"
    T1=$(date +%s); DT=$((T1-T0))
    log_info "Step ${N} done in $((DT/3600))h $(((DT%3600)/60))m $((DT%60))s"
}

run_step 1
run_step 2
run_step 3
run_step 4
run_step 5
run_step 6
run_step 7
run_step 8

ELAPSED=$(( $(date +%s) - START ))
log_step "✓ Pipeline complete — Total: $((ELAPSED/3600))h $(((ELAPSED%3600)/60))m $((ELAPSED%60))s"
log_info "Final assemblies: ${DIR_08_FINAL}/genomes/"
