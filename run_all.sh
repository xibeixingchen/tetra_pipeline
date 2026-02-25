#!/bin/bash
# ==============================================================================
# TetraPhase v4.1 — Pipeline Entry Point
#
# 同源四倍体苜蓿基因组分相组装流水线。
#
# v4.1 新增 (vs v4):
#   Step 0   — 转录组预处理 (GMAP → anchors + protein)
#   Step 4.5 — GFA BP + 转录组锚点注入 (高置信锁定 + 中置信 boost)
#   Step 4.6 — Viterbi 路径线程化 (4轮迭代 DP)
#   Step 5   — 优先读取 viterbi_paths.tsv
#   Step 6.5 — 三重证据诊断 (BUSCO矩阵 + MCScanX + 跨单倍型PAF)
#   Step 7   — 四倍体 BUSCO 矩阵仲裁 + 软去冗余
#
# Step 顺序:
#   0 → 1 → 015 → 2 → 3 → 4 → 045 → 046 → 5 → 6 → 065 → 7 → 8
#
# Usage:
#   bash run_all.sh                      从头运行（跳过已完成步骤）
#   bash run_all.sh --from 4             从 Step 4 开始
#   bash run_all.sh --from 045           从 Step 4.5 开始
#   bash run_all.sh --only 065           只运行 Step 6.5
#   bash run_all.sh --list               列出已完成的 checkpoint
#   bash run_all.sh --reset 046          清除 Step 4.6 checkpoint
#   bash run_all.sh --reset all          全部重置
#   bash run_all.sh -h                   显示帮助
#
# Step ID 速查:
#   0    转录组预处理 (GMAP + extract_anchor_genes.py)      ← v4.1 新增
#   1    HiFiCCL 分组 + hifiasm 组装 + GFA 解析
#   015  Dosage 分析 (自动检测 BASE_VALUE) ★ 检查直方图 ★
#   2    参考基因组比对 + FreeBayes + WhatsHap 分相
#   3    单倍型特异性 k-mer 提取 (KMC)
#   4    EM 软分类 (k-mer + depth prior → posterior)
#   045  GFA BP + 转录组锚点注入                            ← v4.1 升级
#   046  Viterbi 路径线程化 (4 轮迭代 DP)                  ← v4.1 新增
#   5    T2T 锚定单倍型提取 (优先读取 viterbi_paths.tsv)    ← v4.1 升级
#   6    RagTag 脚手架
#   065  三重证据诊断反馈层                                  ← v4.1 新增
#   7    四倍体 BUSCO 矩阵仲裁 + 软去冗余                   ← v4.1 升级
#   8    最终 QC
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

# ==============================================================================
# 参数解析
# ==============================================================================
FROM_STEP="0"
ONLY_STEP=""
DO_LIST=false
RESET_STEP=""

while [[ $# -gt 0 ]]; do
    case $1 in
        --from)   FROM_STEP="$2";  shift 2 ;;
        --only)   ONLY_STEP="$2";  shift 2 ;;
        --list)   DO_LIST=true;    shift   ;;
        --reset)  RESET_STEP="$2"; shift 2 ;;
        -h|--help)
            # 从本文件头部提取 Usage 块
            awk '/^# Usage:/,/^# Step ID 速查:/{
                if (/^# Step ID 速查:/) exit
                sub(/^# ?/, "  ")
                print
            }' "$0"
            exit 0 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

init_dirs

# 列出 checkpoint
if ${DO_LIST}; then
    list_checkpoints
    exit 0
fi

# 重置 checkpoint
if [ -n "${RESET_STEP}" ]; then
    if [ "${RESET_STEP}" == "all" ]; then
        log_info "Clearing ALL checkpoints..."
        rm -rf "${CHECKPOINT_DIR}"
    else
        log_info "Clearing Step ${RESET_STEP} checkpoints..."
        find "${CHECKPOINT_DIR}" -name "step${RESET_STEP}_*.done" -delete 2>/dev/null || true
    fi
    log_info "Done."
    exit 0
fi

# ==============================================================================
# Step 顺序映射（数字键用于比较）
# ==============================================================================
step_order() {
    case "$1" in
        "0")   echo 0   ;;
        "1")   echo 100 ;;
        "015") echo 115 ;;
        "2")   echo 200 ;;
        "3")   echo 300 ;;
        "4")   echo 400 ;;
        "045") echo 450 ;;
        "046") echo 460 ;;
        "5")   echo 500 ;;
        "6")   echo 600 ;;
        "065") echo 650 ;;
        "7")   echo 700 ;;
        "8")   echo 800 ;;
        *)     echo 999 ;;
    esac
}

ALL_STEPS=("0" "1" "015" "2" "3" "4" "045" "046" "5" "6" "065" "7" "8")

from_order=$(step_order "${FROM_STEP}")
only_order=""
[ -n "${ONLY_STEP}" ] && only_order=$(step_order "${ONLY_STEP}")

# Step ID → 脚本文件映射
step_script() {
    case "$1" in
        "0")   echo "${SCRIPT_DIR}/scripts/step_0_transcriptome.sh"         ;;
        "1")   echo "${SCRIPT_DIR}/scripts/step_01_hificcl.sh"              ;;
        "015") echo "${SCRIPT_DIR}/scripts/step_015_dosage.sh"              ;;
        "2")   echo "${SCRIPT_DIR}/scripts/step_02_phasing.sh"              ;;
        "3")   echo "${SCRIPT_DIR}/scripts/step_03_kmer_extraction.sh"      ;;
        "4")   echo "${SCRIPT_DIR}/scripts/step_04_classification.sh"       ;;
        "045") echo "${SCRIPT_DIR}/scripts/step_045_belief_prop.sh"         ;;
        "046") echo "${SCRIPT_DIR}/scripts/step_046_viterbi.sh"             ;;
        "5")   echo "${SCRIPT_DIR}/scripts/step_05_extract_haplotypes_t2t.sh" ;;
        "6")   echo "${SCRIPT_DIR}/scripts/step_06_scaffolding.sh"          ;;
        "065") echo "${SCRIPT_DIR}/scripts/step_065_diagnosis.sh"           ;;
        "7")   echo "${SCRIPT_DIR}/scripts/step_07_purge.sh"                ;;
        "8")   echo "${SCRIPT_DIR}/scripts/step_08_final_qc.sh"             ;;
        *)     echo "" ;;
    esac
}

# ==============================================================================
# 主循环
# ==============================================================================
log_step "TetraPhase v4.1 Pipeline"
log_info "WORKDIR: ${WORKDIR}"
if [ -n "${ONLY_STEP}" ]; then
    log_info "Running only step: ${ONLY_STEP}"
else
    log_info "Running from step: ${FROM_STEP}"
fi

# 打印关键配置摘要
echo ""
log_info "Key configuration:"
log_info "  THREADS=${THREADS}  PLOIDY=${PLOIDY}  KMER_SIZE=${KMER_SIZE}"
log_info "  BASE_VALUE=${BASE_VALUE} (auto-detected in Step 1.5)"
log_info "  TRANSCRIPTOME_CDS=${TRANSCRIPTOME_CDS:-NOT SET}"
log_info "  STEP65_AUTO_RERUN=${STEP65_AUTO_RERUN:-false}"
echo ""

START=$(date +%s)

for STEP in "${ALL_STEPS[@]}"; do
    order=$(step_order "${STEP}")

    # 过滤：--only 或 --from 逻辑
    if [ -n "${only_order}" ]; then
        [ "${order}" -ne "${only_order}" ] && continue
    else
        [ "${order}" -lt "${from_order}" ] && continue
    fi

    SCRIPT=$(step_script "${STEP}")
    if [ -z "${SCRIPT}" ]; then
        log_error "No script mapped for step ${STEP}"
        exit 1
    fi
    if [ ! -f "${SCRIPT}" ]; then
        log_error "Script not found: ${SCRIPT}"
        exit 1
    fi

    log_step "▶ Step ${STEP}: $(basename "${SCRIPT}")"

    T0=$(date +%s)
    bash "${SCRIPT}"
    T1=$(date +%s)
    DT=$((T1 - T0))
    log_info "Step ${STEP} done in $((DT/3600))h $(((DT%3600)/60))m $((DT%60))s"

    # ── Step 0 完成后提示 ─────────────────────────────────────────────────────
    if [ "${STEP}" == "0" ]; then
        ANCHORS="${DIR_00_TRANSCRIPTOME}/anchors/transcriptome_anchors.tsv"
        if [ -f "${ANCHORS}" ]; then
            N_HIGH=$(grep -c $'\thigh$' "${ANCHORS}" 2>/dev/null || echo 0)
            N_MED=$(grep  -c $'\tmedium$' "${ANCHORS}" 2>/dev/null || echo 0)
            echo ""
            log_info "★ Transcriptome anchors ready: ${N_HIGH} high, ${N_MED} medium"
            log_info "  These will be injected in Step 4.5 (BP anchor injection)"
            echo ""
        fi
    fi

    # ── Step 1.5 完成后等待用户确认深度直方图 ─────────────────────────────────
    if [ "${STEP}" == "015" ] && [ -t 0 ]; then
        USED_BASE=$(cat "${DIR_015_DOSAGE}/auto_base_value.txt" 2>/dev/null || echo "?")
        echo ""
        echo "  ★ Step 1.5 done. Auto-detected BASE_VALUE = ${USED_BASE}X ★"
        echo "  Inspect: ${DIR_015_DOSAGE}/plots/depth_histogram.png"
        echo "  If wrong: bash run_all.sh --reset 015"
        echo ""
        read -rp "  Press Enter to continue with Step 2 (Phasing)..." _
    fi

    # ── Step 4.5 完成后打印 BP 质量摘要 ──────────────────────────────────────
    if [ "${STEP}" == "045" ]; then
        BP_LOG="${DIR_LOGS}/step045_bp.log"
        if [ -f "${BP_LOG}" ]; then
            echo ""
            grep -E "(Bin label changed|Mean confidence|High \(hap forced\)|Medium \(boost\))" \
                "${BP_LOG}" | tail -5 | sed 's/^/  /' || true
            echo ""
        fi
    fi

    # ── Step 4.6 完成后打印 Viterbi 摘要 ─────────────────────────────────────
    if [ "${STEP}" == "046" ]; then
        VIT_TSV="${DIR_04_CLASSIFICATION}/viterbi_paths.tsv"
        if [ -f "${VIT_TSV}" ]; then
            echo ""
            TOTAL=$(grep -vc '^#' "${VIT_TSV}" 2>/dev/null || echo 0)
            log_info "  Viterbi paths: ${TOTAL} unitigs assigned"
            for HAP in H1 H2 H3 H4; do
                N=$(grep -v '^#' "${VIT_TSV}" | awk -F'\t' -v h="${HAP}" \
                    '$2 ~ h {c++} END {print c+0}')
                log_info "    ${HAP}: ${N}"
            done
            echo ""
        fi
    fi

    # ── Step 6.5 完成后显示约束摘要 ──────────────────────────────────────────
    if [ "${STEP}" == "065" ]; then
        REPORT="${DIR_065_DIAGNOSIS}/diagnosis_report.txt"
        CONSTRAINTS="${DIR_065_DIAGNOSIS}/constraints/viterbi_constraints.tsv"
        if [ -f "${REPORT}" ]; then
            echo ""
            grep -A 8 "=== Summary ===" "${REPORT}" 2>/dev/null | sed 's/^/  /' || true
            echo ""
        fi
        if [ -f "${CONSTRAINTS}" ]; then
            N_HIGH=$(grep -v '^#' "${CONSTRAINTS}" | awk -F'\t' '$4=="high"' | wc -l || echo 0)
            if [ "${N_HIGH}" -gt 0 ] && [ "${STEP65_AUTO_RERUN:-false}" == "false" ]; then
                echo ""
                log_warn "  ★ ${N_HIGH} HIGH confidence constraints found."
                log_warn "    To auto-correct: set STEP65_AUTO_RERUN=true and re-run --only 065"
                echo ""
            fi
        fi
    fi

done

# ==============================================================================
# 完成摘要
# ==============================================================================
ELAPSED=$(( $(date +%s) - START ))
log_step "✓ TetraPhase v4.1 Pipeline Complete"
log_info "Elapsed: $((ELAPSED/3600))h $(((ELAPSED%3600)/60))m $((ELAPSED%60))s"
echo ""
log_info "Final assemblies: ${DIR_08_FINAL}/genomes/"
echo ""
log_info "v4.1 Target Metrics:"
log_info "  shared_all ratio (Viterbi):    < 12%  (was 10-20% in v4)"
log_info "  BUSCO Complete per haplotype:  > 97%  (was >95% in v4)"
log_info "  BUSCO within-hap Duplicated:   < 0.5% (was 1-3% in v4)"
log_info "  MCScanX collinearity breaks:   < 5/chr (new in v4.1)"
echo ""
log_info "Final Report: ${DIR_08_FINAL}/FINAL_REPORT.txt"
