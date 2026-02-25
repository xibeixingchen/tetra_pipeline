#!/bin/bash
# ==============================================================================
# Step 5: T2T Anchored Extraction  (TetraPhase v4.1)
#
# v4.1 changes vs v4:
#   - 优先读取 viterbi_paths.tsv（Step 4.6 Viterbi 路径线程化输出）
#   - 回退顺序: viterbi_paths.tsv → bp_classification.tsv → unitig_classification.tsv
#   - viterbi_paths.tsv 的格式：unitig_id  assigned_haps  n_copies  confidence  chr_id  t2t_start
#     assigned_haps 为逗号分隔的单倍型列表（H1,H2 or H1 etc.）
#
# Checkpoints:
#   step5_extraction
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.."; pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 5: T2T Anchored Extraction (v4.1)"

ALL_UNITIGS="${DIR_01_HIFICCL}/unitigs/all_unitigs.fasta"
DOSAGE_TYPE="${DIR_015_DOSAGE}/unitig_dosage_type.txt"

# v4.1: 优先读取 Viterbi 路径
VITERBI_TSV="${DIR_04_CLASSIFICATION}/viterbi_paths.tsv"
BP_TSV="${DIR_04_CLASSIFICATION}/bp_classification.tsv"
EM_TSV="${DIR_04_CLASSIFICATION}/unitig_classification.tsv"
ASSIGNED_TSV="${DIR_04_CLASSIFICATION}/t2t_assignment.tsv"
PAF_FILE="${DIR_04_CLASSIFICATION}/unitigs_vs_t2t.paf"

[ ! -f "${ALL_UNITIGS}" ] && { log_error "all_unitigs.fasta not found"; exit 1; }
[ ! -f "${DOSAGE_TYPE}" ] && { log_error "unitig_dosage_type.txt not found (run Step 1.5)"; exit 1; }

# ── 选择分类文件 ──────────────────────────────────────────────────────────────
USE_VITERBI=false
if [ -f "${VITERBI_TSV}" ] && [ -s "${VITERBI_TSV}" ]; then
    N_VIT=$(grep -vc '^#' "${VITERBI_TSV}" 2>/dev/null || echo 0)
    if [ "${N_VIT}" -gt 0 ]; then
        log_info "Using Viterbi paths (Step 4.6): ${VITERBI_TSV} (${N_VIT} unitigs)"
        USE_VITERBI=true
    fi
fi

if [ "${USE_VITERBI}" == "false" ]; then
    if [ -f "${BP_TSV}" ] && [ -s "${BP_TSV}" ]; then
        CLASSIF_TSV="${BP_TSV}"
        log_warn "Viterbi paths not found — falling back to BP classification: ${BP_TSV}"
    elif [ -f "${EM_TSV}" ] && [ -s "${EM_TSV}" ]; then
        CLASSIF_TSV="${EM_TSV}"
        log_warn "BP classification not found — falling back to EM output: ${EM_TSV}"
    else
        log_error "No classification TSV found (run Steps 4, 4.5, 4.6)"
        exit 1
    fi
fi

if ! is_done "step5_extraction"; then

    # ── T2T PAF（供 fusion_assign_t2t.py 用，Viterbi 模式下仍需） ─────────────
    if [ ! -f "${PAF_FILE}" ] || [ ! -s "${PAF_FILE}" ]; then
        log_info "Mapping unitigs to T2T reference (minimap2 asm5)..."
        "${MINIMAP2}" -x asm5 -t "${THREADS}" \
            "${REFERENCE}" "${ALL_UNITIGS}" \
            > "${PAF_FILE}" \
            2> "${DIR_LOGS}/step5_minimap2.log"
        N_PAF=$(wc -l < "${PAF_FILE}" || echo 0)
        log_info "  ${N_PAF} alignments"
    else
        log_info "[skip] PAF exists: ${PAF_FILE}"
    fi

    # ── 生成 t2t_assignment.tsv ───────────────────────────────────────────────
    if [ "${USE_VITERBI}" == "true" ]; then
        # viterbi_paths.tsv 格式直接转换为 t2t_assignment.tsv 格式
        # 输入:  unitig_id  assigned_haps  n_copies  confidence  chr_id  t2t_start
        # 输出:  #unitig  haplotype  decision_basis
        log_info "Converting Viterbi paths to assignment TSV..."
        {
            echo "#unitig	haplotype	decision_basis"
            grep -v '^#' "${VITERBI_TSV}" | awk -F'\t' '
            {
                unitig=$1; haps=$2; n_copies=$3; conf=$4; chr=$5
                split(haps, harr, ",")
                for (i in harr) {
                    h = harr[i]
                    gsub(/^[ \t]+|[ \t]+$/, "", h)
                    if (h != "")
                        print unitig "\t" h "\tviterbi_path_" chr "_conf" conf
                }
            }'
        } > "${ASSIGNED_TSV}"

        N_ROWS=$(grep -vc '^#' "${ASSIGNED_TSV}" 2>/dev/null || echo 0)
        log_info "  ${N_ROWS} assignment rows from Viterbi paths"
    else
        # 回退到 fusion_assign_t2t.py（v4 流程）
        log_info "Running fusion assignment (BP posteriors)..."
        "${PYTHON:-python3}" "${SCRIPT_DIR}/python/fusion_assign_t2t.py" \
            --paf            "${PAF_FILE}" \
            --classification "${CLASSIF_TSV}" \
            --dosage         "${DOSAGE_TYPE}" \
            --output         "${ASSIGNED_TSV}" \
            2>&1 | tee "${DIR_LOGS}/step5_fusion_assign.log"
    fi

    # ── 提取每条单倍型 FASTA ──────────────────────────────────────────────────
    for HAP in H1 H2 H3 H4; do
        OUT_FA="${DIR_05_HAPLOTYPES}/${HAP}/${HAP}_unitigs.fasta"
        LIST="${DIR_05_HAPLOTYPES}/${HAP}/${HAP}_list.txt"
        mkdir -p "${DIR_05_HAPLOTYPES}/${HAP}"
        log_info "Extracting ${HAP} sequences..."

        awk -v h="${HAP}" 'NR>1 && $2==h {print $1}' "${ASSIGNED_TSV}" | sort -u > "${LIST}"
        N=$(wc -l < "${LIST}" || echo 0)
        log_info "  ${HAP}: ${N} unitigs selected"

        "${SEQKIT}" grep -f "${LIST}" "${ALL_UNITIGS}" > "${OUT_FA}"
        "${SAMTOOLS}" faidx "${OUT_FA}"
        SIZE=$("${SEQKIT}" stats -T "${OUT_FA}" 2>/dev/null | tail -1 | awk -F'\t' '{print $5}' || echo "?")
        log_info "  ${HAP}: ${SIZE} bp total"
    done

    mark_done "step5_extraction"
    log_info "Step 5 completed. Next: run step_06_scaffolding.sh"
else
    log_info "[skip] Step 5 already done."
fi
