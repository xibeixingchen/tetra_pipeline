#!/bin/bash
# ==============================================================================
# Step 1: HiFiCCL 染色体分组 + hifiasm 组装
#
# Checkpoints:
#   step1_reads_convert          reads -> FASTA
#   step1_hificcl                HiFiCCL 主程序
#   step1_unitigs_${CHR}         每条染色体提取unitigs (8个)
#   step1_merge_unitigs          合并所有unitigs
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 1: HiFiCCL chromosome binning and assembly"
init_dirs

[ ! -f "${HIFI_READS}" ]  && { log_error "HiFi reads not found: ${HIFI_READS}"; exit 1; }
[ ! -f "${REFERENCE}" ]   && { log_error "Reference not found: ${REFERENCE}"; exit 1; }
command -v "${HIFIASM}" &>/dev/null || { log_error "hifiasm not found"; exit 1; }

# --- 1. reads -> FASTA -------------------------------------------------------
FASTA_READS="${DIR_01_HIFICCL}/reads.fasta"

if ! is_done "step1_reads_convert"; then
    log_info "Converting reads to FASTA..."
    rm -f "${FASTA_READS}"
    if [[ "${HIFI_READS}" == *.gz ]]; then
        FIRST_CHAR=$(gunzip -c "${HIFI_READS}" | head -c 1)
        if [ "${FIRST_CHAR}" == ">" ]; then
            gunzip -c "${HIFI_READS}" > "${FASTA_READS}"
        else
            gunzip -c "${HIFI_READS}" | ${SEQKIT} fq2fa -j ${THREADS} -o "${FASTA_READS}"
        fi
    else
        ${SEQKIT} fq2fa "${HIFI_READS}" -j ${THREADS} -o "${FASTA_READS}"
    fi
    log_info "FASTA ready: ${FASTA_READS}"
    mark_done "step1_reads_convert"
else
    log_info "[skip] reads already converted"
fi

# --- 2. HiFiCCL --------------------------------------------------------------
HIFICCL_OUTPUT_DIR="${DIR_01_HIFICCL}/hificcl_output"

if ! is_done "step1_hificcl"; then
    log_info "Running HiFiCCL (many hours, log -> ${DIR_LOGS}/hificcl.log)..."
    mkdir -p "${HIFICCL_OUTPUT_DIR}"
    ${PYTHON} ${HIFICCL} \
        -f "${FASTA_READS}" \
        -t ${THREADS} \
        -a hifiasm \
        --hifiasmoption "--n-hap ${PLOIDY} --hom-cov auto" \
        -p tetra_alfalfa \
        -o "${HIFICCL_OUTPUT_DIR}" \
        -m n \
        -r "${REFERENCE}" \
        2>&1 | tee "${DIR_LOGS}/hificcl.log"
    mark_done "step1_hificcl"
else
    log_info "[skip] HiFiCCL already done"
fi

# --- 3. Extract unitigs per chromosome (each independent) --------------------
log_info "Extracting unitigs from GFA files..."
for CHR in ${CHROMOSOMES}; do
    TAG="step1_unitigs_${CHR}"
    UTG_FASTA="${DIR_01_HIFICCL}/unitigs/${CHR}_unitigs.fasta"

    if is_done "${TAG}"; then
        N=$(grep -c "^>" "${UTG_FASTA}" 2>/dev/null || echo "?")
        log_info "  [skip] ${CHR}: ${N} unitigs"; continue
    fi

    CHR_DIR="${HIFICCL_OUTPUT_DIR}/${CHR}"
    [ ! -d "${CHR_DIR}" ] && CHR_DIR="${HIFICCL_OUTPUT_DIR}/$(echo ${CHR} | sed 's/c/C/')"
    [ ! -d "${CHR_DIR}" ] && { log_warn "  Dir not found for ${CHR}"; continue; }

    UTG_GFA=$(find "${CHR_DIR}" -name "*.p_utg.gfa" 2>/dev/null | head -1)
    [ -z "${UTG_GFA}" ] && { log_warn "  No GFA for ${CHR}"; continue; }

    rm -f "${UTG_FASTA}"
    awk '/^S/{print ">"$2"\n"$3}' "${UTG_GFA}" > "${UTG_FASTA}"
    N=$(grep -c "^>" "${UTG_FASTA}" || echo 0)
    log_info "  ${CHR}: ${N} unitigs"
    mark_done "${TAG}"
done

# --- 4. Merge all unitigs ----------------------------------------------------
ALL_UNITIGS="${DIR_01_HIFICCL}/unitigs/all_unitigs.fasta"
if ! is_done "step1_merge_unitigs"; then
    log_info "Merging all unitigs..."
    rm -f "${ALL_UNITIGS}"
    cat "${DIR_01_HIFICCL}"/unitigs/chr*_unitigs.fasta > "${ALL_UNITIGS}"
    TOTAL=$(grep -c "^>" "${ALL_UNITIGS}" || echo 0)
    log_info "Total unitigs: ${TOTAL}"
    mark_done "step1_merge_unitigs"
else
    log_info "[skip] all_unitigs already merged"
fi

log_info "Step 1 completed. Output: ${DIR_01_HIFICCL}/unitigs/"
echo "Next: run step_02_phasing.sh"
