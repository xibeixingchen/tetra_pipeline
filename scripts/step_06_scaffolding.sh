#!/bin/bash
# ==============================================================================
# Step 6: RagTag scaffolding
#
# Checkpoints:
#   step6_scaffold_${HAP}    4个
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 6: RagTag scaffolding"
command -v "${RAGTAG}" &>/dev/null || { log_error "ragtag.py not found"; exit 1; }

for HAP in H1 H2 H3 H4; do
    TAG="step6_scaffold_${HAP}"
    IN_FA="${DIR_05_HAPLOTYPES}/${HAP}/${HAP}_unitigs.fasta"
    OUT_DIR="${DIR_06_SCAFFOLDING}/${HAP}"
    SCAFFOLD_FA="${OUT_DIR}/ragtag.scaffold.fasta"

    if is_done "${TAG}"; then
        N=$(grep -c "^>" "${SCAFFOLD_FA}" 2>/dev/null || echo "?")
        log_info "[skip] ${HAP}: ${N} seqs"; continue
    fi
    [ ! -f "${IN_FA}" ] && { log_warn "${IN_FA} not found, skipping ${HAP}"; continue; }

    log_info "Scaffolding ${HAP}..."
    rm -rf "${OUT_DIR}"; mkdir -p "${OUT_DIR}"
    
    # 加入 -r (不打断现有的contigs) 和 -C (保留未挂载的unplaced序列)
    ${RAGTAG} scaffold \
        -u -r -C -t "${THREADS}" \
        -o "${OUT_DIR}" \
        "${REFERENCE}" "${IN_FA}" \
        > "${DIR_LOGS}/ragtag_${HAP}.log" 2>&1

    if [ -f "${SCAFFOLD_FA}" ]; then
        N=$(grep -c "^>" "${SCAFFOLD_FA}" || echo 0)
        SIZE=$(${SEQKIT} stats -T "${SCAFFOLD_FA}" 2>/dev/null | tail -1 | awk -F'\t' '{print $5}' || echo "?")
        log_info "  ${HAP}: ${N} seqs, ${SIZE} bp"
        mark_done "${TAG}"
    else
        log_error "  ${HAP}: ragtag output missing!"; exit 1
    fi
done

log_info "Step 6 completed. Next: run step_07_soft_purge.sh"