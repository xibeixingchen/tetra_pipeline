#!/bin/bash
# ==============================================================================
# Step 4: Unitig 分类
#
# Checkpoints:
#   step4_classify       主分类
#   step4_split_ids      拆分ID列表
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 4: Unitig classification"

ALL_UNITIGS="${DIR_01_HIFICCL}/unitigs/all_unitigs.fasta"
RESULT_TSV="${DIR_04_CLASSIFICATION}/unitig_classification.tsv"
CLASSIFY_SCRIPT="${PYTHON_DIR}/classify_unitigs_tetra.py"

[ ! -f "${ALL_UNITIGS}" ]     && { log_error "all_unitigs.fasta not found"; exit 1; }
[ ! -f "${CLASSIFY_SCRIPT}" ] && { log_error "classify script not found: ${CLASSIFY_SCRIPT}"; exit 1; }
for H in 1 2 3 4; do
    [ ! -f "${DIR_03_KMERS}/dumps/H${H}_specific.txt" ] && \
        { log_error "H${H}_specific.txt not found"; exit 1; }
done

if ! is_done "step4_classify"; then
    log_info "Running classification (threads=${THREADS})..."
    rm -f "${RESULT_TSV}"
    ${PYTHON} "${CLASSIFY_SCRIPT}" \
        "${ALL_UNITIGS}" \
        "${DIR_03_KMERS}/dumps/H1_specific.txt" \
        "${DIR_03_KMERS}/dumps/H2_specific.txt" \
        "${DIR_03_KMERS}/dumps/H3_specific.txt" \
        "${DIR_03_KMERS}/dumps/H4_specific.txt" \
        -k "${KMER_SIZE}" \
        --min-hits "${MIN_KMER_HITS}" \
        --ratio-threshold "${RATIO_THRESHOLD}" \
        -t "${THREADS}" \
        -v \
        -o "${RESULT_TSV}" \
        2>&1 | tee "${DIR_LOGS}/classify.log"
    mark_done "step4_classify"
else
    log_info "[skip] classification done"
fi

# Summary
log_info "Classification summary:"
grep -v "^#" "${RESULT_TSV}" | awk -F'\t' '
    NR>0 {bin[$3]++; bp[$3]+=$2}
    END {
        total_n=0
        for(b in bin) total_n+=bin[b]
        printf "%-25s %8s %15s %8s\n","Bin","Count","Total_bp","Pct"
        printf "%s\n","-------------------------------------------------------"
        for(b in bin)
            printf "%-25s %8d %15d %7.1f%%\n",b,bin[b],bp[b],100*bin[b]/total_n
    }
' | sort

if ! is_done "step4_split_ids"; then
    log_info "Writing per-haplotype ID lists..."
    for HAP in H1 H2 H3 H4; do
        grep -v "^#" "${RESULT_TSV}" | awk -F'\t' -v h="${HAP}" '$3==h{print $1}' \
            > "${DIR_04_CLASSIFICATION}/${HAP}_unitig_ids.txt"
        N=$(wc -l < "${DIR_04_CLASSIFICATION}/${HAP}_unitig_ids.txt")
        log_info "  ${HAP}: ${N} exclusive"
    done
    grep -v "^#" "${RESULT_TSV}" | awk -F'\t' '$3~/^shared/{print $1}' \
        > "${DIR_04_CLASSIFICATION}/shared_unitig_ids.txt"
    N_SH=$(wc -l < "${DIR_04_CLASSIFICATION}/shared_unitig_ids.txt")
    log_info "  shared: ${N_SH}"
    mark_done "step4_split_ids"
else
    log_info "[skip] ID lists"
fi

log_info "Step 4 completed. Next: run step_05_extract_haplotypes.sh"
