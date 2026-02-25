#!/bin/bash
# ==============================================================================
# Step 4: Unitig classification  (TetraPhase v4 — EM soft classification)
#
# v4 changes vs v3:
#   - Passes --gfa-nodes to classify_unitigs_tetra.py so that the
#     depth dp-tag from GFA is used as a Bayesian prior on copy number.
#   - BASE_VALUE is read from Step 1.5 auto_base_value.txt (auto-detected).
#   - Output TSV now includes H1_post…H4_post, n_copies, em_confidence.
#   - Step 5 will consume the bp_classification.tsv from Step 4.5 (BP),
#     not this TSV directly — but this is the starting point.
#
# Checkpoints:
#   step4_classify      EM soft classification
#   step4_split_ids     per-haplotype ID lists (from EM output, pre-BP)
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 4: Unitig Classification (EM soft)"

ALL_UNITIGS="${DIR_01_HIFICCL}/unitigs/all_unitigs.fasta"
RESULT_TSV="${DIR_04_CLASSIFICATION}/unitig_classification.tsv"
CLASSIFY_SCRIPT="${PYTHON_DIR}/classify_unitigs_tetra.py"
GFA_NODES="${DIR_01_HIFICCL}/gfa_nodes.tsv"

# Read auto-detected BASE_VALUE from Step 1.5
AUTO_BASE_FILE="${DIR_015_DOSAGE}/auto_base_value.txt"
if [ -f "${AUTO_BASE_FILE}" ]; then
    DETECTED_BASE=$(cat "${AUTO_BASE_FILE}")
    log_info "Using auto-detected BASE_VALUE = ${DETECTED_BASE}X"
else
    DETECTED_BASE="${BASE_VALUE}"
    log_warn "auto_base_value.txt not found; using config BASE_VALUE = ${BASE_VALUE}X"
fi

[ ! -f "${ALL_UNITIGS}" ]     && { log_error "all_unitigs.fasta not found"; exit 1; }
[ ! -f "${CLASSIFY_SCRIPT}" ] && { log_error "classify script not found"; exit 1; }
for H in 1 2 3 4; do
    [ ! -f "${DIR_03_KMERS}/dumps/H${H}_specific.txt" ] && \
        { log_error "H${H}_specific.txt not found"; exit 1; }
done

# Check GFA nodes (optional — provides depth per unitig for EM)
GFA_NODES_ARG=""
if [ -f "${GFA_NODES}" ] && [ -s "${GFA_NODES}" ]; then
    N_GFA=$(grep -vc '^#' "${GFA_NODES}" 2>/dev/null || echo 0)
    if [ "${N_GFA}" -gt 0 ]; then
        log_info "GFA nodes found (${N_GFA} unitigs with dp depth) → enabling depth prior"
        GFA_NODES_ARG="--gfa-nodes ${GFA_NODES} --base-value ${DETECTED_BASE} --depth-prior-weight ${EM_DEPTH_PRIOR_WEIGHT}"
    else
        log_warn "GFA nodes file is empty — running without depth prior (k-mer only)"
    fi
else
    log_warn "${GFA_NODES} not found — running without depth prior (k-mer only)"
fi

if ! is_done "step4_classify"; then
    log_info "Running EM classification (threads=${THREADS})..."
    rm -f "${RESULT_TSV}"
    ${PYTHON:-python3} "${CLASSIFY_SCRIPT}" \
        "${ALL_UNITIGS}" \
        "${DIR_03_KMERS}/dumps/H1_specific.txt" \
        "${DIR_03_KMERS}/dumps/H2_specific.txt" \
        "${DIR_03_KMERS}/dumps/H3_specific.txt" \
        "${DIR_03_KMERS}/dumps/H4_specific.txt" \
        -k "${KMER_SIZE}" \
        --min-hits "${MIN_KMER_HITS}" \
        --min-post "${EM_MIN_POST}" \
        ${GFA_NODES_ARG} \
        -t "${THREADS}" \
        -v \
        -o "${RESULT_TSV}" \
        2>&1 | tee "${DIR_LOGS}/step4_classify.log"
    mark_done "step4_classify"
else
    log_info "[skip] EM classification done"
fi

# Summary
log_info "Classification summary (EM posteriors, pre-BP):"
grep -v '^#' "${RESULT_TSV}" | awk -F'\t' '
    NR>0 { bin[$3]++; bp[$3]+=$2 }
    END {
        total_n = 0
        for (b in bin) total_n += bin[b]
        printf "%-27s %8s %15s %8s\n","Bin","Count","Total_bp","Pct"
        printf "%s\n","------------------------------------------------------"
        for (b in bin)
            printf "%-27s %8d %15d %7.1f%%\n",b,bin[b],bp[b],100*bin[b]/total_n
    }' | sort

# Write per-haplotype ID lists (useful for debugging; Step 5 uses bp_classification.tsv)
if ! is_done "step4_split_ids"; then
    log_info "Writing per-haplotype ID lists (EM output, before BP)..."
    for HAP in H1 H2 H3 H4; do
        grep -v '^#' "${RESULT_TSV}" | awk -F'\t' -v h="${HAP}" '$3==h{print $1}' \
            > "${DIR_04_CLASSIFICATION}/${HAP}_unitig_ids_em.txt"
        N=$(wc -l < "${DIR_04_CLASSIFICATION}/${HAP}_unitig_ids_em.txt")
        log_info "  ${HAP}: ${N} exclusive (EM, pre-BP)"
    done
    grep -v '^#' "${RESULT_TSV}" | awk -F'\t' '$3~/^shared/{print $1}' \
        > "${DIR_04_CLASSIFICATION}/shared_unitig_ids_em.txt"
    N_SH=$(wc -l < "${DIR_04_CLASSIFICATION}/shared_unitig_ids_em.txt")
    log_info "  shared: ${N_SH}"
    mark_done "step4_split_ids"
else
    log_info "[skip] ID lists"
fi

log_info "Step 4 completed. Output: ${RESULT_TSV}"
log_info "Next: run step_045_belief_prop.sh"
