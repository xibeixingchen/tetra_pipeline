#!/bin/bash
# ==============================================================================
# Step 3: phased VCF -> bcftools consensus -> KMC 建库 -> specific k-mers
#
# 注意: chr6_1 低分化区域不跳过，其k-mer少会自然落入shared类，符合生物学实际。
#
# Checkpoints:
#   step3_consensus_H${i}     4个
#   step3_kmc_H${i}           4个
#   step3_union_H${i}         4个
#   step3_specific_H${i}      4个
#   step3_dump_H${i}          4个
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 3: K-mer extraction (H1-H4 specific k-mers)"

PHASED_VCF="${DIR_02_PHASING}/phased/phased_variants.vcf.gz"
[ ! -f "${PHASED_VCF}" ] && { log_error "Phased VCF not found: ${PHASED_VCF}"; exit 1; }
[ ! -f "${REFERENCE}.fai" ] && ${SAMTOOLS} faidx "${REFERENCE}"

KMC_TMP="${DIR_03_KMERS}/kmc_tmp"
mkdir -p "${KMC_TMP}"

# --- 1. bcftools consensus ---------------------------------------------------
log_info "Generating haplotype consensus sequences..."
for HAP_IDX in 1 2 3 4; do
    TAG="step3_consensus_H${HAP_IDX}"
    HAP_FASTA="${DIR_03_KMERS}/hap_consensus/H${HAP_IDX}_consensus.fasta"
    if ! is_done "${TAG}"; then
        log_info "  H${HAP_IDX} consensus..."
        rm -f "${HAP_FASTA}"
        ${BCFTOOLS} consensus \
            --fasta-ref "${REFERENCE}" \
            --haplotype "${HAP_IDX}" \
            --output "${HAP_FASTA}" \
            "${PHASED_VCF}" \
            2>"${DIR_LOGS}/consensus_H${HAP_IDX}.log" || {
            log_warn "  H${HAP_IDX} consensus failed, using reference as fallback"
            cp "${REFERENCE}" "${HAP_FASTA}"
        }
        N=$(grep -c "^>" "${HAP_FASTA}" || echo 0)
        SIZE=$(${SEQKIT} stats -T "${HAP_FASTA}" 2>/dev/null | tail -1 | cut -f5 || echo "?")
        log_info "  H${HAP_IDX}: ${N} seqs, ${SIZE} bp"
        mark_done "${TAG}"
    else
        log_info "  [skip] H${HAP_IDX} consensus"
    fi
done

# --- 2. KMC build -----------------------------------------------------------
log_info "Building KMC databases (k=${KMER_SIZE})..."
for HAP_IDX in 1 2 3 4; do
    TAG="step3_kmc_H${HAP_IDX}"
    KMC_DB="${DIR_03_KMERS}/kmc_db/H${HAP_IDX}"
    if ! is_done "${TAG}"; then
        log_info "  KMC H${HAP_IDX}..."
        rm -f "${KMC_DB}.kmc_pre" "${KMC_DB}.kmc_suf"
        ${KMC} \
            -k${KMER_SIZE} -fm -t${THREADS} \
            -ci${KMER_MIN_DEPTH} -cx${KMER_MAX_DEPTH} \
            "${DIR_03_KMERS}/hap_consensus/H${HAP_IDX}_consensus.fasta" \
            "${KMC_DB}" "${KMC_TMP}" \
            > "${DIR_LOGS}/kmc_H${HAP_IDX}.log" 2>&1
        mark_done "${TAG}"
    else
        log_info "  [skip] KMC H${HAP_IDX}"
    fi
done

# --- 3. Union + Subtract ----------------------------------------------------
log_info "Computing haplotype-specific k-mers..."
for TARGET in 1 2 3 4; do
    # union of other 3
    TAG_U="step3_union_H${TARGET}"
    UNION_DB="${DIR_03_KMERS}/kmc_db/H${TARGET}_others_union"
    OTHER_DBS=()
    for O in 1 2 3 4; do [ "${O}" -ne "${TARGET}" ] && OTHER_DBS+=("${DIR_03_KMERS}/kmc_db/H${O}"); done
    if ! is_done "${TAG_U}"; then
        rm -f "${UNION_DB}.kmc_pre" "${UNION_DB}.kmc_suf"
        ${KMC_TOOLS} simple "${OTHER_DBS[0]}" "${OTHER_DBS[1]}" union \
            "${KMC_TMP}/tmp_u${TARGET}_ab" >/dev/null 2>&1
        ${KMC_TOOLS} simple "${KMC_TMP}/tmp_u${TARGET}_ab" "${OTHER_DBS[2]}" union \
            "${UNION_DB}" >/dev/null 2>&1
        mark_done "${TAG_U}"
    else
        log_info "  [skip] union H${TARGET}"
    fi

    # subtract -> specific
    TAG_S="step3_specific_H${TARGET}"
    SPEC_DB="${DIR_03_KMERS}/specific/H${TARGET}_specific"
    if ! is_done "${TAG_S}"; then
        rm -f "${SPEC_DB}.kmc_pre" "${SPEC_DB}.kmc_suf"
        ${KMC_TOOLS} simple \
            "${DIR_03_KMERS}/kmc_db/H${TARGET}" "${UNION_DB}" \
            kmers_subtract "${SPEC_DB}" \
            > "${DIR_LOGS}/kmc_subtract_H${TARGET}.log" 2>&1
        log_info "  H${TARGET}_specific done"
        mark_done "${TAG_S}"
    else
        log_info "  [skip] specific H${TARGET}"
    fi

    # dump to text
    TAG_D="step3_dump_H${TARGET}"
    DUMP="${DIR_03_KMERS}/dumps/H${TARGET}_specific.txt"
    if ! is_done "${TAG_D}"; then
        rm -f "${DUMP}"
        ${KMC_DUMP} "${SPEC_DB}" "${DUMP}" > "${DIR_LOGS}/kmc_dump_H${TARGET}.log" 2>&1
        COUNT=$(wc -l < "${DUMP}" || echo 0)
        log_info "  H${TARGET}: ${COUNT} specific k-mers"
        mark_done "${TAG_D}"
    else
        COUNT=$(wc -l < "${DUMP}" 2>/dev/null || echo "?")
        log_info "  [skip] dump H${TARGET} (${COUNT} k-mers)"
    fi
done

# --- Summary ----------------------------------------------------------------
SUMMARY="${DIR_03_KMERS}/kmer_summary.txt"
{ echo "=== Step 3 K-mer Summary ==="; echo "Date: $(date)"; echo "k=${KMER_SIZE}";
  for H in 1 2 3 4; do
      echo "  H${H}: $(wc -l < ${DIR_03_KMERS}/dumps/H${H}_specific.txt 2>/dev/null || echo ?) k-mers"
  done; } > "${SUMMARY}"
cat "${SUMMARY}"

log_info "Step 3 completed. Next: run step_04_classification.sh"
