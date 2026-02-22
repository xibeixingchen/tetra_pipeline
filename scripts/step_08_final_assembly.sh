#!/bin/bash
# ==============================================================================
# Step 8: Final Assembly QC
#   - 分相错误率评估 (phasing_qc.py)
#   - 组装质量报告 (assembly_qc.py)
#   - BUSCO (purged genomes)
#   - 最终报告汇总
#
# Checkpoints:
#   step8_copy_${HAP}          复制最终FASTA (4个)
#   step8_whatshap_stats       WhatsHap统计
#   step8_phasing_qc           phasing_qc.py
#   step8_busco_${HAP}         BUSCO final (4个)
#   step8_assembly_qc          assembly_qc.py
#   step8_final_report         最终报告
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 8: Final Assembly QC"
mkdir -p "${DIR_08_FINAL}/genomes" "${DIR_08_FINAL}/qc" "${DIR_08_FINAL}/busco"

# --- 收集最终基因组 -----------------------------------------------------------
for HAP in H1 H2 H3 H4; do
    TAG="step8_copy_${HAP}"
    PURGED="${DIR_07_PURGE}/purged/genome_${HAP}_purged.fasta"
    SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    FINAL="${DIR_08_FINAL}/genomes/${HAP}.final.fasta"

    if is_done "${TAG}"; then log_info "[skip] copy ${HAP}"; continue; fi
    rm -f "${FINAL}"
    if [ -f "${PURGED}" ] && [ -s "${PURGED}" ]; then
        cp "${PURGED}" "${FINAL}"; log_info "${HAP}: using purged genome"
    elif [ -f "${SCAFFOLD}" ]; then
        cp "${SCAFFOLD}" "${FINAL}"; log_warn "${HAP}: using scaffold (purge missing)"
    else
        log_error "${HAP}: no genome found!"; continue
    fi
    ${SAMTOOLS} faidx "${FINAL}"
    mark_done "${TAG}"
done

# --- Part 1: 分相质量评估 -----------------------------------------------------
log_step "Part 1: Phasing Quality Assessment"

PHASED_VCF="${DIR_02_PHASING}/phased/phased_variants.vcf.gz"
FILTERED_VCF="${DIR_02_PHASING}/variants/filtered_variants.vcf.gz"
PHASING_REPORT="${DIR_08_FINAL}/qc/phasing_qc_report.txt"

if [ -f "${PHASED_VCF}" ] && [ -f "${FILTERED_VCF}" ]; then
    WH_STATS_TSV="${DIR_02_PHASING}/phased/phasing_stats.tsv"
    WH_BLOCKS_GTF="${DIR_02_PHASING}/phased/phase_blocks.gtf"

    if ! is_done "step8_whatshap_stats"; then
        log_info "Computing WhatsHap stats..."
        ${WHATSHAP} stats \
            --tsv "${WH_STATS_TSV}" \
            --gtf "${WH_BLOCKS_GTF}" \
            "${PHASED_VCF}" 2>/dev/null || true
        mark_done "step8_whatshap_stats"
    else
        log_info "[skip] whatshap stats"
    fi

    if ! is_done "step8_phasing_qc"; then
        log_info "Running phasing QC..."
        rm -f "${PHASING_REPORT}"
        ${PYTHON} "${PYTHON_DIR}/phasing_qc.py" \
            --phased-vcf   "${PHASED_VCF}" \
            --filtered-vcf "${FILTERED_VCF}" \
            --stats-tsv    "${WH_STATS_TSV}" \
            --blocks-gtf   "${WH_BLOCKS_GTF}" \
            --chromosomes  "$(echo ${REAL_CHROMOSOMES} | tr ' ' ',')" \
            --low-div-chr  "${LOW_DIV_CHR}" \
            --output       "${PHASING_REPORT}" \
            2>"${DIR_LOGS}/phasing_qc.log"
        echo ""; cat "${PHASING_REPORT}"
        mark_done "step8_phasing_qc"
    else
        log_info "[skip] phasing QC"; cat "${PHASING_REPORT}"
    fi
else
    log_warn "VCF files not found, skipping phasing QC"
    echo "(VCF files not available)" > "${PHASING_REPORT}"
fi

# --- Part 2: BUSCO ------------------------------------------------------------
log_step "Part 2: BUSCO on final genomes"
command -v "${BUSCO}" &>/dev/null || { log_warn "busco not found, skipping"; BUSCO=""; }

if [ -n "${BUSCO}" ]; then
    BUSCO_PIDS=()
    for HAP in H1 H2 H3 H4; do
        TAG="step8_busco_${HAP}"
        FINAL="${DIR_08_FINAL}/genomes/${HAP}.final.fasta"
        [ ! -f "${FINAL}" ] && continue
        if is_done "${TAG}"; then log_info "[skip] BUSCO ${HAP}"; continue; fi

        log_info "Running BUSCO for ${HAP}..."
        (
            ${BUSCO} -i "${FINAL}" \
                -l "${BUSCO_LINEAGE}" \
                -o "busco_${HAP}" \
                --out_path "${DIR_08_FINAL}/busco" \
                -m genome -c 8 --offline \
                --download_path "${BUSCO_DOWNLOADS}" -f \
                > "${DIR_LOGS}/busco_final_${HAP}.log" 2>&1 \
            && echo "done" > "${CHECKPOINT_DIR}/step8_busco_${HAP}.done"
        ) &
        BUSCO_PIDS+=($!)
    done
    wait "${BUSCO_PIDS[@]}" 2>/dev/null || true
    log_info "BUSCO completed."
fi

# --- Part 3: Assembly QC ------------------------------------------------------
log_step "Part 3: Assembly Quality Report"
ASSEMBLY_REPORT="${DIR_08_FINAL}/qc/assembly_qc_report.txt"

if ! is_done "step8_assembly_qc"; then
    rm -f "${ASSEMBLY_REPORT}"
    ${PYTHON} "${PYTHON_DIR}/assembly_qc.py" \
        --genomes-dir "${DIR_08_FINAL}/genomes" \
        --busco-dir   "${DIR_08_FINAL}/busco" \
        --haploid-size 800000000 \
        --output      "${ASSEMBLY_REPORT}" \
        2>"${DIR_LOGS}/assembly_qc.log"
    echo ""; cat "${ASSEMBLY_REPORT}"
    mark_done "step8_assembly_qc"
else
    log_info "[skip] assembly QC"; cat "${ASSEMBLY_REPORT}"
fi

# --- Part 4: MCScanX (可选) ---------------------------------------------------
if [ "${MCSCANX_ENABLED}" == "true" ]; then
    log_step "Part 4: MCScanX Synteny Validation"
    if command -v "${MCSCANX}" &>/dev/null; then
        MCSCANX_DIR="${DIR_08_FINAL}/mcscanx"; mkdir -p "${MCSCANX_DIR}"
        for PAIR in H1:H2 H1:H3 H2:H3 H1:H4; do
            HA=$(echo "${PAIR}" | cut -d: -f1)
            HB=$(echo "${PAIR}" | cut -d: -f2)
            TAG="step8_mcscanx_${HA}_${HB}"
            if is_done "${TAG}"; then log_info "  [skip] MCScanX ${HA} vs ${HB}"; continue; fi
            FA="${DIR_08_FINAL}/genomes/${HA}.final.fasta"
            FB="${DIR_08_FINAL}/genomes/${HB}.final.fasta"
            PREFIX="${MCSCANX_DIR}/${HA}_vs_${HB}"
            if command -v blastn &>/dev/null; then
                log_info "  ${HA} vs ${HB}: BLAST + MCScanX..."
                cat "${FA}" "${FB}" > "${PREFIX}_combined.fa"
                makeblastdb -in "${PREFIX}_combined.fa" -dbtype nucl \
                    -out "${PREFIX}_db" > /dev/null 2>&1
                blastn -query "${PREFIX}_combined.fa" -db "${PREFIX}_db" \
                    -outfmt 6 -evalue 1e-5 -num_threads "${THREADS}" \
                    -out "${PREFIX}.blast" 2>/dev/null
                ${MCSCANX} "${PREFIX}" -s ${MCSCANX_SYNTENY_N} \
                    > "${DIR_LOGS}/mcscanx_${HA}_${HB}.log" 2>&1 || \
                    log_warn "  MCScanX failed (non-fatal)"
                mark_done "${TAG}"
            fi
        done
    else
        log_warn "MCScanX not found"
    fi
fi

# --- Part 5: 最终汇总报告 -------------------------------------------------------
if ! is_done "step8_final_report"; then
    FINAL_REPORT="${DIR_08_FINAL}/FINAL_REPORT.txt"
    {
        echo "================================================================================"
        echo "  TetraPhase: Autotetraploid Alfalfa Genome Assembly - Final Report"
        echo "================================================================================"
        echo "Date: $(date)"; echo "Workdir: ${WORKDIR}"; echo ""
        echo "=== Phasing Quality ==="
        cat "${PHASING_REPORT}" 2>/dev/null || echo "(not available)"
        echo ""; echo "=== Assembly Quality ==="
        cat "${ASSEMBLY_REPORT}" 2>/dev/null || echo "(not available)"
        echo ""; echo "=== Key Output Files ==="
        for HAP in H1 H2 H3 H4; do
            FA="${DIR_08_FINAL}/genomes/${HAP}.final.fasta"
            [ -f "${FA}" ] && echo "  ${HAP}: ${FA}"
        done
    } > "${FINAL_REPORT}"
    mark_done "step8_final_report"
fi

echo ""
log_info "Pipeline completed!"
echo "============================================================"
echo " Final Report:  ${DIR_08_FINAL}/FINAL_REPORT.txt"
echo " Final Genomes: ${DIR_08_FINAL}/genomes/"
echo "============================================================"
cat "${DIR_08_FINAL}/FINAL_REPORT.txt"
