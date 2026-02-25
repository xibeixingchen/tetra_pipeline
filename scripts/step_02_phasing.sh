#!/bin/bash
# ==============================================================================
# Step 2: Reference-based Phasing
#   minimap2 比对 -> FreeBayes(45线程并行) -> WhatsHap polyphase
#
# Bug修复 (保留v2原有修复):
#   1. Heredoc子脚本显式激活conda环境
#   2. 四倍体GT过滤: GT!="0/0/0/0" && GT!="1/1/1/1"
#   3. WhatsHap添加 --reference 参数
#   4. FREEBAYES变量验证
#
# Checkpoints:
#   step2_ref_index
#   step2_alignment
#   step2_freebayes_regions
#   step2_fb_SAFE_REGION_NAME     (每个FreeBayes region, 数百个)
#   step2_merge_raw_vcf
#   step2_filter_vcf
#   step2_split_vcf_${CHR}        (8个)
#   step2_whatshap_${CHR}         (8个)
#   step2_merge_phased
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

eval "$(conda shell.bash hook)"
conda activate whatshap-dev

log_step "Step 2: Reference-based Phasing"

for TOOL in freebayes whatshap minimap2 samtools bcftools; do
    command -v ${TOOL} &>/dev/null || { log_error "${TOOL} not found!"; exit 1; }
done
[ -z "${FREEBAYES}" ] && export FREEBAYES="freebayes"
command -v "${FREEBAYES}" &>/dev/null || { log_error "FREEBAYES not found: ${FREEBAYES}"; exit 1; }
log_info "FreeBayes: $(which ${FREEBAYES})"

BAM="${DIR_02_PHASING}/alignment/hifi_aligned.bam"
RAW_VCF="${DIR_02_PHASING}/variants/raw_variants.vcf"
FILTERED_VCF="${DIR_02_PHASING}/variants/filtered_variants.vcf.gz"
PHASED_VCF="${DIR_02_PHASING}/phased/phased_variants.vcf.gz"
REGIONS_DIR="${DIR_02_PHASING}/variants/regions"
PARTS_DIR="${DIR_02_PHASING}/variants/parts"
PHASED_PARTS="${DIR_02_PHASING}/phased/per_chr"
TMPDIR="${DIR_02_PHASING}/tmp"
mkdir -p "${REGIONS_DIR}" "${PARTS_DIR}" "${PHASED_PARTS}" "${TMPDIR}"

# ============================================================
# 1. 参考基因组索引
# ============================================================
if ! is_done "step2_ref_index"; then
    log_info "Indexing reference..."
    ${SAMTOOLS} faidx "${REFERENCE}"
    log_info "Reference sequences:"
    awk '{printf "  %s: %s bp\n", $1, $2}' "${REFERENCE}.fai"
    mark_done "step2_ref_index"
else
    log_info "[skip] reference indexed"
fi

# ============================================================
# 2. minimap2 比对
# ============================================================
if ! is_done "step2_alignment"; then
    log_info "Aligning HiFi reads..."
    MM2_IDX="${DIR_02_PHASING}/reference/ref.mmi"
    [ ! -f "${MM2_IDX}" ] && ${MINIMAP2} -d "${MM2_IDX}" -x map-hifi "${REFERENCE}"
    rm -f "${BAM}" "${BAM}.bai"
    ${MINIMAP2} -ax map-hifi \
        -t ${THREADS} \
        -R "@RG\tID:sample\tSM:sample" \
        "${MM2_IDX}" "${HIFI_READS}" | \
    ${SAMTOOLS} sort -@ ${THREADS} -m 2G \
        -T "${TMPDIR}/sort" -o "${BAM}" -
    ${SAMTOOLS} index -@ ${THREADS} "${BAM}"
    log_info "Alignment stats:"
    ${SAMTOOLS} flagstat -@ 4 "${BAM}" | head -5
    mark_done "step2_alignment"
else
    log_info "[skip] alignment done"
    [ ! -f "${BAM}.bai" ] && ${SAMTOOLS} index -@ 8 "${BAM}"
fi

# ============================================================
# 3. FreeBayes 并行变异检测
# ============================================================
REGION_LIST="${REGIONS_DIR}/regions.list"

if ! is_done "step2_freebayes_regions"; then
    log_info "Generating regions (${FB_CHUNK_SIZE}bp)..."
    > "${REGION_LIST}"
    for CHR in ${REAL_CHROMOSOMES}; do
        CHR_LEN=$(awk -v c="${CHR}" '$1==c{print $2}' "${REFERENCE}.fai")
        [ -z "${CHR_LEN}" ] && continue
        START=0
        while [ ${START} -lt ${CHR_LEN} ]; do
            END=$((START + FB_CHUNK_SIZE))
            [ ${END} -gt ${CHR_LEN} ] && END=${CHR_LEN}
            echo "${CHR}:${START}-${END}" >> "${REGION_LIST}"
            START=${END}
        done
    done
    TOTAL=$(wc -l < "${REGION_LIST}")
    log_info "Total regions: ${TOTAL}"
    mark_done "step2_freebayes_regions"
else
    log_info "[skip] regions list"
fi
TOTAL_REGIONS=$(wc -l < "${REGION_LIST}")

# FreeBayes runner: 每个 region 有自己的 checkpoint
FB_RUNNER="${REGIONS_DIR}/run_fb.sh"
cat > "${FB_RUNNER}" << 'FBEOF'
#!/bin/bash
REGION="$1"; PARTS_DIR="$2"; REF="$3"; BAM="$4"
PLOIDY="$5"; MIN_ALT_COUNT="$6"; MIN_ALT_FRACTION="$7"
FREEBAYES="$8"; CHECKPOINT_DIR="$9"

SAFE=$(echo "${REGION}" | tr ':' '_' | tr '-' '_')
OUT_VCF="${PARTS_DIR}/${SAFE}.vcf"
DONE="${CHECKPOINT_DIR}/step2_fb_${SAFE}.done"

[ -f "${DONE}" ] && [ -s "${OUT_VCF}" ] && exit 0

${FREEBAYES} \
    -f "${REF}" \
    -p "${PLOIDY}" \
    --region "${REGION}" \
    --min-alternate-count "${MIN_ALT_COUNT}" \
    --min-alternate-fraction "${MIN_ALT_FRACTION}" \
    --min-mapping-quality 20 \
    --min-base-quality 20 \
    "${BAM}" > "${OUT_VCF}" 2>/dev/null \
    && echo "$(date)" > "${DONE}" \
    || echo "FAILED: ${REGION}"
FBEOF
chmod +x "${FB_RUNNER}"

# 找出所有未完成的 region
PENDING=$(mktemp)
while read -r REGION; do
    SAFE=$(echo "${REGION}" | tr ':' '_' | tr '-' '_')
    DONE="${CHECKPOINT_DIR}/step2_fb_${SAFE}.done"
    OUT="${PARTS_DIR}/${SAFE}.vcf"
    [ -f "${DONE}" ] && [ -s "${OUT}" ] || echo "${REGION}" >> "${PENDING}"
done < "${REGION_LIST}"
PENDING_N=$(wc -l < "${PENDING}")
DONE_N=$((TOTAL_REGIONS - PENDING_N))
log_info "FreeBayes: ${DONE_N}/${TOTAL_REGIONS} done, ${PENDING_N} pending"

if [ "${PENDING_N}" -gt 0 ]; then
    log_info "Running FreeBayes (${FB_THREADS} parallel)..."
    if command -v parallel &>/dev/null; then
        cat "${PENDING}" | parallel -j ${FB_THREADS} \
            "bash ${FB_RUNNER} {} ${PARTS_DIR} ${REFERENCE} ${BAM} ${PLOIDY} ${MIN_ALT_COUNT} ${MIN_ALT_FRACTION} ${FREEBAYES} ${CHECKPOINT_DIR}"
    else
        cat "${PENDING}" | xargs -P ${FB_THREADS} -I{} \
            bash "${FB_RUNNER}" {} "${PARTS_DIR}" "${REFERENCE}" "${BAM}" \
            "${PLOIDY}" "${MIN_ALT_COUNT}" "${MIN_ALT_FRACTION}" "${FREEBAYES}" "${CHECKPOINT_DIR}"
    fi
fi
rm -f "${PENDING}"

FINAL_DONE=$(find "${CHECKPOINT_DIR}" -name "step2_fb_*.done" 2>/dev/null | wc -l)
log_info "FreeBayes total done: ${FINAL_DONE}/${TOTAL_REGIONS}"
FAILED=$((TOTAL_REGIONS - FINAL_DONE))
[ ${FAILED} -gt $((TOTAL_REGIONS / 20)) ] && { log_error "Too many failures (${FAILED})"; exit 1; }

# ============================================================
# 4. 合并 + 过滤 VCF
# ============================================================
if ! is_done "step2_merge_raw_vcf"; then
    log_info "Merging FreeBayes parts..."
    FIRST_VCF=$(find "${PARTS_DIR}" -name "*.vcf" -size +0c | head -1)
    grep "^#" "${FIRST_VCF}" > "${RAW_VCF}"
    for CHR in ${REAL_CHROMOSOMES}; do
        CHR_LEN=$(awk -v c="${CHR}" '$1==c{print $2}' "${REFERENCE}.fai")
        [ -z "${CHR_LEN}" ] && continue
        START=0
        while [ ${START} -lt ${CHR_LEN} ]; do
            END=$((START + FB_CHUNK_SIZE))
            [ ${END} -gt ${CHR_LEN} ] && END=${CHR_LEN}
            VCF="${PARTS_DIR}/${CHR}_${START}_${END}.vcf"
            [ -f "${VCF}" ] && grep -v "^#" "${VCF}" >> "${RAW_VCF}" 2>/dev/null || true
            START=${END}
        done
    done
    RAW_N=$(grep -vc "^#" "${RAW_VCF}" || echo 0)
    log_info "Raw variants: ${RAW_N}"
    mark_done "step2_merge_raw_vcf"
else
    log_info "[skip] raw VCF merged"
    RAW_N=$(grep -vc "^#" "${RAW_VCF}" 2>/dev/null || echo "?")
fi

if ! is_done "step2_filter_vcf"; then
    log_info "Filtering variants (四倍体GT)..."
    rm -f "${FILTERED_VCF}" "${FILTERED_VCF}.tbi"
    ${BCFTOOLS} view "${RAW_VCF}" | \
    ${BCFTOOLS} filter \
        -i "QUAL>=${MIN_QUAL} && INFO/DP>=${MIN_DP} && TYPE=\"snp\"" | \
    ${BCFTOOLS} view -m2 -M2 | \
    ${BCFTOOLS} filter \
        -i 'GT!="0/0/0/0" && GT!="1/1/1/1" && GT!="0|0|0|0" && GT!="1|1|1|1"' \
        -Oz -o "${FILTERED_VCF}"
    ${BCFTOOLS} index "${FILTERED_VCF}"
    FILT_N=$(${BCFTOOLS} view -H "${FILTERED_VCF}" | wc -l)
    log_info "Filtered variants: ${FILT_N}"
    mark_done "step2_filter_vcf"
else
    log_info "[skip] VCF filtered"
    FILT_N=$(${BCFTOOLS} view -H "${FILTERED_VCF}" | wc -l)
fi

# ============================================================
# 5. WhatsHap polyphase (每条染色体独立checkpoint)
# ============================================================

# 5a. 拆分 per-chromosome VCF
for CHR in ${REAL_CHROMOSOMES}; do
    TAG="step2_split_vcf_${CHR}"
    CHR_VCF="${PHASED_PARTS}/${CHR}_filtered.vcf.gz"
    if ! is_done "${TAG}"; then
        rm -f "${CHR_VCF}" "${CHR_VCF}.tbi"
        ${BCFTOOLS} view -r "${CHR}" "${FILTERED_VCF}" -Oz -o "${CHR_VCF}"
        ${BCFTOOLS} index "${CHR_VCF}"
        VAR_N=$(${BCFTOOLS} view -H "${CHR_VCF}" | wc -l)
        log_info "  Split ${CHR}: ${VAR_N} vars"
        mark_done "${TAG}"
    else
        log_info "  [skip] split ${CHR}"
    fi
done

# 5b. WhatsHap runner (显式conda + --reference, 修复原bug)
WH_RUNNER="${PHASED_PARTS}/run_whatshap.sh"
cat > "${WH_RUNNER}" << 'WHEOF'
#!/bin/bash
CHR="$1"; PHASED_PARTS="$2"; BAM="$3"; PLOIDY="$4"
LOG_DIR="$5"; REF="$6"; CHECKPOINT_DIR="$7"

source "$(conda info --base)/etc/profile.d/conda.sh" 2>/dev/null || true
conda activate whatshap-dev 2>/dev/null || true

TAG="step2_whatshap_${CHR}"
DONE="${CHECKPOINT_DIR}/${TAG}.done"
CHR_VCF="${PHASED_PARTS}/${CHR}_filtered.vcf.gz"
CHR_PHASED="${PHASED_PARTS}/${CHR}_phased.vcf"

[ -f "${DONE}" ] && [ -s "${CHR_PHASED}" ] && exit 0

VAR_COUNT=$(bcftools view -H "${CHR_VCF}" | wc -l)
if [ ${VAR_COUNT} -lt 10 ]; then
    bcftools view "${CHR_VCF}" > "${CHR_PHASED}"
    echo "$(date)" > "${DONE}"; exit 0
fi

rm -f "${CHR_PHASED}"
whatshap polyphase \
    --ploidy ${PLOIDY} \
    --distrust-genotypes \
    --ignore-read-groups \
    --reference "${REF}" \
    --chromosome "${CHR}" \
    -o "${CHR_PHASED}" \
    "${CHR_VCF}" "${BAM}" \
    > "${LOG_DIR}/whatshap_${CHR}.log" 2>&1 \
    && echo "$(date)" > "${DONE}" \
    || echo "FAILED: ${CHR}" >> "${LOG_DIR}/whatshap_failed.log"
WHEOF
chmod +x "${WH_RUNNER}"

# 找出未完成的染色体
WH_PENDING=""
for CHR in ${REAL_CHROMOSOMES}; do
    if ! is_done "step2_whatshap_${CHR}"; then
        WH_PENDING="${WH_PENDING} ${CHR}"
    else
        log_info "  [skip] whatshap ${CHR}"
    fi
done

if [ -n "${WH_PENDING}" ]; then
    log_info "Running WhatsHap for:${WH_PENDING}"
    echo ${WH_PENDING} | tr ' ' '\n' | \
        xargs -P 8 -I{} bash "${WH_RUNNER}" {} "${PHASED_PARTS}" "${BAM}" \
        "${PLOIDY}" "${DIR_LOGS}" "${REFERENCE}" "${CHECKPOINT_DIR}"
fi

# 5c. 合并 phased VCFs
if ! is_done "step2_merge_phased"; then
    log_info "Merging phased VCFs..."
    MERGE_INPUT=()
    for CHR in ${REAL_CHROMOSOMES}; do
        CHR_PHASED="${PHASED_PARTS}/${CHR}_phased.vcf"
        CHR_PHASED_GZ="${PHASED_PARTS}/${CHR}_phased.vcf.gz"
        if [ -f "${CHR_PHASED}" ]; then
            rm -f "${CHR_PHASED_GZ}" "${CHR_PHASED_GZ}.tbi"
            ${BCFTOOLS} view "${CHR_PHASED}" -Oz -o "${CHR_PHASED_GZ}"
            ${BCFTOOLS} index "${CHR_PHASED_GZ}"
            MERGE_INPUT+=("${CHR_PHASED_GZ}")
        fi
    done
    rm -f "${PHASED_VCF}" "${PHASED_VCF}.tbi"
    if [ ${#MERGE_INPUT[@]} -gt 1 ]; then
        ${BCFTOOLS} concat "${MERGE_INPUT[@]}" -Oz -o "${PHASED_VCF}"
    else
        cp "${MERGE_INPUT[0]}" "${PHASED_VCF}"
    fi
    ${BCFTOOLS} index "${PHASED_VCF}"
    mark_done "step2_merge_phased"
    log_info "Phased VCF: ${PHASED_VCF}"
else
    log_info "[skip] phased VCF merged"
fi

# 统计
PHASED_N=$(${BCFTOOLS} view -H "${PHASED_VCF}" | grep -cE "\|" 2>/dev/null || echo 0)
RATE=0
[ "${FILT_N}" -gt 0 ] && RATE=$(echo "scale=1; ${PHASED_N}*100/${FILT_N}" | bc)
log_info "Phasing rate: ${PHASED_N}/${FILT_N} = ${RATE}%"

rm -rf "${TMPDIR}"
log_info "Step 2 completed. Next: run step_03_kmer_extraction.sh"
