#!/bin/bash
# ==============================================================================
# Step 1.5: Dosage 分析 —— 为每个 unitig 打上拷贝数标签
#
# 核心思路:
#   HiFi reads 比全对回 all_unitigs 的覆盖深度 = 物理拷贝数的直接证据
#   总深度 = 4 × BASE_VALUE
#   unitig深度 ≈ 1×BASE_VALUE → haplotig  (1个单倍型独有)
#   unitig深度 ≈ 2×BASE_VALUE → diplotig  (2个单倍型折叠)
#   unitig深度 ≈ 3×BASE_VALUE → triplotig (3个单倍型折叠)
#   unitig深度 ≈ 4×BASE_VALUE → tetraplotig (保守区/管家基因区)
#
# 产出:
#   ${DIR_015_DOSAGE}/unitig_dosage_type.txt  ← Step 4.5 融合决策的核心输入
#   ${DIR_015_DOSAGE}/plots/depth_histogram.png ← 查看峰位
#
# Checkpoints:
#   step015_align          HiFi reads → all_unitigs BAM
#   step015_depth          pandepth 深度统计
#   step015_classify       自动检测BASE_VALUE + Python分类
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 1.5: Dosage Analysis"

ALL_UNITIGS="${DIR_01_HIFICCL}/unitigs/all_unitigs.fasta"
DOSAGE_DIR="${DIR_015_DOSAGE}"
BAM="${DOSAGE_DIR}/bam/hifi_vs_unitigs.bam"
DEPTH_PREFIX="${DOSAGE_DIR}/depth/unitigs_depth"
DOSAGE_TYPE="${DOSAGE_DIR}/unitig_dosage_type.txt"
CLASSIFY_SCRIPT="${PYTHON_DIR}/dosage_classify.py"

[ ! -f "${ALL_UNITIGS}" ]      && { log_error "all_unitigs.fasta not found at ${ALL_UNITIGS}"; exit 1; }
[ ! -f "${HIFI_READS}" ]       && { log_error "HiFi reads not found at ${HIFI_READS}"; exit 1; }
[ ! -f "${CLASSIFY_SCRIPT}" ]  && { log_error "dosage_classify.py not found"; exit 1; }

# ============================================================
# Part 1: HiFi reads 比对到 all_unitigs
# ============================================================
if ! is_done "step015_align"; then
    log_info "Aligning HiFi reads to all_unitigs (this may take 1-2h)..."
    mkdir -p "${DOSAGE_DIR}/bam"

    ${SAMTOOLS} faidx "${ALL_UNITIGS}"

    ${MINIMAP2} -ax map-hifi \
        -t "${THREADS}" \
        --secondary=no \
        "${ALL_UNITIGS}" \
        "${HIFI_READS}" \
        2> "${DIR_LOGS}/step015_minimap2.log" \
    | ${SAMTOOLS} sort \
        -@ 8 \
        -m 4G \
        -o "${BAM}" \
        -T "${DOSAGE_DIR}/bam/sort_tmp"

    ${SAMTOOLS} index "${BAM}"
    log_info "BAM size: $(du -sh ${BAM} | cut -f1)"
    mark_done "step015_align"
else
    log_info "[skip] alignment"
fi

# ============================================================
# Part 2: pandepth 计算覆盖深度
# ============================================================
if ! is_done "step015_depth"; then
    log_info "Calculating depth with pandepth (window=${DOSAGE_WINDOW}bp)..."
    mkdir -p "${DOSAGE_DIR}/depth"

    if command -v "${PANDEPTH}" &>/dev/null; then
        ${PANDEPTH} \
            -i "${BAM}" \
            -o "${DEPTH_PREFIX}" \
            -t "${THREADS}" \
            -w "${DOSAGE_WINDOW}" \
            > "${DIR_LOGS}/step015_pandepth.log" 2>&1
        log_info "pandepth done."
    else
        log_warn "pandepth not found, falling back to samtools depth..."
        # samtools fallback: 计算每条 contig 的平均深度
        ${SAMTOOLS} depth -a -Q 1 "${BAM}" \
            | awk '
                { sum[$1]+=$3; cnt[$1]++ }
                END { for(c in sum) print c"\t"sum[c]/cnt[c] }
            ' > "${DEPTH_PREFIX}.mean_depth.txt"
        log_info "samtools depth fallback done."
    fi

    mark_done "step015_depth"
else
    log_info "[skip] depth calculation"
fi

# ============================================================
# Part 3: 自动检测 BASE_VALUE 并 Python 分类
# ============================================================
if ! is_done "step015_classify"; then
    
    # 1. 使用 samtools coverage 极速提取 unitig 平均深度，传给找峰脚本
    log_info "Extracting mean depths for auto-detection..."
    ${SAMTOOLS} coverage "${BAM}" | awk 'NR>1 {print $1 "\t" $7}' > "${DOSAGE_DIR}/depth/unitig_mean_depth.txt"

    # 2. 运行 Python 脚本自动寻找第一个主峰 (单倍体峰)
    log_info "Auto-detecting haploid BASE_VALUE from depth distribution..."
    AUTO_BASE=$(${PYTHON:-python3} "${SCRIPT_DIR}/python/auto_detect_base.py" "${DOSAGE_DIR}/depth/unitig_mean_depth.txt")
    
    # 容错：如果未取到值，回退到 config.sh 的默认值
    if [ -z "${AUTO_BASE}" ]; then
        log_warn "Auto-detection failed! Falling back to config BASE_VALUE=${BASE_VALUE}"
        AUTO_BASE="${BASE_VALUE}"
    fi
    
    echo "${AUTO_BASE}" > "${DOSAGE_DIR}/auto_base_value.txt"
    log_info "★ Auto-detected BASE_VALUE = ${AUTO_BASE}X ★"

    # 3. 基于 AUTO_BASE 动态计算所有边界阈值 (Haplo 0.5x~1.5x, Diplo 1.5x~2.5x...)
    AUTO_HAPLO_LOW=$(awk -v b="${AUTO_BASE}" 'BEGIN{print b*0.5}')
    AUTO_HAPLO_HIGH=$(awk -v b="${AUTO_BASE}" 'BEGIN{print b*1.5}')
    AUTO_DIPLO_HIGH=$(awk -v b="${AUTO_BASE}" 'BEGIN{print b*2.5}')
    AUTO_TRIPLO_HIGH=$(awk -v b="${AUTO_BASE}" 'BEGIN{print b*3.5}')
    AUTO_TETRA_HIGH=$(awk -v b="${AUTO_BASE}" 'BEGIN{print b*4.5}')

    log_info "Classifying unitigs by dosage (BASE_VALUE=${AUTO_BASE}X)..."

    # 4. 调用原有的 dosage_classify.py 脚本生成分类文件和绘图
    ${PYTHON:-python3} "${CLASSIFY_SCRIPT}" \
        --depth-dir "${DOSAGE_DIR}/depth" \
        --fai "${ALL_UNITIGS}.fai" \
        --base-value "${AUTO_BASE}" \
        --haplo-low  "${AUTO_HAPLO_LOW}" \
        --haplo-high "${AUTO_HAPLO_HIGH}" \
        --diplo-high "${AUTO_DIPLO_HIGH}" \
        --triplo-high "${AUTO_TRIPLO_HIGH}" \
        --tetra-high "${AUTO_TETRA_HIGH}" \
        --output "${DOSAGE_TYPE}" \
        --plot-dir "${DOSAGE_DIR}/plots" \
        -v \
        2>&1 | tee "${DIR_LOGS}/step015_classify.log"

    mark_done "step015_classify"
else
    log_info "[skip] classification"
fi

# ============================================================
# 输出统计摘要
# ============================================================
if [ -f "${DOSAGE_TYPE}" ]; then
    # 读取本次使用的 BASE_VALUE（兼容跳过步骤时的显示）
    USED_BASE=$(cat "${DOSAGE_DIR}/auto_base_value.txt" 2>/dev/null || echo "${BASE_VALUE}")
    
    echo ""
    echo "=== Dosage Classification Summary ==="
    awk '!/^#/{print $2}' "${DOSAGE_TYPE}" | sort | uniq -c | sort -rn | \
        awk '{printf "  %-15s %6d unitigs\n", $2, $1}'
    echo ""
    echo "  Output: ${DOSAGE_TYPE}"
    echo "  Histogram: ${DOSAGE_DIR}/plots/depth_histogram.png"
    echo ""
    echo "  ★ 自动计算的单倍体峰值 (BASE_VALUE) = ${USED_BASE}X"
    echo "  ★ 保守区 (tetraplotig) 已根据此基准被成功识别并保护！"
fi

log_info "Step 1.5 completed. Next: proceed to phasing/K-mer steps."