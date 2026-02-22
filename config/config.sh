#!/bin/bash
# ==============================================================================
# TetraPhase: 同源四倍体苜蓿基因组分相组装配置文件
# ==============================================================================

# ------------------------------------------------------------------------------
# 基本路径 (按实际修改)
# ------------------------------------------------------------------------------
export WORKDIR="/home/jiazc/work/hifisam_assem/tetra_hificcl"
export HIFI_READS="/home/jiazc/work/hifisam_assem/data_links/reads.fastq.gz"
export REFERENCE="/home/jiazc/data16t/alfalfa_genome/zm4_t2t/zm4_nearT2T.hap1.fa"

# ------------------------------------------------------------------------------
# 软件路径
# ------------------------------------------------------------------------------
export PYTHON="python3"
export HIFICCL="/home/jiazc/software/HiFiCCL/hificcl.py"
export HIFIASM="hifiasm"
export MINIMAP2="minimap2"
export SAMTOOLS="samtools"
export BCFTOOLS="bcftools"
export FREEBAYES="freebayes"
export WHATSHAP="whatshap"
export SEQKIT="seqkit"
export KMC="kmc"
export KMC_TOOLS="kmc_tools"
export KMC_DUMP="kmc_dump"
export RAGTAG="ragtag.py"
export BUSCO="busco"

# ------------------------------------------------------------------------------
# 全局参数
# ------------------------------------------------------------------------------
export THREADS=58
export PLOIDY=4
export KMER_SIZE=21

# 苜蓿8条染色体
export CHROMOSOMES="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8"
# 参考基因组实际染色体名(带_1后缀)
export REAL_CHROMOSOMES="chr1_1 chr2_1 chr3_1 chr4_1 chr5_1 chr6_1 chr7_1 chr8_1"
# chr6已知低分化，单独标记（phasing效果差，k-mer提取时特殊处理）
export LOW_DIV_CHR="chr6_1"

# HiFiCCL模式: n=线性参考
export HIFICCL_MODE="n"

# ------------------------------------------------------------------------------
# 变异检测参数
# ------------------------------------------------------------------------------
export MIN_QUAL=20
export MIN_DP=10
export MIN_ALT_COUNT=2
export MIN_ALT_FRACTION=0.1

# FreeBayes并行参数
export FB_THREADS=45
export FB_CHUNK_SIZE=10000000   # 10Mb

# ------------------------------------------------------------------------------
# K-mer提取参数
# ------------------------------------------------------------------------------
export KMER_MIN_DEPTH=2         # KMC最小深度过滤
export KMER_MAX_DEPTH=200       # KMC最大深度过滤（去除重复区域）

# ------------------------------------------------------------------------------
# Unitig分类参数
# ------------------------------------------------------------------------------
export MIN_KMER_HITS=10
export RATIO_THRESHOLD=0.8

# ------------------------------------------------------------------------------
# 输出目录
# ------------------------------------------------------------------------------
export DIR_01_HIFICCL="${WORKDIR}/01_hificcl"
export DIR_02_PHASING="${WORKDIR}/02_phasing"
export DIR_03_KMERS="${WORKDIR}/03_kmers"
export DIR_04_CLASSIFICATION="${WORKDIR}/04_classification"
export DIR_05_HAPLOTYPES="${WORKDIR}/05_haplotypes"
export DIR_06_SCAFFOLDING="${WORKDIR}/06_scaffolded"
export DIR_07_PURGE="${WORKDIR}/07_purge"
export DIR_08_FINAL="${WORKDIR}/08_final"
export DIR_LOGS="${WORKDIR}/logs"

# Python脚本目录
export SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PYTHON_DIR="${SCRIPT_DIR}/python"

# ------------------------------------------------------------------------------
# 日志函数
# ------------------------------------------------------------------------------
log_info()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO]  $1"; }
log_warn()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [WARN]  $1" >&2; }
log_error() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] $1" >&2; }
log_step()  {
    echo ""
    echo "============================================================"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
    echo "============================================================"
}

# ------------------------------------------------------------------------------
# Checkpoint 系统 (断点续跑)
#
# .done 标志文件存放在 $DIR_LOGS/checkpoints/
# 只有命令成功完成后才写 .done，中途崩掉不会误判为已完成。
#
# 常用操作:
#   bash run_all.sh --list           查看所有已完成的 checkpoint
#   bash run_all.sh --reset 2        清除 Step 2 全部 checkpoint（强制重跑）
#   bash run_all.sh --reset all      清除全部（从头重跑）
#   rm $DIR_LOGS/checkpoints/step2_whatshap_chr6_1.done   手动清除单个
# ------------------------------------------------------------------------------
export CHECKPOINT_DIR="${DIR_LOGS}/checkpoints"

is_done() {
    local tag="$1"
    [ -f "${CHECKPOINT_DIR}/${tag}.done" ]
}

mark_done() {
    local tag="$1"
    mkdir -p "${CHECKPOINT_DIR}"
    echo "$(date '+%Y-%m-%d %H:%M:%S')" > "${CHECKPOINT_DIR}/${tag}.done"
}

clear_done() {
    local tag="$1"
    rm -f "${CHECKPOINT_DIR}/${tag}.done"
}

list_checkpoints() {
    echo "=== Completed checkpoints (${CHECKPOINT_DIR}) ==="
    if [ -d "${CHECKPOINT_DIR}" ] && ls "${CHECKPOINT_DIR}"/*.done &>/dev/null; then
        for f in $(ls "${CHECKPOINT_DIR}"/*.done | sort); do
            TAG=$(basename "${f}" .done)
            TIME=$(cat "${f}" 2>/dev/null || echo "?")
            printf "  %-50s %s\n" "${TAG}" "${TIME}"
        done
    else
        echo "  (none)"
    fi
}

# ------------------------------------------------------------------------------
# 初始化目录
# ------------------------------------------------------------------------------
init_dirs() {
    mkdir -p "${DIR_LOGS}"
    mkdir -p "${DIR_01_HIFICCL}/unitigs"
    mkdir -p "${DIR_02_PHASING}"/{reference,alignment,variants,phased/per_chr}
    mkdir -p "${DIR_03_KMERS}"/{hap_consensus,kmc_db,specific,dumps}
    mkdir -p "${DIR_04_CLASSIFICATION}"
    mkdir -p "${DIR_05_HAPLOTYPES}"/{H1,H2,H3,H4,shared}
    mkdir -p "${DIR_06_SCAFFOLDING}"/{H1,H2,H3,H4}
    mkdir -p "${DIR_07_PURGE}"/{busco,alignment,analysis,purged}
    mkdir -p "${DIR_08_FINAL}"/{genomes,busco,qc,mcscanx}
}

# ------------------------------------------------------------------------------
# BUSCO 参数
# ------------------------------------------------------------------------------
export BUSCO_LINEAGE="eudicots_odb10"       # 苜蓿用 eudicots_odb10
export BUSCO_DOWNLOADS="${WORKDIR}/busco_downloads"
export BUSCO="busco"

# ------------------------------------------------------------------------------
# PurgeGrass 去冗余参数
# ------------------------------------------------------------------------------
export PURGE_ALIGN_COV="0.70"       # 自比对覆盖率阈值
export PURGE_MIN_UNIQUE="300000"    # 最小独特区域长度 (300Kb)

# ------------------------------------------------------------------------------
# MCScanX 共线性参数 (可选, 需单独安装)
# ------------------------------------------------------------------------------
export MCSCANX="MCScanX"
export MCSCANX_ENABLED="false"      # 设为 true 启用共线性分析
export MCSCANX_SYNTENY_N=5
