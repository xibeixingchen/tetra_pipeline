#!/bin/bash
# ==============================================================================
# TetraPhase v4.1 — Configuration File
# 同源四倍体苜蓿基因组分相组装 · 配置文件
#
# v4.1 新增:
#   TRANSCRIPTOME_CDS          转录组 CDS 路径（Step 0 必填）
#   VITERBI_*                  Viterbi 路径线程化参数
#   STEP65_*                   Step 6.5 诊断反馈参数
#   MCSCANX_* (已升级为必须)   MCScanX 共线性分析
#   GMAP                       GMAP 比对工具
#   DIAMOND                    DIAMOND 全对全比对
#
# QUICK START:
#   1. Set WORKDIR, HIFI_READS, REFERENCE, TRANSCRIPTOME_CDS below
#   2. Run: bash run_all.sh
#   3. After Step 1.5, check depth histogram and confirm BASE_VALUE
# ==============================================================================

# ------------------------------------------------------------------------------
# Required paths (MUST edit before running)
# ------------------------------------------------------------------------------
export WORKDIR="/home/jiazc/work/hifisam_assem/tetra_hificcl"
export HIFI_READS="/media/jiazc/新加卷1/pan_alfalfa/hifi_raw/SRR31693285.fastq.gz"
export REFERENCE="/home/jiazc/data16t/alfalfa_genome/zm4_t2t/zm4_nearT2T.hap1.fa"           # T2T-quality single haplotype ref

# v4.1: 转录组 CDS（必填，用于锚点注入和 MCScanX 共线性）
# 若无 CDS 可提供 Trinity/StringTie 组装的转录本 FASTA
export TRANSCRIPTOME_CDS="/home/jiazc/work/hifisam_assem/ref_cds/ref_cds.fna"

# ------------------------------------------------------------------------------
# Software paths (adjust if not in PATH)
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
export PANDEPTH="pandepth"      # set empty ("") to use samtools fallback
export GFFREAD="gffread"        # v4.1: gffread for protein extraction from GFF

# v4.1: GMAP and DIAMOND for transcriptome alignment and synteny
export GMAP="gmap"
export GMAP_BUILD="gmap_build"
export DIAMOND="diamond"
export MCSCANX="MCScanX"

# ------------------------------------------------------------------------------
# Global parameters
# ------------------------------------------------------------------------------
export THREADS=58
export PLOIDY=4
export KMER_SIZE=41

# Conda environment that has WhatsHap installed
export WHATSHAP_CONDA_ENV="whatshap-dev"

# ------------------------------------------------------------------------------
# BASE_VALUE — haploid peak depth (★ Key parameter ★)
# AUTO-DETECTED in Step 1.5. Value below is fallback only.
# ------------------------------------------------------------------------------
export BASE_VALUE=7
export DOSAGE_WINDOW=10000      # bp, window size for depth calculation

# Dosage class boundaries (multipliers of BASE_VALUE)
export DOSAGE_HAPLO_LOW=0.5
export DOSAGE_HAPLO_HIGH=1.5
export DOSAGE_DIPLO_HIGH=2.5
export DOSAGE_TRIPLO_HIGH=3.5
export DOSAGE_TETRA_HIGH=4.5

# ------------------------------------------------------------------------------
# Chromosome names
# ------------------------------------------------------------------------------
export CHROMOSOMES="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8"
export REAL_CHROMOSOMES="chr1_1 chr2_1 chr3_1 chr4_1 chr5_1 chr6_1 chr7_1 chr8_1"
export LOW_DIV_CHR="chr6_1"    # low-divergence chr (expected poor phasing)

export HIFICCL_MODE="n"        # n = linear reference mode

# ------------------------------------------------------------------------------
# Variant calling parameters
# ------------------------------------------------------------------------------
export MIN_QUAL=20
export MIN_DP=10
export MIN_ALT_COUNT=2
export MIN_ALT_FRACTION=0.1

export FB_THREADS=45
export FB_CHUNK_SIZE=10000000   # 10 Mb per region

# ------------------------------------------------------------------------------
# K-mer parameters
# ------------------------------------------------------------------------------
export KMER_MIN_DEPTH=1
export KMER_MAX_DEPTH=1

# ------------------------------------------------------------------------------
# Unitig classification parameters
# ------------------------------------------------------------------------------
export MIN_KMER_HITS=10
export RATIO_THRESHOLD=0.8

# EM depth-prior weight (Step 4)
export EM_DEPTH_PRIOR_WEIGHT=1.0
export EM_MIN_POST=0.15

# ------------------------------------------------------------------------------
# GFA Belief Propagation parameters (Step 4.5)
# ------------------------------------------------------------------------------
export BP_ITERATIONS=10
export BP_ALPHA=0.30
export BP_ANCHOR_THRESHOLD=0.90
export BP_MIN_OVERLAP=0

# ------------------------------------------------------------------------------
# v4.1: Transcriptome anchor injection (Step 4.5 升级)
# ------------------------------------------------------------------------------
# GMAP 比对最低一致性阈值（>= 此值 → high confidence 锚点）
export TRANSCRIPTOME_ANCHOR_MIN_ID="0.95"
# GMAP 比对最低覆盖度阈值
export TRANSCRIPTOME_ANCHOR_MIN_COV="0.90"
# 中等锚点（0.85 <= id < 0.95）的 emission boost 系数
export BP_TRANSCRIPTOME_BOOST="0.30"

# ------------------------------------------------------------------------------
# v4.1: Viterbi path threading (Step 4.6 新增)
# ------------------------------------------------------------------------------
# 同一单倍型延续概率（HMM stay probability）
export VITERBI_P_STAY="0.97"
# 单倍型切换概率（每条路径）
export VITERBI_P_SWITCH="0.01"
# 按染色体并发的进程数
export VITERBI_THREADS="8"

# ------------------------------------------------------------------------------
# v4.1: Step 6.5 诊断反馈参数
# ------------------------------------------------------------------------------
# 触发局部 Viterbi 重跑的约束最低置信度（high / medium）
export STEP65_MIN_CONFIDENCE="high"
# MCScanX 共线性断裂判定的最少基因数
export MCSCANX_MIN_GENE_BREAK="5"
# 跨单倍型 PAF：判断可疑 scaffold 的最低覆盖度
export STEP65_PAF_COV_THRESH="0.80"
# 是否启用 Step 6.5 自动局部重跑（true/false）
export STEP65_AUTO_RERUN="true"

# ------------------------------------------------------------------------------
# MCScanX synteny (v4.1: required when TRANSCRIPTOME_CDS is set)
# ------------------------------------------------------------------------------
export MCSCANX_ENABLED="true"   # v4.1: auto-enabled when CDS available
export MCSCANX_SYNTENY_N=5

# ------------------------------------------------------------------------------
# BUSCO parameters
# ------------------------------------------------------------------------------
export BUSCO_LINEAGE="eudicots_odb10"
export BUSCO_DOWNLOADS="${WORKDIR}/busco_downloads"

# ------------------------------------------------------------------------------
# Purge parameters
# ------------------------------------------------------------------------------
export PURGE_ALIGN_COV="0.90"
export PURGE_MIN_UNIQUE="0"

# ------------------------------------------------------------------------------
# GPU acceleration (optional)
# ------------------------------------------------------------------------------
export USE_CUDA="ture"
export CUDA_DEVICE="0"

# ==============================================================================
# Output directories (auto-derived from WORKDIR)
# ==============================================================================
export DIR_015_DOSAGE="${WORKDIR}/015_dosage"
export DIR_00_TRANSCRIPTOME="${WORKDIR}/00_transcriptome"   # v4.1 new
export DIR_01_HIFICCL="${WORKDIR}/01_hificcl"
export DIR_02_PHASING="${WORKDIR}/02_phasing"
export DIR_03_KMERS="${WORKDIR}/03_kmers"
export DIR_04_CLASSIFICATION="${WORKDIR}/04_classification"
export DIR_05_HAPLOTYPES="${WORKDIR}/05_haplotypes"
export DIR_06_SCAFFOLDING="${WORKDIR}/06_scaffolded"
export DIR_065_DIAGNOSIS="${WORKDIR}/065_diagnosis"          # v4.1 new
export DIR_07_PURGE="${WORKDIR}/07_purge"
export DIR_08_FINAL="${WORKDIR}/08_final"
export DIR_LOGS="${WORKDIR}/logs"

# Python script directory (auto-detected from config.sh location)
export SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.."; pwd)"
export PYTHON_DIR="${SCRIPT_DIR}/python"

# ==============================================================================
# Logging helpers
# ==============================================================================
log_info()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO]  $1"; }
log_warn()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [WARN]  $1" >&2; }
log_error() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] $1" >&2; }
log_step()  {
    echo ""
    echo "============================================================"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
    echo "============================================================"
}

# ==============================================================================
# Checkpoint system
# ==============================================================================
export CHECKPOINT_DIR="${DIR_LOGS}/checkpoints"

is_done()   { [ -f "${CHECKPOINT_DIR}/${1}.done" ]; }
mark_done() { mkdir -p "${CHECKPOINT_DIR}"; date '+%Y-%m-%d %H:%M:%S' > "${CHECKPOINT_DIR}/${1}.done"; }
clear_done(){ rm -f "${CHECKPOINT_DIR}/${1}.done"; }

list_checkpoints() {
    echo "=== Completed checkpoints: ${CHECKPOINT_DIR} ==="
    if ls "${CHECKPOINT_DIR}"/*.done &>/dev/null 2>&1; then
        for f in $(ls "${CHECKPOINT_DIR}"/*.done | sort); do
            printf "  %-50s %s\n" "$(basename "${f}" .done)" "$(cat "${f}")"
        done
    else
        echo "  (none)"
    fi
}

# ==============================================================================
# Directory initialisation
# ==============================================================================
init_dirs() {
    mkdir -p "${DIR_LOGS}"
    mkdir -p "${DIR_00_TRANSCRIPTOME}"/{gmap_db,gff,protein,anchors}   # v4.1
    mkdir -p "${DIR_015_DOSAGE}"/{bam,depth,plots}
    mkdir -p "${DIR_01_HIFICCL}/unitigs"
    mkdir -p "${DIR_02_PHASING}"/{reference,alignment,variants/{regions,parts},phased/per_chr}
    mkdir -p "${DIR_03_KMERS}"/{hap_consensus,kmc_db,specific,dumps}
    mkdir -p "${DIR_04_CLASSIFICATION}"
    mkdir -p "${DIR_05_HAPLOTYPES}"/{H1,H2,H3,H4}
    mkdir -p "${DIR_06_SCAFFOLDING}"/{H1,H2,H3,H4}
    mkdir -p "${DIR_065_DIAGNOSIS}"/{busco,paf,mcscanx,constraints}    # v4.1
    mkdir -p "${DIR_07_PURGE}"/{busco,alignment,purged}
    mkdir -p "${DIR_08_FINAL}"/{genomes,busco,qc}
}
