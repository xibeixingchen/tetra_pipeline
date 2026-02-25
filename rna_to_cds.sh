#!/bin/bash
# ==============================================================================
# rna_to_cds.sh — RNA-seq → CDS FASTA (TetraPhase v4.1 Step 0 输入)
#
# 流程:
#   fastp (质控) → Trinity (转录组组装) → TransDecoder (CDS 预测)
#
# 输出:
#   ${OUTDIR}/transdecoder/Trinity.fasta.transdecoder.cds  ← Step 0 输入
#
# 用法:
#   bash rna_to_cds.sh
# ==============================================================================
set -euo pipefail

# ── 路径配置 ─────────────────────────────────────────────────────────────────
RNA_R1="/media/jiazc/新加卷1/pan_alfalfa/rna_fq/SRR32501347_1.fastq.gz"
RNA_R2="/media/jiazc/新加卷1/pan_alfalfa/rna_fq/SRR32501347_2.fastq.gz"
OUTDIR="/home/jiazc/work/hifisam_assem/rna_pipeline"
THREADS=32
MAX_MEM="64G"     # Trinity 最大内存，根据服务器调整

# ── 颜色日志 ──────────────────────────────────────────────────────────────────
log()  { echo "[$(date '+%H:%M:%S')] $*"; }
info() { echo -e "[$(date '+%H:%M:%S')] \033[32m[INFO]\033[0m  $*"; }
warn() { echo -e "[$(date '+%H:%M:%S')] \033[33m[WARN]\033[0m  $*"; }
err()  { echo -e "[$(date '+%H:%M:%S')] \033[31m[ERROR]\033[0m $*" >&2; exit 1; }
step() { echo ""; echo -e "\033[1;36m============================================================\033[0m";
         echo -e "\033[1;36m  $*\033[0m";
         echo -e "\033[1;36m============================================================\033[0m"; }

# checkpoint 机制（与 TetraPhase 保持一致）
CKPT_DIR="${OUTDIR}/checkpoints"
is_done()  { [ -f "${CKPT_DIR}/$1.done" ]; }
mark_done() { mkdir -p "${CKPT_DIR}"; touch "${CKPT_DIR}/$1.done"; }

# ── 工具检查 ──────────────────────────────────────────────────────────────────
for tool in fastp Trinity TransDecoder.LongOrfs TransDecoder.Predict; do
    command -v "$tool" &>/dev/null || err "$tool not found. Run: conda activate rna_tools"
done

# ── 目录 ──────────────────────────────────────────────────────────────────────
mkdir -p "${OUTDIR}"/{clean,trinity,transdecoder,logs}
info "Output directory: ${OUTDIR}"
info "Threads: ${THREADS}  Max memory: ${MAX_MEM}"

# ── 输入检查 ──────────────────────────────────────────────────────────────────
[ -f "${RNA_R1}" ] || err "R1 not found: ${RNA_R1}"
[ -f "${RNA_R2}" ] || err "R2 not found: ${RNA_R2}"
R1_SIZE=$(du -sh "${RNA_R1}" | cut -f1)
R2_SIZE=$(du -sh "${RNA_R2}" | cut -f1)
info "R1: ${RNA_R1} (${R1_SIZE})"
info "R2: ${RNA_R2} (${R2_SIZE})"

T_TOTAL=$(date +%s)

# ==============================================================================
# Part 1: fastp 质控
# ==============================================================================
step "Part 1: fastp Quality Control"

CLEAN_R1="${OUTDIR}/clean/SRR31693285_1.clean.fq.gz"
CLEAN_R2="${OUTDIR}/clean/SRR31693285_2.clean.fq.gz"

if is_done "fastp"; then
    info "[skip] fastp already done"
else
    T0=$(date +%s)
    fastp \
        -i "${RNA_R1}" \
        -I "${RNA_R2}" \
        -o "${CLEAN_R1}" \
        -O "${CLEAN_R2}" \
        --thread "${THREADS}" \
        --detect_adapter_for_pe \
        --correction \
        --cut_right \
        --cut_right_mean_quality 20 \
        --length_required 50 \
        --json "${OUTDIR}/logs/fastp.json" \
        --html "${OUTDIR}/logs/fastp.html" \
        2>&1 | tee "${OUTDIR}/logs/fastp.log"
    info "fastp done in $(( $(date +%s) - T0 ))s"

    # 读取过滤统计
    PASS=$(grep "passed filter" "${OUTDIR}/logs/fastp.log" 2>/dev/null | tail -1 || true)
    [ -n "${PASS}" ] && info "  ${PASS}"
    mark_done "fastp"
fi

# ==============================================================================
# Part 2: Trinity 转录组组装
# ==============================================================================
step "Part 2: Trinity De Novo Assembly"

TRINITY_FA="${OUTDIR}/trinity/Trinity.fasta"
TRINITY_MAP="${OUTDIR}/trinity/Trinity.fasta.gene_trans_map"

if is_done "trinity"; then
    info "[skip] Trinity already done"
    N_TRANS=$(grep -c "^>" "${TRINITY_FA}" 2>/dev/null || echo "?")
    info "  Existing transcripts: ${N_TRANS}"
else
    T0=$(date +%s)
    info "Starting Trinity (this may take 1-4 hours)..."

    Trinity \
        --seqType fq \
        --left  "${CLEAN_R1}" \
        --right "${CLEAN_R2}" \
        --max_memory "${MAX_MEM}" \
        --CPU "${THREADS}" \
        --output "${OUTDIR}/trinity" \
        --full_cleanup \
        2>&1 | tee "${OUTDIR}/logs/trinity.log"

    DT=$(( $(date +%s) - T0 ))
    info "Trinity done in $((DT/3600))h $(((DT%3600)/60))m"

    [ -f "${TRINITY_FA}" ] || err "Trinity.fasta not found — check log: ${OUTDIR}/logs/trinity.log"
    N_TRANS=$(grep -c "^>" "${TRINITY_FA}")
    info "  Assembled transcripts: ${N_TRANS}"
    mark_done "trinity"
fi

# ==============================================================================
# Part 3: TransDecoder CDS 预测
# ==============================================================================
step "Part 3: TransDecoder CDS Prediction"

TD_DIR="${OUTDIR}/transdecoder"
CDS_OUT="${TD_DIR}/Trinity.fasta.transdecoder.cds"

if is_done "transdecoder"; then
    info "[skip] TransDecoder already done"
    N_CDS=$(grep -c "^>" "${CDS_OUT}" 2>/dev/null || echo "?")
    info "  Existing CDS: ${N_CDS}"
else
    T0=$(date +%s)
    cd "${TD_DIR}"

    # 软链接 Trinity.fasta 到工作目录（TransDecoder 在当前目录输出）
    ln -sf "${TRINITY_FA}" ./Trinity.fasta
    [ -f "${TRINITY_MAP}" ] && ln -sf "${TRINITY_MAP}" ./Trinity.fasta.gene_trans_map

    # Step A: 提取最长 ORF（最短 100 aa = 300 bp）
    info "TransDecoder Step A: Extract long ORFs (min 100 aa)..."
    TransDecoder.LongOrfs \
        -t Trinity.fasta \
        --gene_trans_map Trinity.fasta.gene_trans_map \
        -m 100 \
        2>&1 | tee "${OUTDIR}/logs/transdecoder_longorf.log"

    # Step B: 预测编码区（每条转录本只保留最佳 ORF）
    info "TransDecoder Step B: Predict coding regions..."
    TransDecoder.Predict \
        -t Trinity.fasta \
        --single_best_only \
        --cpu "${THREADS}" \
        2>&1 | tee "${OUTDIR}/logs/transdecoder_predict.log"

    DT=$(( $(date +%s) - T0 ))
    info "TransDecoder done in $((DT/60))m"

    [ -f "Trinity.fasta.transdecoder.cds" ] || \
        err "TransDecoder CDS not found — check log"

    N_CDS=$(grep -c "^>" Trinity.fasta.transdecoder.cds)
    N_PEP=$(grep -c "^>" Trinity.fasta.transdecoder.pep 2>/dev/null || echo "?")
    info "  CDS sequences: ${N_CDS}"
    info "  Protein sequences: ${N_PEP}"

    # 复制最终输出到 transdecoder 目录根
    cp Trinity.fasta.transdecoder.cds "${CDS_OUT}"
    cp Trinity.fasta.transdecoder.pep "${TD_DIR}/Trinity.fasta.transdecoder.pep" 2>/dev/null || true

    cd - > /dev/null
    mark_done "transdecoder"
fi

# ==============================================================================
# 汇总 & 下一步提示
# ==============================================================================
DT_TOTAL=$(( $(date +%s) - T_TOTAL ))
echo ""
echo "========================================================================"
echo "  RNA → CDS Pipeline Complete"
echo "========================================================================"
echo "  Total time:  $((DT_TOTAL/3600))h $(((DT_TOTAL%3600)/60))m"
echo ""
echo "  输出文件:"
echo "    QC report:    ${OUTDIR}/logs/fastp.html"
echo "    Transcripts:  ${TRINITY_FA}"
echo "    CDS FASTA:    ${CDS_OUT}"
echo "    Protein:      ${TD_DIR}/Trinity.fasta.transdecoder.pep"
echo ""
N_CDS_FINAL=$(grep -c "^>" "${CDS_OUT}" 2>/dev/null || echo "?")
echo "  CDS 总数: ${N_CDS_FINAL}"
echo ""
echo "========================================================================"
echo "  下一步: 配置 config.sh 并运行 Step 0"
echo "========================================================================"
echo ""
echo "  # 编辑 config.sh，设置 TRANSCRIPTOME_CDS:"
echo "  nano /home/jiazc/work/hifisam_assem/TetraPhase_v4.1/config/config.sh"
echo ""
echo "  # 修改这一行:"
echo "  export TRANSCRIPTOME_CDS=\"${CDS_OUT}\""
echo ""
echo "  # 然后运行 Step 0:"
echo "  cd /home/jiazc/work/hifisam_assem/TetraPhase_v4.1"
echo "  bash run_all.sh --only 0"
echo "========================================================================"
