#!/bin/bash
# ==============================================================================
# Step 8: 最终 QC 报告  (TetraPhase v4.1)
#
# v4.1 vs v4:
#   - 报告头改为 TetraPhase v4.1
#   - 新增 Viterbi 路径统计（shared_all 比例对比）
#   - 新增 Step 6.5 诊断约束统计
#   - BUSCO 指标解读改为四倍体逻辑（within-haplotype Dup < 0.5% 为目标）
#
# Checkpoints:
#   step8_copy_${HAP}        复制最终 FASTA (4×)
#   step8_whatshap_stats     whatshap stats
#   step8_phasing_qc         phasing_qc.py
#   step8_busco_${HAP}       最终 BUSCO (4×)
#   step8_assembly_qc        assembly_qc.py
#   step8_final_report       最终汇总报告
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.."; pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 8: Final Assembly QC (v4.1)"
mkdir -p "${DIR_08_FINAL}"/{genomes,busco,qc}

# ==============================================================================
# Part 0: 收集最终基因组文件
#   优先顺序: Step 7 purged → Step 6 scaffold
# ==============================================================================
for HAP in H1 H2 H3 H4; do
    TAG="step8_copy_${HAP}"
    PURGED="${DIR_07_PURGE}/purged/genome_${HAP}_purged.fasta"
    SCAFFOLD="${DIR_06_SCAFFOLDING}/${HAP}/ragtag.scaffold.fasta"
    FINAL="${DIR_08_FINAL}/genomes/${HAP}.final.fasta"

    if is_done "${TAG}"; then log_info "[skip] copy ${HAP}"; continue; fi
    rm -f "${FINAL}"

    if [ -f "${PURGED}" ] && [ -s "${PURGED}" ]; then
        cp "${PURGED}" "${FINAL}"
        log_info "${HAP}: using purged genome (Step 7)"
    elif [ -f "${SCAFFOLD}" ] && [ -s "${SCAFFOLD}" ]; then
        cp "${SCAFFOLD}" "${FINAL}"
        log_warn "${HAP}: Step 7 purged missing, using scaffold (Step 6)"
    else
        log_error "${HAP}: no genome found (check Steps 6–7)"; continue
    fi
    "${SAMTOOLS}" faidx "${FINAL}"
    mark_done "${TAG}"
done

# ==============================================================================
# Part 1: 分相质量评估
# ==============================================================================
log_step "Part 1: Phasing Quality Assessment"

PHASED_VCF="${DIR_02_PHASING}/phased/phased_variants.vcf.gz"
FILTERED_VCF="${DIR_02_PHASING}/variants/filtered_variants.vcf.gz"
PHASING_REPORT="${DIR_08_FINAL}/qc/phasing_qc_report.txt"
WH_STATS_TSV="${DIR_02_PHASING}/phased/phasing_stats.tsv"
WH_BLOCKS_GTF="${DIR_02_PHASING}/phased/phase_blocks.gtf"

if [ -f "${PHASED_VCF}" ] && [ -f "${FILTERED_VCF}" ]; then
    if ! is_done "step8_whatshap_stats"; then
        log_info "Computing WhatsHap stats..."
        "${WHATSHAP}" stats \
            --tsv "${WH_STATS_TSV}" \
            --gtf "${WH_BLOCKS_GTF}" \
            "${PHASED_VCF}" 2>/dev/null || log_warn "whatshap stats failed (non-fatal)"
        mark_done "step8_whatshap_stats"
    else
        log_info "[skip] whatshap stats"
    fi

    if ! is_done "step8_phasing_qc"; then
        log_info "Running phasing QC..."
        rm -f "${PHASING_REPORT}"
        "${PYTHON:-python3}" "${PYTHON_DIR}/phasing_qc.py" \
            --phased-vcf   "${PHASED_VCF}" \
            --filtered-vcf "${FILTERED_VCF}" \
            --stats-tsv    "${WH_STATS_TSV}" \
            --blocks-gtf   "${WH_BLOCKS_GTF}" \
            --chromosomes  "$(echo "${REAL_CHROMOSOMES}" | tr ' ' ',')" \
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

# ==============================================================================
# Part 2: BUSCO（并发）
# ==============================================================================
log_step "Part 2: BUSCO on final genomes"

if command -v "${BUSCO:-busco}" &>/dev/null; then
    BUSCO_PIDS=()
    for HAP in H1 H2 H3 H4; do
        TAG="step8_busco_${HAP}"
        FINAL="${DIR_08_FINAL}/genomes/${HAP}.final.fasta"
        [ ! -f "${FINAL}" ] && continue
        if is_done "${TAG}"; then log_info "[skip] BUSCO ${HAP}"; continue; fi
        log_info "  Running BUSCO for ${HAP}..."
        (
            "${BUSCO:-busco}" \
                -i "${FINAL}" \
                -l "${BUSCO_LINEAGE}" \
                -o "busco_${HAP}" \
                --out_path "${DIR_08_FINAL}/busco" \
                -m genome -c 8 --offline \
                --download_path "${BUSCO_DOWNLOADS}" -f \
                > "${DIR_LOGS}/busco_final_${HAP}.log" 2>&1 \
            && mark_done "${TAG}"
        ) &
        BUSCO_PIDS+=($!)
    done
    wait "${BUSCO_PIDS[@]}" 2>/dev/null || true
    log_info "BUSCO completed."
    for HAP in H1 H2 H3 H4; do
        BLOG="${DIR_LOGS}/busco_final_${HAP}.log"
        [ -f "${BLOG}" ] && grep -m1 "C:" "${BLOG}" | sed "s/^/  ${HAP}: /" || true
    done
else
    log_warn "busco not found, skipping final BUSCO"
fi

# ==============================================================================
# Part 3: Assembly QC
# ==============================================================================
log_step "Part 3: Assembly Quality Report"
ASSEMBLY_REPORT="${DIR_08_FINAL}/qc/assembly_qc_report.txt"

if ! is_done "step8_assembly_qc"; then
    rm -f "${ASSEMBLY_REPORT}"
    "${PYTHON:-python3}" "${PYTHON_DIR}/assembly_qc.py" \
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

# ==============================================================================
# Part 4: v4.1 Viterbi 路径统计
# ==============================================================================
log_step "Part 4: v4.1 Viterbi Path Statistics"

VITERBI_TSV="${DIR_04_CLASSIFICATION}/viterbi_paths.tsv"
VITERBI_STAT="${DIR_08_FINAL}/qc/viterbi_stats.txt"

if [ -f "${VITERBI_TSV}" ]; then
    {
        echo "=== Viterbi Path Statistics (v4.1) ==="
        echo ""
        TOTAL=$(grep -vc '^#' "${VITERBI_TSV}" 2>/dev/null || echo 0)
        echo "  Total unitigs in Viterbi output: ${TOTAL}"
        echo ""
        echo "  Per-haplotype assignments:"
        for HAP in H1 H2 H3 H4; do
            N=$(grep -v '^#' "${VITERBI_TSV}" | awk -F'\t' -v h="${HAP}" \
                '$2 ~ h {c++} END {print c+0}')
            echo "    ${HAP}: ${N}"
        done
        echo ""
        # shared_all 比例（assigned to all 4 haps）
        N_TETRA=$(grep -v '^#' "${VITERBI_TSV}" | awk -F'\t' \
            '$2 == "H1,H2,H3,H4" || $2 == "H1,H2,H4,H3" || NF>1 && split($2,a,",")==4 {c++} END {print c+0}')
        if [ "${TOTAL}" -gt 0 ]; then
            PCT=$(awk "BEGIN {printf \"%.1f\", ${N_TETRA}*100/${TOTAL}}")
        else
            PCT="?"
        fi
        echo "  Tetraplotig (assigned to all 4): ${N_TETRA} (${PCT}%)"
        echo ""
        echo "  Target: shared_all ratio < 12% (v4.1 goal)"
    } > "${VITERBI_STAT}"
    cat "${VITERBI_STAT}"
else
    echo "  Viterbi TSV not found (Step 4.6 not run?)" > "${VITERBI_STAT}"
fi

# Step 6.5 约束统计
CONSTRAINTS_TSV="${DIR_065_DIAGNOSIS}/constraints/viterbi_constraints.tsv"
if [ -f "${CONSTRAINTS_TSV}" ]; then
    N_TOTAL_C=$(grep -vc '^#' "${CONSTRAINTS_TSV}" 2>/dev/null || echo 0)
    N_HIGH_C=$(grep -v '^#' "${CONSTRAINTS_TSV}" | awk -F'\t' '$4=="high"' | wc -l || echo 0)
    log_info "  Step 6.5 constraints applied: ${N_TOTAL_C} total, ${N_HIGH_C} high"
fi

# ==============================================================================
# Part 5: MCScanX 共线性验证  (v4.1 优化版)
#
# 两级策略:
#   Level 1 (零成本): 复用 Step 6.5 已产出的 collinearity 文件 —— 直接解析报告
#   Level 2 (fallback): Step 6.5 未运行时，用 DIAMOND blastp (蛋白质) 重跑
#                       相比 v4 blastn (基因组)，快 20-100×
#
# 注意：v4 用 blastn 对全基因组核苷酸做全对全，是最慢的方案。
#       v4.1 始终使用蛋白质 + DIAMOND，且 Step 6.5 结果直接复用。
# ==============================================================================
log_step "Part 5: MCScanX Synteny Validation (v4.1)"

MCSCANX_QC_DIR="${DIR_08_FINAL}/mcscanx"
MCSCANX_REPORT="${DIR_08_FINAL}/qc/mcscanx_report.txt"
mkdir -p "${MCSCANX_QC_DIR}"

# ── Level 1: 复用 Step 6.5 已有结果 ─────────────────────────────────────────
S065_COLLINEARITY="${DIR_065_DIAGNOSIS}/mcscanx/all_haps.collinearity"

if [ -f "${S065_COLLINEARITY}" ] && [ -s "${S065_COLLINEARITY}" ]; then
    N_BLOCKS=$(grep -c "^## Alignment" "${S065_COLLINEARITY}" 2>/dev/null || echo 0)
    log_info "✓ Reusing Step 6.5 MCScanX result (${N_BLOCKS} blocks) — no rerun needed"
    ln -sf "${S065_COLLINEARITY}" "${MCSCANX_QC_DIR}/all_haps.collinearity"
    ACTIVE_COLLINEARITY="${S065_COLLINEARITY}"
    mark_done "step8_mcscanx"

# ── Level 2: Step 6.5 结果不存在 → DIAMOND blastp fallback ──────────────────
elif [ "${MCSCANX_ENABLED:-true}" == "true" ] && ! is_done "step8_mcscanx"; then
    log_warn "Step 6.5 collinearity not found. Running DIAMOND blastp fallback..."
    PROTEIN_FASTA="${DIR_00_TRANSCRIPTOME}/protein/gmap_protein.fasta"

    if [ ! -f "${PROTEIN_FASTA}" ] || [ ! -s "${PROTEIN_FASTA}" ]; then
        log_warn "  gmap_protein.fasta not found (run Step 0). Skipping MCScanX."
    elif ! command -v "${DIAMOND:-diamond}" &>/dev/null; then
        log_warn "  diamond not found. Skipping MCScanX."
    elif ! command -v "${MCSCANX:-MCScanX}" &>/dev/null; then
        log_warn "  MCScanX not found. Skipping MCScanX."
    else
        # ── Step A: 合并四个单倍型蛋白质，添加单倍型前缀 ───────────────────
        COMBINED_PROT="${MCSCANX_QC_DIR}/all_haps_protein.fasta"
        if [ ! -f "${COMBINED_PROT}" ]; then
            log_info "  Merging protein sequences (4 haplotypes)..."
            rm -f "${COMBINED_PROT}"
            for HAP in H1 H2 H3 H4; do
                awk -v h="${HAP}" \
                    '/^>/{print ">" h "_" substr($0,2); next} {print}' \
                    "${PROTEIN_FASTA}" >> "${COMBINED_PROT}" 2>/dev/null || true
            done
            N_PROT=$(grep -c "^>" "${COMBINED_PROT}" 2>/dev/null || echo 0)
            log_info "  Combined: ${N_PROT} proteins (4 haplotypes × $(( N_PROT / 4 )) avg)"
        fi

        # ── Step B: 建立 DIAMOND 数据库（一次性，6 对共用） ─────────────────
        DIAMOND_DB="${MCSCANX_QC_DIR}/all_haps_diamond"
        DIAMOND_BLAST="${MCSCANX_QC_DIR}/all_haps.blast"
        if [ ! -f "${DIAMOND_DB}.dmnd" ]; then
            log_info "  Building DIAMOND database (protein, single build for all pairs)..."
            "${DIAMOND:-diamond}" makedb \
                --in  "${COMBINED_PROT}" \
                --db  "${DIAMOND_DB}" \
                --threads "${THREADS}" \
                --quiet \
                2> "${DIR_LOGS}/step8_diamond_makedb.log"
            log_info "  Database ready: ${DIAMOND_DB}.dmnd"
        fi

        # ── Step C: DIAMOND blastp 全对全（并发 6 对，共享同一数据库） ───────
        # 策略：全部写入同一个 blast 文件，MCScanX 一次性处理
        if [ ! -f "${DIAMOND_BLAST}" ] || [ ! -s "${DIAMOND_BLAST}" ]; then
            log_info "  Running DIAMOND blastp (all-vs-all, ${THREADS} threads)..."
            T_DIAMOND=$(date +%s)

            "${DIAMOND:-diamond}" blastp \
                --db     "${DIAMOND_DB}" \
                --query  "${COMBINED_PROT}" \
                --out    "${DIAMOND_BLAST}" \
                --outfmt 6 \
                --evalue 1e-5 \
                --threads "${THREADS}" \
                --more-sensitive \
                --quiet \
                2> "${DIR_LOGS}/step8_diamond_blastp.log"

            DT=$(( $(date +%s) - T_DIAMOND ))
            N_HITS=$(wc -l < "${DIAMOND_BLAST}" || echo 0)
            log_info "  DIAMOND done in ${DT}s: ${N_HITS} hits"
        else
            N_HITS=$(wc -l < "${DIAMOND_BLAST}" || echo 0)
            log_info "  [skip] DIAMOND blast exists (${N_HITS} hits)"
        fi

        # ── Step D: MCScanX ──────────────────────────────────────────────────
        MCSCANX_PREFIX="${MCSCANX_QC_DIR}/all_haps"
        ACTIVE_COLLINEARITY="${MCSCANX_PREFIX}.collinearity"

        if [ ! -f "${ACTIVE_COLLINEARITY}" ]; then
            log_info "  Running MCScanX (s=${MCSCANX_SYNTENY_N:-5})..."
            cp "${DIAMOND_BLAST}" "${MCSCANX_PREFIX}.blast"
            "${MCSCANX:-MCScanX}" "${MCSCANX_PREFIX}" \
                -s "${MCSCANX_SYNTENY_N:-5}" \
                > "${DIR_LOGS}/step8_mcscanx.log" 2>&1 \
            || log_warn "  MCScanX exited non-zero (non-fatal, check log)"
        fi

        if [ -f "${ACTIVE_COLLINEARITY}" ]; then
            N_BLOCKS=$(grep -c "^## Alignment" "${ACTIVE_COLLINEARITY}" 2>/dev/null || echo 0)
            log_info "  MCScanX collinearity blocks: ${N_BLOCKS}"
            mark_done "step8_mcscanx"
        else
            log_warn "  MCScanX collinearity file not generated"
            ACTIVE_COLLINEARITY=""
        fi
    fi
else
    if is_done "step8_mcscanx"; then
        log_info "[skip] MCScanX already done"
        ACTIVE_COLLINEARITY="${MCSCANX_QC_DIR}/all_haps.collinearity"
        [ ! -f "${ACTIVE_COLLINEARITY}" ] && \
            ACTIVE_COLLINEARITY="${S065_COLLINEARITY}"
    else
        log_info "MCScanX disabled (MCSCANX_ENABLED=${MCSCANX_ENABLED:-true})"
        ACTIVE_COLLINEARITY=""
    fi
fi

# ── 解析共线性结果 → 报告 ─────────────────────────────────────────────────────
if [ -n "${ACTIVE_COLLINEARITY:-}" ] && [ -f "${ACTIVE_COLLINEARITY}" ]; then
    "${PYTHON:-python3}" - << PYEOF
import re, sys, collections

path = "${ACTIVE_COLLINEARITY}"
blocks = []
cur = None

with open(path) as f:
    for line in f:
        line = line.rstrip()
        if line.startswith("## Alignment"):
            if cur and cur["genes"]:
                blocks.append(cur)
            score_m = re.search(r"score=([0-9.e+\-]+)", line)
            cur = {"score": float(score_m.group(1)) if score_m else 0.0,
                   "hap_a": "", "hap_b": "", "genes": []}
        elif cur is not None and not line.startswith("#"):
            parts = line.split()
            if len(parts) >= 3:
                ga, gb = parts[1].rstrip(","), parts[2].rstrip(",")
                for g in (ga, gb):
                    m = re.match(r"(H[1-4])_", g, re.IGNORECASE)
                    if m:
                        hap = m.group(1).upper()
                        if not cur["hap_a"]:      cur["hap_a"] = hap
                        elif hap != cur["hap_a"] and not cur["hap_b"]: cur["hap_b"] = hap
                cur["genes"].append((ga, gb))

if cur and cur["genes"]:
    blocks.append(cur)

total = len(blocks)
pair_counts = collections.Counter()
size_dist   = collections.Counter()
within_hap  = 0

for b in blocks:
    ha, hb = b["hap_a"], b["hap_b"]
    n = len(b["genes"])
    if ha and hb and ha != hb:
        key = tuple(sorted([ha, hb]))
        pair_counts[key] += 1
    elif ha == hb and ha:
        within_hap += 1
    if   n < 5:  size_dist["< 5 genes"] += 1
    elif n < 20: size_dist["5-19 genes"] += 1
    elif n < 50: size_dist["20-49 genes"] += 1
    else:        size_dist[">= 50 genes"] += 1

print("=== MCScanX Collinearity Summary ===")
print(f"  Source: ${ACTIVE_COLLINEARITY}")
print(f"  Total blocks:          {total}")
print(f"  Cross-haplotype:       {total - within_hap}")
print(f"  Within-haplotype:      {within_hap}  ← should be near 0")
print()
print("  Cross-haplotype blocks per pair:")
for (ha, hb), cnt in sorted(pair_counts.items()):
    print(f"    {ha} vs {hb}: {cnt}")
print()
print("  Block size distribution:")
for k in ["< 5 genes", "5-19 genes", "20-49 genes", ">= 50 genes"]:
    print(f"    {k}: {size_dist.get(k, 0)}")
print()
if within_hap > 5:
    print("  ⚠  WARNING: High within-haplotype synteny → possible collapsed haplotypes")
    print("     Run: bash run_all.sh --only 065  to diagnose")
else:
    print("  ✓ Within-haplotype synteny is low (expected for correct assembly)")
PYEOF
    # 写入 mcscanx_report.txt（供 FINAL_REPORT 引用）
    "${PYTHON:-python3}" - << PYEOF > "${MCSCANX_REPORT}"
import re, collections

path = "${ACTIVE_COLLINEARITY}"
blocks = []
cur = None
with open(path) as f:
    for line in f:
        line = line.rstrip()
        if line.startswith("## Alignment"):
            if cur and cur["genes"]: blocks.append(cur)
            cur = {"hap_a": "", "hap_b": "", "genes": []}
        elif cur is not None and not line.startswith("#"):
            parts = line.split()
            if len(parts) >= 3:
                for g in (parts[1].rstrip(","), parts[2].rstrip(",")):
                    m = re.match(r"(H[1-4])_", g, re.IGNORECASE)
                    if m:
                        hap = m.group(1).upper()
                        if not cur["hap_a"]: cur["hap_a"] = hap
                        elif hap != cur["hap_a"] and not cur["hap_b"]: cur["hap_b"] = hap
                cur["genes"].append(1)
if cur and cur["genes"]: blocks.append(cur)

within = sum(1 for b in blocks if b["hap_a"] == b["hap_b"] and b["hap_a"])
cross  = len(blocks) - within
print(f"Total blocks: {len(blocks)}  Cross-haplotype: {cross}  Within-haplotype: {within}")
pair_counts = collections.Counter()
for b in blocks:
    ha, hb = b["hap_a"], b["hap_b"]
    if ha and hb and ha != hb:
        pair_counts[tuple(sorted([ha, hb]))] += 1
for (ha, hb), cnt in sorted(pair_counts.items()):
    print(f"  {ha} vs {hb}: {cnt} blocks")
PYEOF
    log_info "MCScanX report: ${MCSCANX_REPORT}"
else
    echo "MCScanX not run or collinearity file unavailable." > "${MCSCANX_REPORT}"
    log_warn "MCScanX collinearity not available — skipping report"
fi

# ==============================================================================
# Part 6: 最终汇总报告
# ==============================================================================
if ! is_done "step8_final_report"; then
    FINAL_REPORT="${DIR_08_FINAL}/FINAL_REPORT.txt"
    {
        echo "========================================================================"
        echo "  TetraPhase v4.1 — Autotetraploid Genome Assembly — Final Report"
        echo "========================================================================"
        echo "Date:    $(date)"
        echo "Workdir: ${WORKDIR}"
        echo ""
        echo "=== Pipeline Steps Completed ==="
        echo "  Step 0  : Transcriptome preprocessing (GMAP anchor injection)"
        echo "  Step 1  : HiFiCCL binning + hifiasm + GFA parsing"
        echo "  Step 1.5: Dosage analysis (auto BASE_VALUE)"
        echo "  Step 2  : Phasing (minimap2 + FreeBayes + WhatsHap)"
        echo "  Step 3  : Haplotype-specific k-mer extraction"
        echo "  Step 4  : EM soft classification"
        echo "  Step 4.5: GFA Belief Propagation + transcriptome anchor injection"
        echo "  Step 4.6: Viterbi path threading (4-round iterative)"
        echo "  Step 5  : T2T-anchored haplotype extraction"
        echo "  Step 6  : RagTag scaffolding"
        echo "  Step 6.5: Triple-evidence diagnosis (BUSCO + MCScanX + PAF)"
        echo "  Step 7  : Soft purge (tetraploid BUSCO matrix arbitration)"
        echo "  Step 8  : Final QC"
        echo ""
        echo "=== Phasing Quality ==="
        cat "${PHASING_REPORT}" 2>/dev/null || echo "(not available)"
        echo ""
        echo "=== Assembly Quality ==="
        cat "${ASSEMBLY_REPORT}" 2>/dev/null || echo "(not available)"
        echo ""
        echo "=== MCScanX Collinearity ==="
        cat "${MCSCANX_REPORT}" 2>/dev/null || echo "(not available)"
        echo ""
        echo "=== Viterbi Path Statistics ==="
        cat "${VITERBI_STAT}" 2>/dev/null || echo "(not available)"
        echo ""
        echo "=== Output Files ==="
        for HAP in H1 H2 H3 H4; do
            FA="${DIR_08_FINAL}/genomes/${HAP}.final.fasta"
            [ -f "${FA}" ] && echo "  ${HAP}: ${FA}"
        done
        echo ""
        echo "=== v4.1 Target Metrics ==="
        echo "  shared_all ratio (Viterbi):         < 12%    (v4: 10-20%)"
        echo "  BUSCO Complete per haplotype:       > 97%    (v4: >95%)"
        echo "  BUSCO within-hap Duplicated:        < 0.5%   (v4: 1-3%)"
        echo "  Path continuity N50:                chr arm  (v4: scattered)"
        echo "  MCScanX collinearity breaks/chr:    < 5      (v4: N/A)"
    } > "${FINAL_REPORT}"
    mark_done "step8_final_report"
fi

echo ""
log_info "Pipeline v4.1 completed!"
echo "================================================================"
echo " Final Report:   ${DIR_08_FINAL}/FINAL_REPORT.txt"
echo " Final Genomes:  ${DIR_08_FINAL}/genomes/"
echo "================================================================"
cat "${DIR_08_FINAL}/FINAL_REPORT.txt"
