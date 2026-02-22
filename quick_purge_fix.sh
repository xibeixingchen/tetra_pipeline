#!/bin/bash
# ==============================================================================
# quick_purge_fix.sh
# 快速修复脚本: 直接在现有 06_scaffolded 结果上进行去冗余
#
# 用法 (无需改流程):
#   cd /home/jiazc/work/hifisam_assem/tetra_hificcl
#   bash quick_purge_fix.sh
# ==============================================================================
set -e
set -o pipefail

WORKDIR="/home/jiazc/work/hifisam_assem/tetra_hificcl"
SCAFFOLD_DIR="${WORKDIR}/06_scaffolded"
OUTPUT_DIR="${WORKDIR}/08_purged_fixed"
THREADS=32
BUSCO_LINEAGE="eudicots_odb10"
BUSCO_DOWNLOADS="${WORKDIR}/busco_downloads"
ALIGN_COV_THRESHOLD=0.70
MIN_UNIQUE_LEN=300000

mkdir -p "${OUTPUT_DIR}"/{busco,alignment,analysis,purged,final}
cd "${WORKDIR}"

echo "============================================================"
echo "  Quick Purge Fix"
echo "============================================================"
echo "Input:  ${SCAFFOLD_DIR}"
echo "Output: ${OUTPUT_DIR}"
echo ""

# ============================================================================
# Step 1: BUSCO
# ============================================================================
echo ">>> Step 1: BUSCO Analysis"

for HAP in H1 H2 H3 H4; do
    BUSCO_OUT="${OUTPUT_DIR}/busco/busco_${HAP}"
    INPUT="${SCAFFOLD_DIR}/${HAP}/ragtag.scaffold.fasta"
    [ ! -f "${INPUT}" ] && { echo "  WARNING: ${INPUT} missing"; continue; }

    if [ -d "${BUSCO_OUT}/run_${BUSCO_LINEAGE}" ]; then
        echo "  ${HAP}: exists"; continue
    fi
    echo "  ${HAP}: running BUSCO..."
    busco -i "${INPUT}" -l "${BUSCO_LINEAGE}" \
        -o "busco_${HAP}" --out_path "${OUTPUT_DIR}/busco" \
        -m genome -c 8 --offline \
        --download_path "${BUSCO_DOWNLOADS}" -f \
        > "${OUTPUT_DIR}/busco_${HAP}.log" 2>&1 &
done
wait
echo "  BUSCO done."

# ============================================================================
# Step 2: Self-alignment
# ============================================================================
echo ""
echo ">>> Step 2: Self-alignment"

for HAP in H1 H2 H3 H4; do
    INPUT="${SCAFFOLD_DIR}/${HAP}/ragtag.scaffold.fasta"
    PAF="${OUTPUT_DIR}/alignment/${HAP}_self.paf"
    [ ! -f "${INPUT}" ] && continue

    if [ ! -f "${PAF}" ]; then
        echo "  ${HAP}: aligning..."
        minimap2 -x asm5 -DP -t "${THREADS}" "${INPUT}" "${INPUT}" \
            > "${PAF}" 2>/dev/null
    fi
    RD=$(awk '$1!=$6 && $10>10000 {sum+=$10} END {printf "%.1f", sum/1e6}' "${PAF}")
    echo "  ${HAP}: ${RD} Mb redundant"
done

# ============================================================================
# Step 3: Analysis
# ============================================================================
echo ""
echo ">>> Step 3: Analysis"

python3 << PYEOF
import os
from collections import defaultdict
from pathlib import Path

workdir   = "${WORKDIR}"
out_dir   = "${OUTPUT_DIR}"
sc_dir    = "${SCAFFOLD_DIR}"
busco_lin = "${BUSCO_LINEAGE}"
ALIGN_COV = ${ALIGN_COV_THRESHOLD}
MIN_UNIQ  = ${MIN_UNIQUE_LEN}
haps      = ["H1", "H2", "H3", "H4"]

# Scaffold lengths
slen = {}
for hap in haps:
    fai = f"{sc_dir}/{hap}/ragtag.scaffold.fasta.fai"
    slen[hap] = {}
    if os.path.exists(fai):
        with open(fai) as f:
            for line in f:
                p = line.split()
                slen[hap][p[0]] = int(p[1])

# BUSCO data
busco = defaultdict(lambda: defaultdict(list))
for hap in haps:
    t = f"{out_dir}/busco/busco_{hap}/run_{busco_lin}/full_table.tsv"
    if not os.path.exists(t): continue
    with open(t) as f:
        for line in f:
            if line.startswith('#'): continue
            p = line.split('\t')
            if len(p) < 3: continue
            gene, status = p[0], p[1]
            if status not in ("Complete","Duplicated"): continue
            score = float(p[6]) if len(p) > 6 else 0
            busco[gene][hap].append((p[2], score))

remove = defaultdict(set)
keep   = defaultdict(set)

# BUSCO duplicates
for gene, hd in busco.items():
    for hap, hits in hd.items():
        if len(hits) <= 1: continue
        hits_sorted = sorted(hits, key=lambda x: x[1], reverse=True)
        keep[hap].add(hits_sorted[0][0])
        for s, _ in hits_sorted[1:]:
            if s != hits_sorted[0][0]: remove[hap].add(s)

# Self-alignment
for hap in haps:
    paf = f"{out_dir}/alignment/{hap}_self.paf"
    if not os.path.exists(paf): continue
    covered = defaultdict(int)
    with open(paf) as f:
        for line in f:
            p = line.split()
            if len(p) < 12: continue
            qn, ql = p[0], int(p[1])
            qs, qe = int(p[2]), int(p[3])
            tn, matches = p[5], int(p[9])
            if qn == tn or matches < 10000: continue
            covered[qn] += (qe - qs)
    for s, cb in covered.items():
        sl = slen[hap].get(s, 0)
        if sl == 0: continue
        if cb/sl > ALIGN_COV and (sl-cb) < MIN_UNIQ:
            if s not in keep[hap]: remove[hap].add(s)

for hap in haps:
    remove[hap] -= keep[hap]

print("Results:")
os.makedirs(f"{out_dir}/analysis", exist_ok=True)
for hap in haps:
    total = sum(slen[hap].values())
    rem   = sum(slen[hap].get(s,0) for s in remove[hap])
    print(f"  {hap}: {total/1e9:.3f} -> {(total-rem)/1e9:.3f} Gb (remove {len(remove[hap])} scaffolds)")
    ks = set(slen[hap].keys()) - remove[hap]
    with open(f"{out_dir}/analysis/{hap}_keep.list", 'w') as f:
        for s in sorted(ks): f.write(s+'\n')
PYEOF

# ============================================================================
# Step 4: Execute purge
# ============================================================================
echo ""
echo ">>> Step 4: Purging"

for HAP in H1 H2 H3 H4; do
    INPUT="${SCAFFOLD_DIR}/${HAP}/ragtag.scaffold.fasta"
    KEEP="${OUTPUT_DIR}/analysis/${HAP}_keep.list"
    OUTPUT="${OUTPUT_DIR}/purged/genome_${HAP}_purged.fasta"
    [ ! -f "${INPUT}" ] && continue

    if [ -s "${KEEP}" ]; then
        seqkit grep -f "${KEEP}" "${INPUT}" > "${OUTPUT}"
    else
        cp "${INPUT}" "${OUTPUT}"
    fi
    samtools faidx "${OUTPUT}"

    B=$(seqkit stats -T "${INPUT}"  2>/dev/null | tail -1 | cut -f5)
    A=$(seqkit stats -T "${OUTPUT}" 2>/dev/null | tail -1 | cut -f5)
    echo "  ${HAP}: ${B} -> ${A} bp"
done

# ============================================================================
# Step 5: BUSCO on purged
# ============================================================================
echo ""
echo ">>> Step 5: BUSCO on purged genomes"

for HAP in H1 H2 H3 H4; do
    INPUT="${OUTPUT_DIR}/purged/genome_${HAP}_purged.fasta"
    [ ! -f "${INPUT}" ] && continue
    if [ -d "${OUTPUT_DIR}/busco/busco_${HAP}_purged/run_${BUSCO_LINEAGE}" ]; then
        echo "  ${HAP}: exists"; continue
    fi
    echo "  ${HAP}: running BUSCO..."
    busco -i "${INPUT}" -l "${BUSCO_LINEAGE}" \
        -o "busco_${HAP}_purged" --out_path "${OUTPUT_DIR}/busco" \
        -m genome -c 8 --offline \
        --download_path "${BUSCO_DOWNLOADS}" -f \
        > "${OUTPUT_DIR}/busco_${HAP}_purged.log" 2>&1 &
done
wait

# ============================================================================
# Step 6: Comparison report
# ============================================================================
echo ""
echo ">>> Step 6: Report"

REPORT="${OUTPUT_DIR}/comparison_report.txt"
cat > "${REPORT}" << EOF
=== Quick Purge Fix: Before vs After ===
Date: $(date)

EOF

printf "%-8s %15s %15s %12s\n" "HAP" "Before_bp" "After_bp" "Pct_removed" >> "${REPORT}"
printf "%-8s %15s %15s %12s\n" "---" "---------" "--------" "-----------" >> "${REPORT}"

for HAP in H1 H2 H3 H4; do
    B_FA="${SCAFFOLD_DIR}/${HAP}/ragtag.scaffold.fasta"
    A_FA="${OUTPUT_DIR}/purged/genome_${HAP}_purged.fasta"
    [ ! -f "${B_FA}" ] || [ ! -f "${A_FA}" ] && continue
    B=$(seqkit stats -T "${B_FA}" 2>/dev/null | tail -1 | cut -f5)
    A=$(seqkit stats -T "${A_FA}" 2>/dev/null | tail -1 | cut -f5)
    PCT=$(echo "scale=1; ($B - $A)*100/$B" | bc 2>/dev/null || echo "?")
    printf "%-8s %15s %15s %11s%%\n" "${HAP}" "${B}" "${A}" "${PCT}" >> "${REPORT}"
done

echo "" >> "${REPORT}"
echo "=== BUSCO Before vs After ===" >> "${REPORT}"
printf "%-8s %10s %10s %10s %10s\n" "HAP" "B_Compl%" "B_Dupl%" "A_Compl%" "A_Dupl%" >> "${REPORT}"
printf "%-8s %10s %10s %10s %10s\n" "---" "--------" "-------" "--------" "-------" >> "${REPORT}"

for HAP in H1 H2 H3 H4; do
    BS=$(ls "${OUTPUT_DIR}/busco/busco_${HAP}/short_summary"*.txt 2>/dev/null | head -1)
    AS=$(ls "${OUTPUT_DIR}/busco/busco_${HAP}_purged/short_summary"*.txt 2>/dev/null | head -1)
    if [ -f "${BS}" ] && [ -f "${AS}" ]; then
        BC=$(grep -oP 'C:\K[0-9.]+' "${BS}" || echo "?")
        BD=$(grep -oP 'D:\K[0-9.]+' "${BS}" || echo "?")
        AC=$(grep -oP 'C:\K[0-9.]+' "${AS}" || echo "?")
        AD=$(grep -oP 'D:\K[0-9.]+' "${AS}" || echo "?")
        printf "%-8s %9s%% %9s%% %9s%% %9s%%\n" "${HAP}" "${BC}" "${BD}" "${AC}" "${AD}" >> "${REPORT}"
    fi
done

cat "${REPORT}"

echo ""
echo "============================================================"
echo "  Done! Output: ${OUTPUT_DIR}"
echo "  Report: ${REPORT}"
echo "============================================================"
echo ""
echo "If BUSCO improved: copy purged genomes to final"
echo "  cp ${OUTPUT_DIR}/purged/genome_H*.fasta <final_dir>/"
