#!/bin/bash
# ==============================================================================
# Step 5: 提取4套单倍型序列 (exclusive直接分配, shared用assign_best)
#
# Checkpoints:
#   step5_assign_shared      shared unitig 分配
#   step5_extract_${HAP}     每套FASTA提取 (4个)
# ==============================================================================
set -e
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config/config.sh"

log_step "Step 5: Extract haplotype sequences"

ALL_UNITIGS="${DIR_01_HIFICCL}/unitigs/all_unitigs.fasta"
RESULT_TSV="${DIR_04_CLASSIFICATION}/unitig_classification.tsv"
ASSIGNED_TSV="${DIR_04_CLASSIFICATION}/unitig_assignment_final.tsv"
ASSIGN_SCRIPT="${PYTHON_DIR}/assign_shared_unitigs.py"

[ ! -f "${ALL_UNITIGS}" ]   && { log_error "all_unitigs.fasta not found"; exit 1; }
[ ! -f "${RESULT_TSV}" ]    && { log_error "Classification TSV not found"; exit 1; }
[ ! -f "${ASSIGN_SCRIPT}" ] && { log_error "assign_shared_unitigs.py not found"; exit 1; }

if ! is_done "step5_assign_shared"; then
    log_info "Assigning shared unitigs (assign_best)..."
    rm -f "${ASSIGNED_TSV}"
    ${PYTHON} "${ASSIGN_SCRIPT}" \
        --classification "${RESULT_TSV}" \
        --output "${ASSIGNED_TSV}" \
        --strategy assign_best \
        -v
    mark_done "step5_assign_shared"
else
    log_info "[skip] shared assignment"
fi

for HAP in H1 H2 H3 H4; do
    TAG="step5_extract_${HAP}"
    OUT_FA="${DIR_05_HAPLOTYPES}/${HAP}/${HAP}_unitigs.fasta"
    if is_done "${TAG}"; then
        N=$(grep -c "^>" "${OUT_FA}" 2>/dev/null || echo "?")
        log_info "[skip] ${HAP}: ${N} seqs"; continue
    fi
    log_info "Extracting ${HAP}..."
    rm -f "${OUT_FA}"
    ${PYTHON} - << PYEOF
import os, sys
hap = "${HAP}"
dir_hap = "${DIR_05_HAPLOTYPES}"
all_fa  = "${ALL_UNITIGS}"
assigned = "${ASSIGNED_TSV}"
ids = set()
with open(assigned) as f:
    for line in f:
        if line.startswith('#') or not line.strip(): continue
        p = line.rstrip('\n').split('\t')
        if len(p) >= 2 and p[1] == hap: ids.add(p[0])
seqs = {}; name = None; buf = []
with open(all_fa) as f:
    for line in f:
        if line.startswith('>'):
            if name: seqs[name] = ''.join(buf)
            name = line[1:].split()[0]; buf = []
        else: buf.append(line.rstrip())
    if name: seqs[name] = ''.join(buf)
out = f"{dir_hap}/{hap}/{hap}_unitigs.fasta"
os.makedirs(os.path.dirname(out), exist_ok=True)
written = 0; total_bp = 0
with open(out, 'w') as w:
    for uid in ids:
        if uid in seqs:
            w.write(f'>{uid}\n{seqs[uid]}\n'); written += 1; total_bp += len(seqs[uid])
print(f"  {hap}: {written} seqs, {total_bp:,} bp -> {out}")
PYEOF
    # 建 fai 索引（Step 6 ragtag_agp2fa.py 用 pysam 按名称取序列时依赖此索引）
    ${SAMTOOLS} faidx "${OUT_FA}"
    log_info "  ${HAP}: fai index built"
    mark_done "${TAG}"
done

SUMMARY="${DIR_05_HAPLOTYPES}/extraction_summary.txt"
{ echo "=== Step 5 Extraction Summary ==="; echo "Date: $(date)"; echo "";
  for HAP in H1 H2 H3 H4; do
      FA="${DIR_05_HAPLOTYPES}/${HAP}/${HAP}_unitigs.fasta"
      N=$(grep -c "^>" "${FA}" 2>/dev/null || echo "MISSING")
      echo "  ${HAP}: ${N} sequences"
  done; } | tee "${SUMMARY}"

log_info "Step 5 completed. Next: run step_06_scaffolding.sh"