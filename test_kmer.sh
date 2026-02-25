#!/bin/bash
set -euo pipefail

WORKDIR="/home/jiazc/work/hifisam_assem/tetra_hificcl"
PIPELINE="/home/jiazc/work/hifisam_assem/TetraPhase_v4.1"
RESULT_DIR="/home/jiazc/work/hifisam_assem/kmer_test"
mkdir -p "${RESULT_DIR}"

for K in 21 31 41; do
    echo ""
    echo "========================================"
    echo "  Testing k=${K}"
    echo "========================================"

    sed -i "s/export KMER_SIZE=.*/export KMER_SIZE=${K}/" "${PIPELINE}/config/config.sh"

    bash "${PIPELINE}/run_all.sh" --reset 3
    bash "${PIPELINE}/run_all.sh" --reset 4

    bash "${PIPELINE}/run_all.sh" --only 3 > "${RESULT_DIR}/k${K}_step3.log" 2>&1
    bash "${PIPELINE}/run_all.sh" --only 4 > "${RESULT_DIR}/k${K}_step4.log" 2>&1

    cp "${WORKDIR}/04_classification/unitig_classification.tsv" \
       "${RESULT_DIR}/k${K}_classification.tsv"

    echo "--- k=${K} margin distribution ---" | tee -a "${RESULT_DIR}/summary.txt"
    for HAP in H1 H2 H3 H4; do
        awk -v hap="${HAP}" '
        NR>1 && !/^#/ && $3==hap {
            arr[1]=$4; arr[2]=$5; arr[3]=$6; arr[4]=$7
            max=0; sec=0
            for(i=1;i<=4;i++){
                if(arr[i]>max){sec=max; max=arr[i]}
                else if(arr[i]>sec) sec=arr[i]
            }
            margin=max-sec
            if(margin<50)   weak++
            else if(margin<200) med++
            else strong++
            total++
        } END{
            printf "  %s: total=%d  Weak(<50)=%.1f%%  Med(<200)=%.1f%%  Strong(>200)=%.1f%%\n",
                hap, total, weak/total*100, med/total*100, strong/total*100
        }' "${RESULT_DIR}/k${K}_classification.tsv"
    done | tee -a "${RESULT_DIR}/summary.txt"

    echo "  Bin counts:" | tee -a "${RESULT_DIR}/summary.txt"
    grep -v "^#" "${RESULT_DIR}/k${K}_classification.tsv" | \
        awk '{cnt[$3]++; bp[$3]+=$2} END{
            for(b in cnt) printf "    %-25s %6d  %12d bp\n", b, cnt[b], bp[b]
        }' | sort -k2 -rn | tee -a "${RESULT_DIR}/summary.txt"

    echo -n "  Mean EM confidence: " | tee -a "${RESULT_DIR}/summary.txt"
    grep "Mean EM confidence" "${RESULT_DIR}/k${K}_step4.log" | \
        tail -1 | tee -a "${RESULT_DIR}/summary.txt"

    echo "" | tee -a "${RESULT_DIR}/summary.txt"
done

echo "========================================"
echo "  FINAL SUMMARY"
echo "========================================"
cat "${RESULT_DIR}/summary.txt"
echo "Results saved to: ${RESULT_DIR}/"
