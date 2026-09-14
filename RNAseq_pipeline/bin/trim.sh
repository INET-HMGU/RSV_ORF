#!/bin/bash
set -euo pipefail

# Step 2: Adapter removal + quality trimming with fastp
# Paired-end mode, auto-detect adapters
# FASTQs named: {ID}_S{N}_L002_R{1,2}_001.fastq.gz inside Sample_{ID}/ subdirectories
# Run inside container: docker exec macrophage bash /rsv/scripts/02_trim.sh

FASTQ_DIR="/rsv_data/Project_1939_Eckstein_Feest_Christoph"
OUT_DIR="/rsv_data/results/02_trimmed"
THREADS=15

mkdir -p "${OUT_DIR}"

SAMPLES=($(ls -d "${FASTQ_DIR}"/Sample_* | xargs -n1 basename | sed 's/^Sample_//'))

echo "$(date): Starting fastp trimming for ${#SAMPLES[@]} samples..."

for sample in "${SAMPLES[@]}"; do
    R1=$(find "${FASTQ_DIR}/Sample_${sample}" -name "${sample}_*_R1_001.fastq.gz")
    R2=$(find "${FASTQ_DIR}/Sample_${sample}" -name "${sample}_*_R2_001.fastq.gz")

    echo "  $(date): Trimming ${sample}..."
    fastp \
        --in1 "${R1}" \
        --in2 "${R2}" \
        --out1 "${OUT_DIR}/${sample}.R1.trimmed.fastq.gz" \
        --out2 "${OUT_DIR}/${sample}.R2.trimmed.fastq.gz" \
        --html "${OUT_DIR}/${sample}_fastp.html" \
        --json "${OUT_DIR}/${sample}_fastp.json" \
        --thread ${THREADS} \
        --detect_adapter_for_pe \
        --qualified_quality_phred 20 \
        --length_required 36 \
        --cut_front --cut_tail \
        --cut_window_size 4 \
        --cut_mean_quality 20 \
        2>"${OUT_DIR}/${sample}_fastp.log"
    echo "  Done: ${sample}"
done

echo "$(date): fastp trimming complete for ${#SAMPLES[@]} samples. Results in ${OUT_DIR}"
