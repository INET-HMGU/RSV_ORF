#!/bin/bash
set -euo pipefail

# Step 3: Kallisto quantification on trimmed reads
# Reuses shared index from the Human muilti-omics project (Ensembl GRCh38 release 115)
# Run inside container: docker exec macrophage bash /rsv/scripts/03_kallisto_quant.sh

TRIMMED_DIR="/rsv_data/results/02_trimmed"
INDEX="/rsv_data/results/03_kallisto_index/homo_sapiens.GRCh38.cdna.all_rsv_gfp.idx"
OUT_DIR="/rsv_data/results/03_kallisto_quant"
THREADS=15
BOOTSTRAPS=0

mkdir -p "${OUT_DIR}"

SAMPLES=($(ls "${TRIMMED_DIR}"/*.R1.trimmed.fastq.gz | xargs -n1 basename | sed 's/.R1.trimmed.fastq.gz//'))

echo "$(date): Starting kallisto quant for ${#SAMPLES[@]} samples (${THREADS} threads)..."

for sample in "${SAMPLES[@]}"; do
    echo "  $(date): Quantifying ${sample}..."
    gpukallisto quant \
        -i "${INDEX}" \
        -o "${OUT_DIR}/${sample}" \
        -b ${BOOTSTRAPS} \
        -t ${THREADS} \
        "${TRIMMED_DIR}/${sample}.R1.trimmed.fastq.gz" \
        "${TRIMMED_DIR}/${sample}.R2.trimmed.fastq.gz" \
        2>&1
done

echo ""
echo "$(date): kallisto quant complete for ${#SAMPLES[@]} samples."
echo "Mapping rate summary:"
for sample in "${SAMPLES[@]}"; do
    rate=$(grep -o '"p_pseudoaligned": [0-9.]*' "${OUT_DIR}/${sample}/run_info.json" | grep -o '[0-9.]*')
    echo "  ${sample}: ${rate}%"
done
