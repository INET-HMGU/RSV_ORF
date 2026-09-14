#!/bin/bash
set -euo pipefail

# Step 2b: Build combined kallisto index
# Combines Ensembl GRCh38 release 115 cDNA, RSV ORFs, and GFP
# Run inside container: docker compose run --rm -T rsv bash scripts/02b_kallisto_index.sh

HUMAN_REF="/reference/Homo_sapiens.GRCh38.cdna.all.fa.gz"
RSV_GFP_REF="/project/data/combined_reference_transcriptome.fasta"
OUT_DIR="/rsv_data/results/03_kallisto_index"
INDEX="${OUT_DIR}/homo_sapiens.GRCh38.cdna.all_rsv_gfp.idx"

LOG_FILE="${OUT_DIR}/kallisto_index_build.log"

echo "$(date): Starting kallisto index build..."
echo "Logging output to ${LOG_FILE}"

mkdir -p "${OUT_DIR}"

kallisto index -i "${INDEX}" "${HUMAN_REF}" "${RSV_GFP_REF}" 2>&1 | tee "${LOG_FILE}"

echo "$(date): Kallisto index build complete: ${INDEX}"
