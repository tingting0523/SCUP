#!/usr/bin/env bash

set -euo pipefail

CELLNAME="${1:-}"

OUT_DIR="/analysis/tingting/Pipeline_SCUP/results/SCcaller"
OUTPUT_VCF="${OUT_DIR}/${CELLNAME}.vcfs"
BULK_BAM="/analysis/tingting/Pipeline_SCUP/bam/bulk_RG.bam"
CELL_BAM="/analysis/tingting/Pipeline_SCUP/bam/cells/${CELLNAME}_RG.bam"
SNP_IN="/analysis/tingting/Pipeline_SCUP/results/gatk_bulk/bulk.vcf"
FASTA="/references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa"
SCCALLER="/analysis/tingting/Sccaller/bin/sccaller_v2.0.0.py"

mkdir -p "${OUT_DIR}"

python2 "${SCCALLER}" \
    --bam "${CELL_BAM}" \
    --bulk "${BULK_BAM}" \
    --fasta "${FASTA}" \
    --snp_in "${SNP_IN}" \
    --snp_type hsnp \
    --output "${OUTPUT_VCF}" \
    --cpu_num 12 \
    --engine samtools \
    --minvar 4 \
    --mapq 40 \
    --bulk_min_var 4


echo "[DONE] Finished ${CELLNAME}"
echo "END"
