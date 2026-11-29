#!/usr/bin/env bash

set -euo pipefail

####################
# USAGE:
# bash runSccaller_parallel.bash node1_1
####################

CELLNAME="${1:-}"


SCCALLER="/analysis/tingting/Sccaller/bin/sccaller_v2.0.0.py"
ROOT="/analysis/tingting/Pipeline_SCUP/bam"
BULK_BAM="${ROOT}/bulk_RG.bam"
SNP_IN="/analysis/tingting/Pipeline_SCUP/results/gatk_bulk/bulk.vcf"
OUTROOT="/analysis/tingting/Pipeline_SCUP/results/SCcaller"
FASTA="/references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa"
CELL_BAM="${ROOT}/cells/${CELLNAME}_RG.bam"


OUTPUT_VCF="${OUTROOT}/${CELLNAME}.vcfs"
mkdir -p "${OUTROOT}"


# Run scCaller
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
