#!/usr/bin/env bash

set -euo pipefail

BAM_DIR="/analysis/tingting/Pipeline_SCUP/bam"
OUT_DIR="/analysis/tingting/Pipeline_SCUP/results/gatk_cell"
REF="/references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa"
GATK="/code/tools/gatk-4.3.0.0/gatk"

THREADS=32


mkdir -p "${OUT_DIR}"


DICT="${REF%.fa}.dict"

CELLS=(
node3cell1
node4cell1
node4cell2
node6cell1
)


for CELL in "${CELLS[@]}"
do

    echo
    echo "Processing ${CELL}"
    BAM="${BAM_DIR}/${CELL}_RG.bam"
    GVCF="${OUT_DIR}/${CELL}.g.vcf.gz"
    VCF_GZ="${OUT_DIR}/${CELL}.vcf.gz"
    VCF="${OUT_DIR}/${CELL}.vcf"


    # BAM -> gVCF
    "${GATK}" HaplotypeCaller \
        -R "${REF}" \
        -I "${BAM}" \
        --native-pair-hmm-threads "${THREADS}" \
        --max-alternate-alleles 6 \
        -ERC GVCF \
        -O "${GVCF}" \
        --min-base-quality-score 8 \
        --base-quality-score-threshold 13


    # Index gVCF
    "${GATK}" IndexFeatureFile \
        -I "${GVCF}"


    # gVCF -> VCF
    "${GATK}" GenotypeGVCFs \
        -R "${REF}" \
        -V "${GVCF}" \
        -O "${VCF_GZ}"


    "${GATK}" IndexFeatureFile \
        -I "${VCF_GZ}"

    gunzip -c "${VCF_GZ}" > "${VCF}"

    echo
    echo "[DONE] ${CELL}"

done


echo "END"
