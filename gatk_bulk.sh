#!/usr/bin/env bash

set -euo pipefail


BAM="/analysis/tingting/Pipeline_SCUP/bam/bulk_RG.bam"
REF="/references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa"
OUT="/analysis/tingting/Pipeline_SCUP/results/gatk_bulk"
GATK="/code/tools/gatk-4.3.0.0/gatk"

THREADS=32

mkdir -p "${OUT}"


GVCF="${OUT}/bulk.g.vcf.gz"
VCF_GZ="${OUT}/bulk.vcf.gz"
VCF="${OUT}/bulk.vcf"



# HaplotypeCaller: BAM -> gVCF
"${GATK}" HaplotypeCaller \
    -R "${REF}" \
    -I "${BAM}" \
    --native-pair-hmm-threads "${THREADS}" \
    --max-alternate-alleles 6 \
    -ERC GVCF \
    -O "${GVCF}" \
    --min-base-quality-score 8 \
    --base-quality-score-threshold 13


# Step 2:Index gVCF
"${GATK}" IndexFeatureFile \
    -I "${GVCF}"


# Step 3: GenotypeGVCFs: gVCF -> VCF.gz
"${GATK}" GenotypeGVCFs \
    -R "${REF}" \
    -V "${GVCF}" \
    -O "${VCF_GZ}"

# Step 4: Index final VCF.gz
"${GATK}" IndexFeatureFile \
    -I "${VCF_GZ}"


# Step 5: Decompress VCF
gunzip -c "${VCF_GZ}" > "${VCF}"

echo
echo "Output files:"

ls -lh \
    "${GVCF}" \
    "${GVCF}.tbi" \
    "${VCF_GZ}" \
    "${VCF_GZ}.tbi" \
    "${VCF}"
