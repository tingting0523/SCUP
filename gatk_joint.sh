#!/usr/bin/env bash

set -euo pipefail


REF="/references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa"
GATK="/code/tools/gatk-4.3.0.0/gatk"
BASE="/analysis/tingting/Pipeline_SCUP/results"
BULK_GVCF="${BASE}/gatk_bulk/bulk.g.vcf.gz"
CELL_ROOT="${BASE}/gatk_cell"
OUTDIR="${BASE}/joint_vcf"
COMBINED_GVCF="${OUTDIR}/combined.g.vcf.gz"
JOINT_VCF="${OUTDIR}/joint.vcf.gz"

mkdir -p "${OUTDIR}"

CELLS=(
node3cell1
node4cell1
node4cell2
node6cell1
)


# Combine gVCFs
"${GATK}" CombineGVCFs \
    -R "${REF}" \
    "${vcf_args[@]}" \
    -O "${COMBINED_GVCF}"


# Index combined gVCF
"${GATK}" IndexFeatureFile \
    -I "${COMBINED_GVCF}"


# Joint genotype
"${GATK}" GenotypeGVCFs \
    -R "${REF}" \
    -V "${COMBINED_GVCF}" \
    -O "${JOINT_VCF}"


# Index joint VCF
"${GATK}" IndexFeatureFile \
    -I "${JOINT_VCF}"

echo "END"
