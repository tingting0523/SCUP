#!/bin/bash
set -euo pipefail

REF="/references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa"
LIRA_DIR="/analysis/tingting/Pipeline_SCUP/results/LiRA"
SCCALLER_DIR="/analysis/tingting/Pipeline_SCUP/results/SCcaller"
OUT_DIR="/analysis/tingting/Pipeline_SCUP/results/UnionLS"

CELLS=(
node3cell1
node4cell1
node4cell2
node6cell1
)

mkdir -p "${OUT_DIR}"

prep_vcf() {
    local in="$1" name="$2" out="$3" tmp="$4"

    bcftools view -h "${in}" | \
        sed 's/^##FORMAT=<ID=AD,.*/##FORMAT=<ID=AD,Number=.,Type=Integer,Description="Allelic depths">/' \
        > "${tmp}/${name}.header.txt"

    bcftools reheader -h "${tmp}/${name}.header.txt" "${in}" \
        -o "${tmp}/${name}.fixed.vcf.gz"

    echo "${name}" > "${tmp}/${name}.sample.txt"
    bcftools reheader -s "${tmp}/${name}.sample.txt" "${tmp}/${name}.fixed.vcf.gz" \
        -o "${tmp}/${name}.renamed.vcf.gz"

    bcftools annotate -x INFO,^FORMAT/GT,^FORMAT/AD,^FORMAT/GQ \
        "${tmp}/${name}.renamed.vcf.gz" -Oz -o "${out}"

    tabix -f -p vcf "${out}"
}


for CELL in "${CELLS[@]}"; do

    echo "Processing ${CELL}"

    LIRA_VCF="${LIRA_DIR}/${CELL}/combined_${CELL}.vcf.gz"
    SCCALLER_VCF="${SCCALLER_DIR}/${CELL}.filter.fixalt.std.vcf.gz"
    MERGED_OUT="${OUT_DIR}/${CELL}.union.LS.vcf.gz"

    TMP=$(mktemp -d "${OUTDIR}/.tmp_${CELL}.XXXXXX")
    trap 'rm -rf "${TMP}"' EXIT

    prep_vcf "${LIRA_VCF}" "LiRA" "${TMP}/LiRA.vcf.gz" "${TMP}"
    prep_vcf "${SCCALLER_VCF}" "Sccaller" "${TMP}/Sccaller.vcf.gz" "${TMP}"

    bcftools merge \
        -m none \
        "${TMP}/LiRA.vcf.gz" \
        "${TMP}/Sccaller.vcf.gz" \
        -Oz \
        -o "${MERGED_OUT}"

    tabix -f -p vcf "${MERGED_OUT}"


    rm -rf "${TMP}"
    trap - EXIT

done

echo "END"
