#!/bin/bash
set -euo pipefail

REF="/references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa"
LIRA_BASE="/analysis/tingting/Pipeline_SCUP/results/LiRA"
SCCALLER_BASE="/analysis/tingting/Pipeline_SCUP/results/SCcaller"
OUTDIR="/analysis/tingting/Pipeline_SCUP/results/UnionLS"

CELLS=(
node3cell1
node4cell1
node4cell2
node6cell1
)

mkdir -p "${OUTDIR}"

prep_vcf() {
    local in="$1" name="$2" out="$3" tmp="$4"

    # Standardize AD header
    bcftools view -h "${in}" | \
        sed 's/^##FORMAT=<ID=AD,.*/##FORMAT=<ID=AD,Number=.,Type=Integer,Description="Allelic depths">/' \
        > "${tmp}/${name}.header.txt"

    # Replace header
    bcftools reheader -h "${tmp}/${name}.header.txt" "${in}" \
        -o "${tmp}/${name}.fixed.vcf.gz"

    # Rename sample column
    echo "${name}" > "${tmp}/${name}.sample.txt"
    bcftools reheader -s "${tmp}/${name}.sample.txt" "${tmp}/${name}.fixed.vcf.gz" \
        -o "${tmp}/${name}.renamed.vcf.gz"

    # Remove INFO, keep GT / AD / GQ
    bcftools annotate -x INFO,^FORMAT/GT,^FORMAT/AD,^FORMAT/GQ \
        "${tmp}/${name}.renamed.vcf.gz" -Oz -o "${out}"

    tabix -f -p vcf "${out}"

    # Validate
    bcftools view "${out}" > /dev/null
}


for CELL in "${CELLS[@]}"; do

    echo "Processing ${CELL}"

    LIRA_VCF="${LIRA_BASE}/${CELL}/combined_${CELL}.vcf.gz"
    SCCALLER_VCF="${SCCALLER_BASE}/${CELL}.filter.fixalt.std.vcf.gz"
    MERGED_OUT="${OUTDIR}/${CELL}.union.LS.vcf.gz"

    # Temporary directory (removed automatically)
    TMP=$(mktemp -d "${OUTDIR}/.tmp_${CELL}.XXXXXX")
    trap 'rm -rf "${TMP}"' EXIT

    # LiRA
    echo "Processing LiRA..."
    prep_vcf "${LIRA_VCF}" "LiRA" "${TMP}/LiRA.vcf.gz" "${TMP}"

    # scCaller
    echo "Processing scCaller..."
    prep_vcf "${SCCALLER_VCF}" "Sccaller" "${TMP}/Sccaller.vcf.gz" "${TMP}"


    # Merge LiRA + scCaller
    echo "Merging"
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

echo
echo "END"
