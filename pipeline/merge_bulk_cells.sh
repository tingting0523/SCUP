#!/bin/bash

set -euo pipefail

WHATSHAP_DIR="/analysis/tingting/Pipeline_SCUP/results/whatshap"
BULK_VCF="${WHATSHAP_DIR}/Whatshap_phase_Pipeline_bulk.vcf.gz"
BULK_UPDATE_FORMATE="Whatshap_phase_Pipeline_bulk.formerge.vcf"
BULK_UPDATE_FORMATE_GZ="${BULK_UPDATE_FORMATE}.gz"
OUT_DIR="results/Whatshap_phase_Pipeline_mergedHT_LS.vcf"
TMP_OUT="tmp.vcf"


CELLS=(
node3cell1
node4cell1
node4cell2
node6cell1    
)


# Update bulk FORMAT:GT:AD:GQ:PS
zcat "${BULK_VCF}" | awk '

BEGIN{OFS="\t"}

# Header
/^##/{
    print
    next
}

/^#CHROM/{
    print "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">"
    print
    next
}

# Variant rows
{
    split($9, fmt, ":")
    split($10, sample, ":")

    gt="."
    ad="."
    gq="."
    ps="."

    for(i=1; i<=length(fmt); i++){

        if(fmt[i]=="GT") gt=sample[i]
        if(fmt[i]=="AD") ad=sample[i]
        if(fmt[i]=="GQ") gq=sample[i]
        if(fmt[i]=="PS") ps=sample[i]
    }

    $8="."
    $9="GT:AD:GQ:PS"
    $10=gt ":" ad ":" gq ":" ps

    print
}

' > "${BULK_UPDATE_FORMATE}"


bgzip -f "${BULK_UPDATE_FORMATE}"
tabix -f -p vcf "${BULK_UPDATE_FORMATE_GZ}"


# Compress and index
SINGLE_VCFS=()

for CELL in "${CELLS[@]}"; do

    VCF="${WHATSHAP_DIR}/Whatshap_phase_Pipeline_${CELL}.vcf"
    VCFGZ="${VCF}.gz"

    tabix -f -p vcf "${VCFGZ}"

    # Add to merge list
    SINGLE_VCFS+=("${VCFGZ}")

done


# Merge bulk and single cells
bcftools merge \
    -m all \
    -O v \
    -o "${TMP_OUT}" \
    "${BULK_UPDATE_FORMATE_GZ}" \
    "${SINGLE_VCFS[@]}"


# Set INFO = .
awk '
BEGIN{OFS="\t"}

/^#/{
    print
    next
}

{
    $8="."
    print
}
' "${TMP_OUT}" > "${OUT_DIR}"


rm -f "${TMP_OUT}"
rm "${BULK_UPDATE_FORMATE}"
rm "${BULK_UPDATE_FORMATE_GZ}"

echo "END"
