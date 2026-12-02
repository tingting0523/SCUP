#!/bin/bash

set -euo pipefail

CELLS=(
node3cell1
node4cell1
node4cell2
node6cell1
)


for CELL in "${CELLS[@]}"; do

    echo "Processing ${CELL}"
    
    INPUT_DIR="/analysis/tingting/Pipeline_SCUP/results/UnionLS/${CELL}.union.LS.vcf.gz"
    OUT_DIR="/analysis/tingting/Pipeline_SCUP/results/UnionLS"
    WITH_CALLER="${CELL}.union.withCaller.LS.vcf.gz"
    FINAL="${OUT_DIR}/${CELL}_mergedHT_LS.final.vcf.gz"
    HEADER="${CELL}.header.tmp.txt"
    BODY="${CELL}.body.tmp.txt"
    FIXSAMPLE="${CELL}.sample.tmp.txt"

    
    bcftools view -h "${INPUT_DIR}" | \
    sed '/^#CHROM/i\
##FORMAT=<ID=L,Number=1,Type=Integer,Description="Present in LiRA">\
##FORMAT=<ID=S,Number=1,Type=Integer,Description="Present in Sccaller">\
##FORMAT=<ID=Q,Number=1,Type=Integer,Description="Present in SNVQ">' \
    > "${HEADER}"


    bcftools view -H "${INPUT_DIR}" | \
    awk 'BEGIN{OFS="\t"}
    {
        format=$9

        lira=$10
        sccaller=$11

        split(lira,a,":")
        split(sccaller,b,":")

        lira_gt=a[1]
        sccaller_gt=b[1]

        L = (lira_gt ~ /[0-9]/) ? 1 : 0
        S = (sccaller_gt ~ /[0-9]/) ? 1 : 0

        $9 = format ":L:S"
        $10 = lira ":" L ":" S
        $11 = sccaller ":" L ":" S

        print
    }' > "${BODY}"

    (cat "${HEADER}"; cat "${BODY}") | bgzip -c > "${WITH_CALLER}"

    tabix -f -p vcf "${WITH_CALLER}"


   
    bcftools view "${WITH_CALLER}" | awk -v cell="${CELL}" 'BEGIN{OFS="\t"}
    {

        # CHROM header
        if ($0 ~ /^#CHROM/) {

            print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10
            next
        }

        if ($0 ~ /^#/) {

            print
            next
        }


        gsub(/\|/, "/", $10)
        gsub(/\|/, "/", $11)

        # Extract GT
        split($10,a,":")
        split($11,b,":")

        gt1=a[1]
        gt2=b[1]

        # Normalize heterozygous genotype: 1/0 -> 0/1
        if (gt1 == "1/0")
            gt1="0/1"
        if (gt2 == "1/0")
            gt2="0/1"


        # LiRA missing, scCaller present -> use scCaller
        if (gt1 == "./." && gt2 != "./.") {
            $10=$11
        }


        # Conflict -> prefer heterozygous genotype
        else if (gt1 == "1/1" && gt2 == "0/1") {
            $10=$11
        }

        # Otherwise:keep LiRA ($10)

        print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10

    }' | bgzip -c > "${FINAL}"

    tabix -f -p vcf "${FINAL}"
    
    rm -f \
        "${HEADER}" \
        "${BODY}" \
        "${WITH_CALLER}" \
        "${WITH_CALLER}.tbi"

done

echo "END"
