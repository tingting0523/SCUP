#!/bin/bash
set -euo pipefail

CELLS=(
node3cell1
node4cell1
node4cell2
node6cell1
)

CHROMS=(
    chr12
    chr15
)

REF="/references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa"
GATK="/code/tools/gatk-4.3.0.0/gatk"
SCCALLER="/analysis/tingting/Sccaller/bin/sccaller_v2.0.0.py"
WHATSHAP="/home/singhv4/miniconda3/envs/whatshap-env/bin/whatshap"

BASE="/analysis/tingting/Pipeline_SCUP"
BAM_DIR="${BASE}/bam/cells"
FASTQ_DIR="${BASE}/fastq"
LiRA_DIR="${BASE}/results/LiRA"
SCcaller_DIR="${BASE}/results/SCcaller"

# for separate code test
# if false; then

############### Data input and preprocessing ############### 
# 1.Mapping
# createBam
for CELL in "${CELLS[@]}"; do

    echo "Processing ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

    R1="${FASTQ_DIR}/${CELL}_target_1.fq"
    R2="${FASTQ_DIR}/${CELL}_target_2.fq"
    BAM_Original="${BAM_DIR}/${CELL}.bam"
    BAM="${BAM_DIR}/${CELL}_RG.bam"

    hisat2 -p 32 -x /references/genomes/hg38/hg38_chr6_chr9_chr12_chr15 \
        -1 "$R1" \
        -2 "$R2" |
    samtools sort -@ 8 -O BAM -o "$BAM_Original" -

    # add RG
    samtools addreplacerg -@ 8 -r "@RG\tID:${CELL}\tSM:${CELL}\tPL:ILLUMINA" -m overwrite_all -o "$BAM" "$BAM_Original"
    samtools sort -@ 8 -O BAM -o "${BAM_DIR}/${CELL}_RG.sorted.bam" "$BAM"
    mv "${BAM_DIR}/${CELL}_RG.sorted.bam" "$BAM"
    samtools index -@ 8 "$BAM"

    # filter chr, just keep chr12 and chr15 for small test datasets

    rm -f "$BAM_Original"

    echo "Finished ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

done

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- mapping"
echo "################################################################"

# 2.GATK Calling
# gatk_cell

OUT_DIR="${BASE}/results/gatk_cell"
THREADS=32

for CELL in "${CELLS[@]}"
do

    echo "Processing ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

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

    "${GATK}" IndexFeatureFile -I "${GVCF}"

    # gVCF -> VCF
    "${GATK}" GenotypeGVCFs -R "${REF}" -V "${GVCF}" -O "${VCF_GZ}"

    "${GATK}" IndexFeatureFile -I "${VCF_GZ}"
    gunzip -c "${VCF_GZ}" > "${VCF}"

    echo
    echo "Finished ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

done

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- gatk_cell"
echo "################################################################"


# gatk_bulk
BULK_BAM="${BASE}/bam/bulk_RG.bam"
OUT_DIR="${BASE}/results/gatk_bulk"
GVCF="${OUT_DIR}/bulk.g.vcf.gz"
VCF_GZ="${OUT_DIR}/bulk.vcf.gz"
VCF="${OUT_DIR}/bulk.vcf"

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

"${GATK}" IndexFeatureFile -I "${GVCF}"

# gVCF -> VCF.gz
"${GATK}" GenotypeGVCFs \
    -R "${REF}" \
    -V "${GVCF}" \
    -O "${VCF_GZ}"

"${GATK}" IndexFeatureFile -I "${VCF_GZ}"

gunzip -c "${VCF_GZ}" > "${VCF}"

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- gatk_bulk"
echo "################################################################"

# gatk_joint
BULK_GVCF="${BASE}/results/gatk_bulk/bulk.g.vcf.gz"
CELL_ROOT="${BASE}/results/gatk_cell"
OUT_DIR="${BASE}/results/joint_vcf"
COMBINED_GVCF="${OUT_DIR}/combined.g.vcf.gz"
JOINT_VCF="${OUT_DIR}/joint.vcf.gz"

vcf_args=(-V "$BULK_GVCF")

for CELL in "${CELLS[@]}"; do
    vcf_args+=(-V "${CELL_ROOT}/${CELL}.g.vcf.gz")
done

"${GATK}" CombineGVCFs \
    -R "${REF}" \
    "${vcf_args[@]}" \
    -O "${COMBINED_GVCF}"

"${GATK}" IndexFeatureFile -I "${COMBINED_GVCF}"

"${GATK}" GenotypeGVCFs \
    -R "${REF}" \
    -V "${COMBINED_GVCF}" \
    -O "${JOINT_VCF}"

"${GATK}" IndexFeatureFile -I "${JOINT_VCF}"

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- gatk_joint"
echo "################################################################"

############### Variant Calling ############### 
# 1.run SCcaller
# runSccaller_parallel
source /home/tools/miniconda3/etc/profile.d/conda.sh
conda activate sccaller_py2

BULK_BAM="${BASE}/bam/bulk_RG.bam"
SNP_IN="${BASE}/results/gatk_bulk/bulk.vcf"

for CELL in "${CELLS[@]}"
do
    echo "Processing ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"
    
    CELL_BAM="${BASE}/bam/cells/${CELL}_RG.bam"
    Original_OUTPUT_VCF="${SCcaller_DIR}/${CELL}.vcfs"
    OUTPUT_VCF="${SCcaller_DIR}/${CELL}.filter.vcf"
    FIXED_VCF="${SCcaller_DIR}/${CELL}.filter.fixalt.vcf"


    python2 "${SCCALLER}" \
        --bam "${CELL_BAM}" \
        --bulk "${BULK_BAM}" \
        --fasta "${REF}" \
        --snp_in "${SNP_IN}" \
        --snp_type hsnp \
        --output "${Original_OUTPUT_VCF}" \
        --cpu_num 12 \
        --engine samtools \
        --minvar 4 \
        --mapq 40 \
        --bulk_min_var 4
    

    # initial filter
    awk 'BEGIN{FS="\t"} !/^#/ && $7=="." && $10 !~ /^0\/0/ {print}' "${Original_OUTPUT_VCF}" > "${SCcaller_DIR}/${CELL}.filter.vcf"
    echo "END -- initial filter"
    # fix alt and ref to standard alt and ref
    awk 'BEGIN{FS=OFS="\t"}
    /^##fileformat=VCFv4\.3$/ {print "##fileformat=VCFv4.2"; next}
    /^#/ {print; next}
    {
        ref = toupper($4)
        n = split(toupper($5), a, ",")

        # the longest deletion defines the fixed REF
        del = ""
        for (i = 1; i <= n; i++)
            if (a[i] ~ /^-[0-9]+[ACGTN]+$/) {
                s = a[i]; sub(/^-[0-9]+/, "", s)
                if (length(s) > length(del)) del = s
            }
        rf = ref del

        alt = ""; delete seen
        for (i = 1; i <= n; i++) {
            t = a[i]; s = t; sub(/^[+-][0-9]+/, "", s)
            if (t ~ /^\+[0-9]+[ACGTN]+$/)            # insertion: +2AC
                t = rf s
            else if (t ~ /^-[0-9]+[ACGTN]+$/)        # deletion: -2AC
                t = (length(rf) > length(s)) ? substr(rf, 1, length(rf) - length(s)) : ref
            else                                      # SNP / standard allele
                t = t substr(rf, length(ref) + 1)
            if (!(t in seen)) { seen[t] = 1; alt = alt (alt == "" ? "" : ",") t }
        }
        $4 = rf; $5 = alt
        print
    }' "${SCcaller_DIR}/${CELL}.filter.vcf" > "${SCcaller_DIR}/${CELL}.filter.fixalt.vcf"
    echo "END -- fix"

    #std vcf: replace ref and alt with fixed ref and fixed alt
    awk 'BEGIN{FS=OFS="\t"}
    /^##/ {print; next}
    /^#CHROM/ {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10; next}
    {
        $4=$4
        $5=$5
        print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10
    }' ${SCcaller_DIR}/${CELL}.filter.fixalt.vcf \
    > ${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf
    echo "END -- std vcf"

    # add header
    {
        grep '^#' "${Original_OUTPUT_VCF}"
        grep -v '^#' "${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf"
    } > "${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf.tmp"
    mv "${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf.tmp" "${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf"
    echo "END -- add header"

    # fix column name 
    echo ${CELL} > samples.txt
    bcftools reheader \
    -s samples.txt \
    -o ${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf.tmp \
        ${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf
    mv "${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf.tmp" "${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf"
    echo "END -- fix column name"

    bgzip -c ${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf > ${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf.gz
    tabix -p vcf ${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf.gz

    echo "Finished ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"
done

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- SCcaller"
echo "################################################################"


# 2.run LiRA
for CELL in "${CELLS[@]}"
do
    echo "Processing ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"
    
    lira setup --config ${LiRA_DIR}/${CELL}/config-${CELL}.txt
    lira split --config ${LiRA_DIR}/${CELL}/config-${CELL}.txt --chr chr12 --overwrite
    lira split --config ${LiRA_DIR}/${CELL}/config-${CELL}.txt --chr chr15 --overwrite
    echo "Generated ${CELL} candidate variants"

    # union all candidate of each cell
    OUTPUT="${LiRA_DIR}/combined_${CELL}.vcf.gz"

    INPUTS=()

    for CHR in "${CHROMS[@]}"; do
        VCF="${LiRA_DIR}/${CELL}/${CHR}/calls.vcf.gz"
        INPUTS+=("${VCF}")
    done

    bcftools concat -a -Oz -o "${OUTPUT}" "${INPUTS[@]}"
    tabix -f -p vcf "${OUTPUT}"
    bcftools index -f -c "${OUTPUT}"

    echo "Finished ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

done

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- LiRA"
echo "################################################################"

# 3. Union SCcaller and LiRA calls
# UnionLS.bash
OUT_DIR="${BASE}/results/UnionLS"

prep_vcf() {
    local in="$1" name="$2" out="$3" tmp="$4"

    bcftools view -h "${in}" | sed 's/^##FORMAT=<ID=AD,.*/##FORMAT=<ID=AD,Number=.,Type=Integer,Description="Allelic depths">/' > "${tmp}/${name}.header.txt"

    bcftools reheader -h "${tmp}/${name}.header.txt" "${in}" -o "${tmp}/${name}.fixed.vcf.gz"

    echo "${name}" > "${tmp}/${name}.sample.txt"
    bcftools reheader -s "${tmp}/${name}.sample.txt" "${tmp}/${name}.fixed.vcf.gz" -o "${tmp}/${name}.renamed.vcf.gz"

    bcftools annotate -x INFO,^FORMAT/GT,^FORMAT/AD,^FORMAT/GQ \
        "${tmp}/${name}.renamed.vcf.gz" -Oz -o "${out}"

    tabix -f -p vcf "${out}"
}


for CELL in "${CELLS[@]}"; do

    echo "Processing ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

    LIRA_VCF="${LiRA_DIR}/combined_${CELL}.vcf.gz"
    SCCALLER_VCF="${SCcaller_DIR}/${CELL}.filter.fixalt.std.vcf.gz"
    MERGED_OUT="${OUT_DIR}/${CELL}.union.LS.vcf.gz"

    TMP=$(mktemp -d "${OUT_DIR}/.tmp_${CELL}.XXXXXX")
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

    echo "Finished ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

done

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- UnionLS"
echo "################################################################"



# AddCallerLS

for CELL in "${CELLS[@]}"; do

    echo "Processing ${CELL}-- [$(date '+%Y-%m-%d %H:%M:%S')]"
    
    INPUT_DIR="${BASE}/results/UnionLS/${CELL}.union.LS.vcf.gz"
    OUT_DIR="${BASE}/results/UnionLS"
    OUTPUT="${OUT_DIR}/${CELL}_mergedHT_LS.final.vcf.gz"
    WITH_CALLER="${CELL}.union.withCaller.LS.vcf.gz"
    HEADER="${CELL}.header.tmp.txt"
    BODY="${CELL}.body.tmp.txt"
    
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

    }' | bgzip -c > "${OUTPUT}"

    tabix -f -p vcf "${OUTPUT}"
    
    rm -f \
        "${HEADER}" \
        "${BODY}" \
        "${WITH_CALLER}" \
        "${WITH_CALLER}.tbi"

    echo "Finished ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

done

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- AddCallerLS"
echo "################################################################"



############### Haplotype-based phasing ############### 
OUT_DIR="${BASE}/results/whatshap"

mkdir -p "${OUT_DIR}"

# 1.run whatshap for bulk
${WHATSHAP} phase \
-o ${OUT_DIR}/Whatshap_phase_Pipeline_bulk.vcf \
--reference ${REF} \
--indels \
${BASE}/results/gatk_bulk/bulk.vcf \
${BASE}/bam/bulk_RG.bam

bgzip -c ${OUT_DIR}/Whatshap_phase_Pipeline_bulk.vcf > ${OUT_DIR}/Whatshap_phase_Pipeline_bulk.vcf.gz

# 2.run whatshap for single cells
for CELL in "${CELLS[@]}"
do
    echo "Processing ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"
    
    ${WHATSHAP} phase \
    -o ${OUT_DIR}/Whatshap_phase_Pipeline_${CELL}.vcf \
        --reference ${REF} \
    --indels \
    ${BASE}/results/UnionLS/${CELL}_mergedHT_LS.final.vcf.gz \
    ${BASE}/bam/cells/${CELL}_RG.bam

    # rename column name
    echo "${CELL}" > sample.txt

    bcftools reheader \
        -s sample.txt \
        -o ${OUT_DIR}/Whatshap_phase_Pipeline_${CELL}.vcf.tmp \
        Whatshap_phase_Pipeline_node3cell1.vcf

    mv ${OUT_DIR}/Whatshap_phase_Pipeline_${CELL}.vcf.tmp ${OUT_DIR}/Whatshap_phase_Pipeline_${CELL}.vcf

    bgzip -c ${OUT_DIR}/Whatshap_phase_Pipeline_${CELL}.vcf > ${OUT_DIR}/Whatshap_phase_Pipeline_${CELL}.vcf.gz

    echo "Finished ${CELL} -- [$(date '+%Y-%m-%d %H:%M:%S')]"

done

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- phasing"
echo "################################################################"



############### Joint filtering ############### 
# merge bulk and single cells
# merge_bulk_cells.sh

OUT_DIR="${BASE}/results/JointFiltering"
WHATSHAP_DIR="${BASE}/results/whatshap"
BULK_VCF="${WHATSHAP_DIR}/Whatshap_phase_Pipeline_bulk.vcf.gz"
BULK_UPDATE_FORMATE="${OUT_DIR}/Whatshap_phase_Pipeline_bulk.formerge.vcf"
BULK_UPDATE_FORMATE_GZ="${BULK_UPDATE_FORMATE}.gz"
OUTPUT="${OUT_DIR}/Whatshap_phase_Pipeline_mergedHT_LS.vcf"
TMP_OUT="${OUT_DIR}/tmp.vcf"

mkdir -p "${OUT_DIR}"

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
' "${TMP_OUT}" > "${OUTPUT}"


rm -f "${TMP_OUT}"
rm -f "${BULK_UPDATE_FORMATE}"
rm -f "${BULK_UPDATE_FORMATE_GZ}"
rm -f "${BULK_UPDATE_FORMATE_GZ}.tbi"


echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- JointFiltering -- merge"
echo "################################################################"





# create new phase plocks
INPUT="${BASE}/results/Whatshap_phase_Pipeline_mergedHT_LS.vcf"
OUT_DIR="${BASE}/results/JointFiltering"
OUTPUT="${OUT_DIR}/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock.vcf"

mkdir -p "${OUT_DIR}"

# Create PB and NPB
awk '
BEGIN {

    FS = OFS = "\t"

}


function get_ps(format, sample, fmt, val, i, ps_idx, nfmt, nval) {
    nfmt = split(format, fmt, ":")
    nval = split(sample, val, ":")
    ps_idx = 0

    for (i = 1; i <= nfmt; i++) {
        if (fmt[i] == "PS") {
            ps_idx = i
            break
        }
    }
    
    # FORMAT does not contain PS
    if (ps_idx == 0) {
        return ""
    }

    # Sample does not have enough FORMAT values
    if (ps_idx > nval) {
        return ""
    }

    # Missing PS
    if (val[ps_idx] == "." || val[ps_idx] == "") {
        return ""
    }

    return val[ps_idx]
}


function append_format(sample_value, pb, npb) {
    return sample_value ":" pb ":" npb
}


# Save VCF meta header
/^##/ {
    meta[++n_meta] = $0
    next
}

# Save #CHROM header
/^#CHROM/ {
    chrom_header = $0
    nsample = NF - 9

    for (s = 1; s <= nsample; s++) {
        sample_name[s] = $(s + 9)
    }
    next
}


# Ignore other header lines
/^#/ {
    next
}



# Store variant records
{
    n++

    for (i = 1; i <= NF; i++) {
        field[n, i] = $i
    }

    nf[n] = NF
    chrom[n] = $1
    pos[n] = $2

    for (s = 1; s <= nsample; s++) {
        sample_col = s + 9
        ps[n, s] = get_ps($9, $sample_col)
    }
}

END {
    if (n == 0) {
        print "ERROR: no variant records found" > "/dev/stderr"
        exit 1
    }


    # Create sample-specific phase blocks (PB)
    for (s = 1; s <= nsample; s++) {
        current_ps = ""
        current_chr = ""
        block_id = 0

        for (i = 1; i <= n; i++) {
            row_ps = ps[i, s]
            if (chrom[i] != current_chr) {
                current_chr = chrom[i]
                current_ps = ""

                if (row_ps != "") {
                    block_id++
                    current_ps = row_ps
                    subblock[i, s] = "PS" block_id
                }
                else {
                    subblock[i, s] = "."
                }
                continue
            }


            # If no phase block started yet
            if (current_ps == "") {
                if (row_ps == "") {
                    subblock[i, s] = "."
                }
                else {
                    block_id++
                    current_ps = row_ps
                    subblock[i, s] = "PS" block_id
                }
            }


            # if already inside a phase block
            else {
                if (row_ps == "" || row_ps == current_ps) {
                    subblock[i, s] = "PS" block_id
                }
                else {
                    block_id++
                    current_ps = row_ps
                    subblock[i, s] = "PS" block_id
                }
            }
        }
    }



    # Create merged phase blocks (NPB): A new NPB starts when: chromosome changes or PB changes in ANY sample
    merged_id = 1
    merged_block[1] = "PS" merged_id

    for (i = 2; i <= n; i++) {
        new_block = 0

        if (chrom[i] != chrom[i - 1]) {
            new_block = 1
        }
        else {
            for (s = 1; s <= nsample; s++) {
                if (subblock[i, s] != subblock[i - 1, s]) {
                    new_block = 1
                    break
                }
            }
        }

        # Start new merged phase block
        if (new_block == 1) {
            merged_id++
        }

        merged_block[i] = "PS" merged_id
    }


    
    

    for (i = 1; i <= n_meta; i++) {
        print meta[i]
    }

    print "##FORMAT=<ID=PB,Number=1,Type=String,Description=\"Sample-specific phase block\">"
    print "##FORMAT=<ID=NPB,Number=1,Type=String,Description=\"New merged phase block across all samples\">"


    for (i = 1; i <= n; i++) {
        field[i, 9] = field[i, 9] ":PB:NPB"

        for (s = 1; s <= nsample; s++) {
            sample_col = s + 9
            field[i, sample_col] = append_format(field[i, sample_col], subblock[i, s], merged_block[i])
        }

        for (c = 1; c <= nf[i]; c++) {
            printf "%s%s", (c == 1 ? "" : OFS), field[i, c]
        }
        printf "\n"
    }

}

' "${INPUT}" > "${OUTPUT}"

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- END -- JointFiltering -- creat NPB"
echo "################################################################"


# joint filtering: add filter result and reason
# mark_rescue_haplotype.py
# haplotype inconsistent then joint filtering
export BASE="/analysis/tingting/Pipeline_SCUP"

python3 <<'PYTHON'
import os

BASE = os.environ["BASE"]
OUT_DIR= f"{BASE}/results/JointFiltering"
INPUT = f"{OUT_DIR}/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock.vcf"
OUTPUT = f"{OUT_DIR}/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock_marked_rescue.tsv"

BULK_NAME = "bulk"

os.makedirs(OUT_DIR, exist_ok=True)

multipleToolsFilter = True

CELL_NAMES = [
 "node3cell1"
,"node4cell1"
,"node4cell2"
,"node6cell1"
]


def parse_sample(fmt_keys, sample):
    return dict(
        zip(
            fmt_keys,
            sample.split(":")
        )
    )

def get_field(sample_dict,key,default="."):
    return sample_dict.get(
        key,
        default
    )

def normalize_gt(gt):
    return gt.replace("|","/")

def is_missing_gt(gt):
    return gt in ("./.",".|.",".")


def is_variant_gt(gt):
    if is_missing_gt(gt):
        return False
    return normalize_gt(gt) not in ("0/0",".")


def is_gt_conflict(gts):
    non_missing = [
        normalize_gt(gt)
        for gt in gts
        if not is_missing_gt(gt)
    ]
    has_11 = any(
        gt == "1/1"
        for gt in non_missing
    )
    has_different_gt = any(
        gt != "1/1"
        for gt in non_missing
    )
    return (
        has_11
        and has_different_gt
    )



def called_by_multiple_tools(sample_dict):
    support_count = 0

    for tool in ("L","S","Q"):
        value = get_field(sample_dict,tool,".")
        if value == "1":
            support_count += 1
    return support_count >= 2


def allele_to_base(allele,ref,alt):
    alts = alt.split(",")
    if allele == ".":
        return "N"
    if allele == "0":
        return ref
    if allele.isdigit():
        idx = int(allele) - 1
        if (
            0 <= idx < len(alts)
        ):
            return alts[idx]
    return "N"



def gt_to_haplotypes(gt,ref,alt):
    if is_missing_gt(gt):
        return ("N", "N")
    if "|" in gt:
        a1, a2 = gt.split("|")
        return (allele_to_base(a1,ref,alt),allele_to_base(a2,ref,alt))
    
    gt_norm = normalize_gt(gt)
    if gt_norm == "1/1":
        base = allele_to_base("1",ref,alt)
        return (base,base)
    if gt_norm == "0/0":
        return (ref,ref)
    return ("N","N")


def informative(hap):
    return not (
        hap[0] == "N"
        and hap[1] == "N"
    )

def phased_info_count(haps):
    return sum(
        1
        for hap in haps
        if informative(hap)
    )


def compatible(a, b):
    return (
        a == "N"
        or b == "N"
        or a == b
    )


def compare_orientation(anchor_hap,sample_hap):
    a0, a1 = anchor_hap
    s0, s1 = sample_hap

    same_ok = (
        compatible(a0, s0)
        and compatible(a1, s1)
    )

    swap_ok = (
        compatible(a0, s1)
        and compatible(a1, s0)
    )

    if same_ok and not swap_ok:
        return "same"
    if swap_ok and not same_ok:
        return "swap"
    return "unknown"


def choose_anchor_sample(block_rows,nsample):
    best_sample = 0
    best_count = -1

    for s in range(nsample):
        count = 0
        for row in block_rows:
            if row["gt_conflict"]:
                continue
            if informative(row["haps"][s]):
                count += 1
        if count > best_count:
            best_count = count
            best_sample = s
    return best_sample

def determine_orientations(block_rows,nsample):
    anchor = choose_anchor_sample(block_rows,nsample)
    orientations = {anchor: "same"}

    for s in range(nsample):
        if s == anchor:
            continue
        orientations[s] = "unknown"
        for row in block_rows:
            if row["gt_conflict"]:
                continue
            anchor_hap = (row["haps"][anchor])
            sample_hap = (row["haps"][s])
            if (not informative(anchor_hap) or not informative(sample_hap)):
                continue

            ori = compare_orientation(anchor_hap,sample_hap)
            if ori != "unknown":
                orientations[s] = ori
                break
    return (anchor,orientations)

def orient_haps(hap,orientation):
    if orientation == "swap":
        return (hap[1],hap[0])
    return hap


def haplotype_consistent(row,anchor,orientations):
    oriented = []

    for i, hap in enumerate(row["haps"]):
        if i == anchor:
            oriented.append(hap)
        else:
            oriented.append(orient_haps(hap,orientations.get(i,"same")))

    h0 = [
        x[0]
        for x in oriented
        if x[0] != "N"
    ]
    h1 = [
        x[1]
        for x in oriented
        if x[1] != "N"
    ]

    if (len(h0) < 2 or len(h1) < 2):
        return False
    return (len(set(h0)) == 1 and len(set(h1)) == 1)



def get_variant_support(row,cell_indices,bulk_indices):
    variant_cells = [
        i
        for i in cell_indices
        if is_variant_gt(
            row["gts"][i]
        )
    ]

    bulk_support = any(
        is_variant_gt(
            row["gts"][i]
        )
        for i in bulk_indices
    )
    return (variant_cells,bulk_support)



def one_cell_multiple_tools(row,variant_cells):
    if len(variant_cells) != 1:
        return False
    cell_index = (variant_cells[0])
    return (called_by_multiple_tools(row["samples"][cell_index]))


# Restore missing #CHROM header
SOURCE_VCF = f"{OUT_DIR}/Whatshap_phase_Pipeline_mergedHT_LS.vcf"

with open(SOURCE_VCF) as f:
    source_header = next(
        (line for line in f if line.startswith("#CHROM")),
        None
    )

if source_header is None:
    raise ValueError("Source VCF does not contain #CHROM header")

with open(INPUT) as f:
    lines = f.readlines()

if not any(line.startswith("#CHROM") for line in lines):
    with open(INPUT, "w") as f:
        inserted = False

        for line in lines:
            if not inserted and not line.startswith("#"):
                f.write(source_header)
                inserted = True

            f.write(line)

    print("Restored missing #CHROM header")



rows = []
header = None
sample_names = []

with open(INPUT) as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            header = line
            header_cols = (line.split("\t"))
            sample_names = (header_cols[9:])
            continue
        if not line:
            continue

        cols = line.split("\t")
        fmt_keys = (cols[8].split(":"))
        samples = [parse_sample(fmt_keys,sample_col) for sample_col in cols[9:]]
        gts = [get_field(sample,"GT","./.") for sample in samples]
        npb = get_field(samples[0],"NPB",".")
        haps = [gt_to_haplotypes(gt,cols[3],cols[4]) for gt in gts]

        rows.append({"line":line,"gts":gts,"npb":npb,"haps":haps,"samples":samples,"gt_conflict":is_gt_conflict(gts)})

if header is None:
    raise ValueError("Input VCF is missing the #CHROM header")

nsample = len(sample_names)
cell_indices = [i for i, name in enumerate(sample_names) if name in CELL_NAMES]
bulk_indices = [i for i, name in enumerate(sample_names) if name == BULK_NAME]



# Group by NPB
blocks = {}
for row in rows:
    blocks.setdefault(row["npb"],[]).append(row)



# Apply filtering
with open(OUTPUT, "w") as out:
    out.write(
        header
        + "\tvariant_cell_count"
        + "\tvariant_cells"
        + "\tbulk_support"
        + "\tmultiple_tools_support"
        + "\thaplotype_status"
        + "\tmark"
        + "\treason\n"
    )

    for npb, block_rows in blocks.items():
        anchor, orientations = (determine_orientations(block_rows,nsample))

        for row in block_rows:
            variant_cells, bulk_support = (get_variant_support(row,cell_indices,bulk_indices))
            variant_cell_count = (len(variant_cells))
            variant_cell_names = [sample_names[i] for i in variant_cells]
            multi_tools = (one_cell_multiple_tools(row,variant_cells))
            multi_tools_text = ("yes" if multi_tools else "no")
            has_haplotype = (phased_info_count(row["haps"]) > 0)

            if has_haplotype:
                hap_consistent = (haplotype_consistent(row,anchor,orientations))
            else:
                hap_consistent = False
            if not has_haplotype:
                haplotype_status = ("no haplotype information")
            elif hap_consistent:
                haplotype_status = ("consistent")
            else:
                haplotype_status = ("inconsistent")



            # GT conflict
            if row["gt_conflict"]:
                mark = "keep"
                reason = ("GT conflict")
            # Haplotype exists AND is consistent
            elif (has_haplotype and hap_consistent):
                mark = "keep"
                reason = ("haplotype consistent")
            # Joint filtering
            elif (not has_haplotype or not hap_consistent):
                # one cell
                if variant_cell_count == 1:
                    # One cell + bulk
                    if bulk_support:
                        mark = "keep"
                        reason = ("Variant called by one cell and bulk")
                    # One cell + multiple tools
                    elif (multipleToolsFilter and multi_tools):
                        mark = "keep"
                        reason = ("Variant called by one cell and multiple tools")
                    # One cell + one tool
                    else:
                        mark = "filter"
                        reason = ("Joint filter,only one tool/cell support")
                # Multiple cells
                elif variant_cell_count >= 2:
                    mark = "keep"
                    reason = ("Variant called by multiple cells")
                else:
                    mark = "filter"
                    reason = "other"
            else:
                mark = "filter"
                reason = "other"


            out.write(row["line"]
                + "\t"+ str(variant_cell_count)
                + "\t"+ (",".join(variant_cell_names)if variant_cell_names else ".")
                + "\t"+ ("yes" if bulk_support else "no")
                + "\t"+ multi_tools_text
                + "\t"+ haplotype_status
                + "\t"+ mark
                + "\t"+ reason
                + "\n"
            )


print("END ")




# convert result to standard VCF file: Convert TSV to standard VCF 4.2.
import os
import csv
import re

BASE = os.environ["BASE"]
OUT_DIR = f"{BASE}/results/JointFiltering"

INPUT = f"{OUT_DIR}/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock_marked_rescue.tsv"
OUTPUT = f"{OUT_DIR}/Variant.vcf"

SOURCE_VCF = f"{OUT_DIR}/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock.vcf"

STANDARD_COLUMNS = [
    "#CHROM", "POS", "ID", "REF", "ALT",
    "QUAL", "FILTER", "INFO", "FORMAT"
]

MISS_COLUMNS = [
    "variant_cell_count",
    "variant_cells",
    "bulk_support",
    "multiple_tools_support",
    "haplotype_status",
    "mark",
    "reason"
]

os.makedirs(OUT_DIR, exist_ok=True)


def sanitize_reason(value):
    value = value.strip()
    if not value or value == ".":
        return "."
    value = re.sub(r"[\s:;,=]+", "_", value)
    return value


# Read metadata from original VCF
metadata = []

with open(SOURCE_VCF) as f:
    for line in f:
        if line.startswith("##"):
            metadata.append(line.rstrip("\n"))
        elif line.startswith("#CHROM"):
            break

metadata = [
    line for line in metadata
    if not line.startswith("##FORMAT=<ID=MARK,")
    and not line.startswith("##FORMAT=<ID=REASON,")
]

if not any(x.startswith("##fileformat=") for x in metadata):
    metadata.insert(0, "##fileformat=VCFv4.2")

metadata.append(
    '##FORMAT=<ID=MARK,Number=1,Type=String,Description="SCUP filtering decision: keep or filter">'
)

metadata.append(
    '##FORMAT=<ID=REASON,Number=1,Type=String,Description="Reason for SCUP filtering">'
)


# Counters
total = 0
keep_count = 0
filter_count = 0

with open(INPUT, newline="") as fin, open(OUTPUT, "w") as fout:

    reader = csv.reader(fin, delimiter="\t")

    header = next(reader)
    header = [x.strip() for x in header]

    if header[:9] != STANDARD_COLUMNS:
        raise ValueError("Invalid input VCF columns")

    for col in MISS_COLUMNS:
        if col not in header:
            raise ValueError(f"Missing column: {col}")

    mark_idx = header.index("mark")
    reason_idx = header.index("reason")
    sample_end = header.index("variant_cell_count")
    sample_names = header[9:sample_end]

    if not sample_names:
        raise ValueError("No sample columns found")

    # Write VCF metadata
    for line in metadata:
        fout.write(line + "\n")

    # Write VCF header
    fout.write(
        "\t".join(STANDARD_COLUMNS + sample_names) + "\n"
    )

    for row in reader:

        if not row:
            continue

        if len(row) != len(header):
            raise ValueError(
                f"Unexpected column count at record {total + 1}"
            )

        total += 1

        mark = row[mark_idx].strip().lower()

        if mark not in ("keep", "filter"):
            raise ValueError(f"Unknown mark: {mark}")

        # Only retain variants with mark=keep
        if mark == "filter":
            filter_count += 1
            continue

        keep_count += 1

        reason = "."

        vcf_fields = row[:sample_end]

        original_format = vcf_fields[8]
        vcf_fields[8] = original_format + ":MARK:REASON"

        for i in range(9, sample_end):
            vcf_fields[i] = (
                vcf_fields[i] + ":" + mark + ":" + reason
            )

        fout.write("\t".join(vcf_fields) + "\n")

print("END")

PYTHON

echo "[$(date '+%Y-%m-%d %H:%M:%S')] -- Whole Pipeline END"
