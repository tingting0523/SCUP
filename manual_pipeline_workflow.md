
manual pipeline workflow
--------------------------------
1. Data input and preprocessing
```bash
# 1: Mapping: please input the sample_number(node3cell1) as the parameter here
./createBam.sh node3cell1

# 2: GATK Calling
./gatk_cell.sh  
./gatk_bulk.sh   
./gatk_joint.sh
```

2. Variant Calling
```bash
# SCcaller
./runSccaller_parallel.bash node3cell1
awk 'BEGIN{FS="\t"} !/^#/ && $7=="." && $10 !~ /^0\/0/ {print}' node3cell1.vcfs > node3cell1.filter.vcf    # initial filter

# LiRA
lira setup --config config-node3cell1.txt
lira split --config config-node3cell1.txt --chr chr12 --overwrite
lira split --config config-node3cell1.txt --chr chr15 --overwrite

# Union SCcaller and LiRA calls
./UnionLS.bash
./AddCallerLS.sh
```

3. Haplotype-based phasing
```bash
# run whatshap for bulk
/home/singhv4/miniconda3/envs/whatshap-env/bin/whatshap phase \
-o /analysis/tingting/Pipeline_SCUP/results/whatshap/Whatshap_phase_Pipeline_bulk.vcf \
--reference /references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa \
--indels \
/analysis/tingting/Pipeline_SCUP/results/gatk_bulk/bulk.vcf \
/analysis/tingting/Pipeline_SCUP/bam/bulk_RG.bam

# run whatshap for single cells
/home/singhv4/miniconda3/envs/whatshap-env/bin/whatshap phase \
-o /analysis/tingting/Pipeline_SCUP/results/whatshap/Whatshap_phase_Pipeline_node6cell1.vcf \
--reference /references/genomes/hg38/hg38_chr6_chr9_chr12_chr15.fa \
--indels \
/analysis/tingting/Pipeline_SCUP/results/UnionLS/node6cell1_mergedHT_LS.final.vcf.gz \
/analysis/tingting/Pipeline_SCUP/bam/cells/node6cell1_RG.bam

```

4. Joint filtering
```bash
# merge bulk and single cells
./merge_bulk_cells.sh

# create new phase plocks
./create_phase_block.sh

# joint filtering: add filter result and reason
python3 mark_rescue_haplotype.py

# convert result to standard VCF file
python3 convert_to_vcf.py
```

5. Output
Variant.vcf

