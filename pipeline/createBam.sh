hisat2 -p 32 -x /references/genomes/hg38/hg38 -1 /analysis/tingting/Pipeline_SCUP/fastq/${accessionNumber}_1.fastq \
-2 /analysis/tingting/Pipeline_SCUP/fastq/${accessionNumber}/${accessionNumber}_2.fastq | \
tee >(samtools flagstat - > /analysis/tingting/Pipeline_SCUP/fastq/${accessionNumber}.flagstat) | \
samtools sort -O BAM | \
tee /analysis/tingting/Pipeline_SCUP/fastq/${accessionNumber}.bam | \
samtools index - /analysis/tingting/Pipeline_SCUP/fastq/${accessionNumber}.bam.bai 2>./error.txt
