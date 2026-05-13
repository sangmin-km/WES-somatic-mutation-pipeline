#!/bin/bash
# =============================================================================
# WES Somatic Mutation Calling Pipeline
# GATK Best Practices (Primary + Secondary Analysis)
#
# Data:
#   Tumor  : SRR1517848 (HCC1395 유방암 세포주, WES)
#   Normal : SRR1517849 (HCC1395BL 매칭 정상 세포주, WES)
#   Ref    : hg38 (UCSC)
#   dbSNP  : dbSNP138 (chr prefix 변환본)
#
# Tools:
#   FastQC 0.12.1, Trimmomatic 0.40, BWA 0.7.19
#   samtools 1.23.1, Picard 3.4.0, GATK 4.6.2.0
# =============================================================================

set -euo pipefail

# =============================================================================
# 경로 설정
# =============================================================================
BASE=/data/home/ksm980226/TCGA_project
RAW=$BASE/data/raw
REF=$BASE/data/ref
BAM=$BASE/results/bam
VCF=$BASE/results/vcf
FASTQC=$BASE/results/fastqc
LOG=$BASE/logs

ADAPTER=$CONDA_PREFIX/share/trimmomatic-0.40-0/adapters/TruSeq3-PE.fa
REFERENCE=$REF/hg38.fa
DBSNP=$REF/dbsnp138_hg38_chr.vcf.gz

TUMOR_R1=$RAW/SRR1517848_1.fastq.gz
TUMOR_R2=$RAW/SRR1517848_2.fastq.gz
NORMAL_R1=$RAW/SRR1517849_1.fastq.gz
NORMAL_R2=$RAW/SRR1517849_2.fastq.gz

THREADS=4

# =============================================================================
# 1. Primary Analysis — QC
# =============================================================================
fastqc $RAW/*.fastq.gz \
    -o $FASTQC \
    -t $THREADS

# =============================================================================
# 2. Primary Analysis — Trimming
# =============================================================================
trimmomatic PE \
    $TUMOR_R1 $TUMOR_R2 \
    $RAW/SRR1517848_1_trimmed.fastq.gz $RAW/SRR1517848_1_unpaired.fastq.gz \
    $RAW/SRR1517848_2_trimmed.fastq.gz $RAW/SRR1517848_2_unpaired.fastq.gz \
    ILLUMINACLIP:$ADAPTER:2:30:10 \
    LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 \
    -threads $THREADS \
    2>&1 | tee $LOG/trimmomatic_tumor.log

trimmomatic PE \
    $NORMAL_R1 $NORMAL_R2 \
    $RAW/SRR1517849_1_trimmed.fastq.gz $RAW/SRR1517849_1_unpaired.fastq.gz \
    $RAW/SRR1517849_2_trimmed.fastq.gz $RAW/SRR1517849_2_unpaired.fastq.gz \
    ILLUMINACLIP:$ADAPTER:2:30:10 \
    LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 \
    -threads $THREADS \
    2>&1 | tee $LOG/trimmomatic_normal.log

# =============================================================================
# 3. Secondary Analysis — Alignment
# =============================================================================

# 참조 유전체 인덱싱 (최초 1회만 실행)
# bwa index $REFERENCE
# samtools faidx $REFERENCE
# gatk CreateSequenceDictionary -R $REFERENCE -O $REF/hg38.dict

bwa mem -t $THREADS \
    -R "@RG\tID:tumor\tSM:tumor\tPL:ILLUMINA\tLB:lib1" \
    $REFERENCE \
    $RAW/SRR1517848_1_trimmed.fastq.gz \
    $RAW/SRR1517848_2_trimmed.fastq.gz \
    2> $LOG/bwa_tumor.log | \
    samtools sort -@ $THREADS -o $BAM/tumor.bam

bwa mem -t $THREADS \
    -R "@RG\tID:normal\tSM:normal\tPL:ILLUMINA\tLB:lib1" \
    $REFERENCE \
    $RAW/SRR1517849_1_trimmed.fastq.gz \
    $RAW/SRR1517849_2_trimmed.fastq.gz \
    2> $LOG/bwa_normal.log | \
    samtools sort -@ $THREADS -o $BAM/normal.bam

samtools index $BAM/tumor.bam
samtools index $BAM/normal.bam

# =============================================================================
# 4. Secondary Analysis — Mark Duplicates
# =============================================================================
picard MarkDuplicates \
    -I $BAM/tumor.bam \
    -O $BAM/tumor_markdup.bam \
    -M $LOG/tumor_markdup_metrics.txt \
    2>&1 | tee $LOG/tumor_markdup.log

picard MarkDuplicates \
    -I $BAM/normal.bam \
    -O $BAM/normal_markdup.bam \
    -M $LOG/normal_markdup_metrics.txt \
    2>&1 | tee $LOG/normal_markdup.log

samtools index $BAM/tumor_markdup.bam
samtools index $BAM/normal_markdup.bam

# =============================================================================
# 5. Secondary Analysis — BQSR
# =============================================================================
gatk BaseRecalibrator \
    -I $BAM/tumor_markdup.bam \
    -R $REFERENCE \
    --known-sites $DBSNP \
    -O $LOG/tumor_recal.table \
    2>&1 | tee $LOG/tumor_baserecal.log

gatk BaseRecalibrator \
    -I $BAM/normal_markdup.bam \
    -R $REFERENCE \
    --known-sites $DBSNP \
    -O $LOG/normal_recal.table \
    2>&1 | tee $LOG/normal_baserecal.log

gatk ApplyBQSR \
    -I $BAM/tumor_markdup.bam \
    -R $REFERENCE \
    --bqsr-recal-file $LOG/tumor_recal.table \
    -O $BAM/tumor_final.bam \
    2>&1 | tee $LOG/tumor_applybqsr.log

gatk ApplyBQSR \
    -I $BAM/normal_markdup.bam \
    -R $REFERENCE \
    --bqsr-recal-file $LOG/normal_recal.table \
    -O $BAM/normal_final.bam \
    2>&1 | tee $LOG/normal_applybqsr.log

# =============================================================================
# 6. Secondary Analysis — Variant Calling
# =============================================================================
gatk Mutect2 \
    -R $REFERENCE \
    -I $BAM/tumor_final.bam \
    -I $BAM/normal_final.bam \
    -normal normal \
    --germline-resource $DBSNP \
    -O $VCF/somatic_final.vcf.gz \
    2>&1 | tee $LOG/mutect2_final.log

# =============================================================================
# 7. Secondary Analysis — Variant Filtering
# =============================================================================
gatk FilterMutectCalls \
    -R $REFERENCE \
    -V $VCF/somatic_final.vcf.gz \
    -O $VCF/somatic_final_filtered.vcf.gz \
    2>&1 | tee $LOG/filter_mutect_final.log
