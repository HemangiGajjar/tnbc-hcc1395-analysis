#!/usr/bin/env bash
# Stage 1: somatic variants on chr17, HCC1395 (tumor) vs HCC1395BL (normal), SEQC2 exome data
# Run from anywhere with the 'tnbc' environment active:  bash scripts/01_chr17_somatic.sh
# Project folder defaults to ~/tnbc_project
set -euo pipefail

PROJECT="${PROJECT:-$HOME/tnbc_project}"
BASE=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES
REF=GRCh38.d1.vd1.fa
mkdir -p "$PROJECT"/{data,ref,results}

# 1. Get chr17 reads from the aligned, duplicate-marked BAM files
cd "$PROJECT/data"
for s in T N; do
  samtools view -b -X -o ${s}_chr17.bam \
    $BASE/WES_EA_${s}_1.bwa.dedup.bam $BASE/WES_EA_${s}_1.bwa.dedup.bai chr17
  samtools index ${s}_chr17.bam
  samtools flagstat ${s}_chr17.bam > ../results/${s}_chr17.flagstat.txt
done

# 2. Reference genome (the same build used to align the reads)
cd "$PROJECT/ref"
if [[ ! -f $REF ]]; then
  wget -c https://api.gdc.cancer.gov/data/254f697d-310d-4d7d-a27b-27fbf767a834 -O $REF.tar.gz
  tar -xzf $REF.tar.gz
fi
[[ -f $REF.fai ]] || samtools faidx $REF
[[ -f GRCh38.d1.vd1.dict ]] || gatk CreateSequenceDictionary -R $REF

# 3. Call and filter somatic variants
cd "$PROJECT/results"
gatk Mutect2 -R ../ref/$REF \
  -I ../data/T_chr17.bam -I ../data/N_chr17.bam \
  -normal WES_EA_N_1 -L chr17 --native-pair-hmm-threads 8 \
  -O chr17_unfiltered.vcf.gz
gatk FilterMutectCalls -R ../ref/$REF \
  -V chr17_unfiltered.vcf.gz -O chr17_filtered.vcf.gz
bcftools view -f PASS chr17_filtered.vcf.gz -Oz -o chr17_pass.vcf.gz
bcftools index -f -t chr17_pass.vcf.gz

# 4. Annotate (snpEff needs Java 21, so it runs in the separate 'annot' environment)
conda run --no-capture-output -n annot \
  snpEff -Xmx8g hg38 chr17_pass.vcf.gz > chr17_annotated.vcf

# 5. Table of protein-affecting variants
{
  printf 'gene\tconsequence\tprotein_change\timpact\tposition\n'
  bcftools query -f '%POS\t%REF\t%ALT\t%INFO/ANN\n' chr17_annotated.vcf |
    awk -F'\t' '{split($4,a,"|"); if (a[3]=="HIGH" || a[3]=="MODERATE") print a[4]"\t"a[2]"\t"a[11]"\t"a[3]"\t"$1}'
} > important_variants.tsv

# 6. Compare with the SEQC2 high-confidence call set
URL=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/latest
mkdir -p "$PROJECT/truth"
cd "$PROJECT/truth"
for f in high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz; do
  wget -c $URL/$f
  bcftools index -f -t $f
done
wget -c $URL/High-Confidence_Regions_v1.2.bed

# Positions with at least 20 reads (mapping quality 20+) in both samples
samtools depth -r chr17 -Q 20 ../data/T_chr17.bam ../data/N_chr17.bam |
  awk '$3>=20 && $4>=20 {if ($2!=end+1) {if (end) print "chr17\t" start-1 "\t" end; start=$2} end=$2} END {print "chr17\t" start-1 "\t" end}' > covered.bed

bcftools concat -a high-confidence_s*.vcf.gz -r chr17 -Oz -o truth.vcf.gz
for n in truth mine; do
  in=truth.vcf.gz; [[ $n == mine ]] && in=../results/chr17_pass.vcf.gz
  bcftools view -T High-Confidence_Regions_v1.2.bed $in |
    bcftools view -T covered.bed |
    bcftools norm -f ../ref/$REF -m -any -Oz -o ${n}_eval.vcf.gz
  bcftools index -f -t ${n}_eval.vcf.gz
done
bcftools isec -p compare truth_eval.vcf.gz mine_eval.vcf.gz

printf 'missed\t%s\nextra\t%s\nmatched\t%s\n' \
  "$(grep -vc '^#' compare/0000.vcf)" "$(grep -vc '^#' compare/0001.vcf)" "$(grep -vc '^#' compare/0002.vcf)" \
  > ../results/benchmark_counts.tsv
