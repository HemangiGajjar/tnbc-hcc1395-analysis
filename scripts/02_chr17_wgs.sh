#!/usr/bin/env bash
# Stage 2: chr17 whole genome analysis, HCC1395 (tumor) vs HCC1395BL (normal), SEQC2 data
# Run with the 'tnbc' environment active:  bash scripts/02_chr17_wgs.sh
set -euo pipefail

PROJECT="${PROJECT:-$HOME/tnbc_project}"
SEQC=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG
REF="$PROJECT/ref/GRCh38.d1.vd1.fa"
OUT="$PROJECT/results/wgs"
BAM="$PROJECT/data/wgs"
mkdir -p "$PROJECT"/{ref,truth} "$OUT/loh" "$BAM"

# 1. Reference genome
cd "$PROJECT/ref"
if [[ ! -f $REF ]]; then
  wget -c https://api.gdc.cancer.gov/data/254f697d-310d-4d7d-a27b-27fbf767a834 -O GRCh38.d1.vd1.fa.tar.gz
  tar -xzf GRCh38.d1.vd1.fa.tar.gz
fi
[[ -f $REF.fai ]] || samtools faidx "$REF"
[[ -f GRCh38.d1.vd1.dict ]] || gatk CreateSequenceDictionary -R "$REF"

# 2. chr17 reads (skipped if the file is already complete)
cd "$BAM"
printf 'sample\treads\tpct_covered\tmean_depth\n' > "$OUT/coverage.tsv"
for s in T N; do
  f=${s}_wgs_chr17.bam
  if ! samtools quickcheck $f 2>/dev/null; then
    samtools view -b -X -o $f \
      $SEQC/data/WGS/WGS_EA_${s}_1.bwa.dedup.bam $SEQC/data/WGS/WGS_EA_${s}_1.bwa.dedup.bai chr17
  fi
  samtools index $f
  samtools coverage -r chr17 $f | awk -v s=$s 'NR==2 {print s"\t"$4"\t"$6"\t"$7}' >> "$OUT/coverage.tsv"
done

# 3. Somatic variants
cd "$OUT"
NORMAL=$(samtools view -H "$BAM/N_wgs_chr17.bam" | awk '/^@RG/ && !n {for (i=1;i<=NF;i++) if ($i ~ /^SM:/) n=substr($i,4)} END {print n}')
gatk Mutect2 -R "$REF" -I "$BAM/T_wgs_chr17.bam" -I "$BAM/N_wgs_chr17.bam" \
  -normal "$NORMAL" -L chr17 --native-pair-hmm-threads 8 -O chr17_wgs_unfiltered.vcf.gz
gatk FilterMutectCalls -R "$REF" -V chr17_wgs_unfiltered.vcf.gz -O chr17_wgs_filtered.vcf.gz
bcftools view -f PASS chr17_wgs_filtered.vcf.gz -Oz -o chr17_wgs_pass.vcf.gz
bcftools index -f -t chr17_wgs_pass.vcf.gz

# 4. Annotation
conda run --no-capture-output -n annot snpEff -Xmx8g hg38 chr17_wgs_pass.vcf.gz > chr17_wgs_annotated.vcf
{
  printf 'gene\tconsequence\tprotein_change\timpact\tposition\n'
  bcftools query -f '%POS\t%REF\t%ALT\t%INFO/ANN\n' chr17_wgs_annotated.vcf |
    awk -F'\t' '{split($4,a,"|"); if (a[3]=="HIGH" || a[3]=="MODERATE") print a[4]"\t"a[2]"\t"a[11]"\t"a[3]"\t"$1}'
} > important_variants_wgs.tsv

# 5. Benchmark against the SEQC2 high-confidence calls
cd "$PROJECT/truth"
URL=$SEQC/release/latest
for f in high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz; do
  wget -c $URL/$f
  bcftools index -f -t $f
done
wget -c $URL/High-Confidence_Regions_v1.2.bed
bcftools concat -a high-confidence_s*.vcf.gz -r chr17 -Oz -o truth.vcf.gz
samtools depth -r chr17 -Q 20 "$BAM/T_wgs_chr17.bam" "$BAM/N_wgs_chr17.bam" |
  awk '$3>=20 && $4>=20 {if ($2!=end+1) {if (end) print "chr17\t" start-1 "\t" end; start=$2} end=$2}
       END {print "chr17\t" start-1 "\t" end}' > covered_wgs.bed
for n in truth mine; do
  in=truth.vcf.gz; [[ $n == mine ]] && in="$OUT/chr17_wgs_pass.vcf.gz"
  bcftools view -T High-Confidence_Regions_v1.2.bed "$in" |
    bcftools view -T covered_wgs.bed |
    bcftools norm -f "$REF" -m -any -Oz -o ${n}_wgs_eval.vcf.gz
  bcftools index -f -t ${n}_wgs_eval.vcf.gz
done
bcftools isec -p compare_wgs truth_wgs_eval.vcf.gz mine_wgs_eval.vcf.gz
printf 'missed\t%s\nextra\t%s\nmatched\t%s\n' \
  "$(grep -vc '^#' compare_wgs/0000.vcf)" "$(grep -vc '^#' compare_wgs/0001.vcf)" "$(grep -vc '^#' compare_wgs/0002.vcf)" \
  > "$OUT/benchmark_counts_wgs.tsv"

# 6. Loss of heterozygosity: inherited two-version sites in the normal, counted in the tumor
bcftools mpileup -r chr17 -f "$REF" -q 20 -Q 20 -a AD -Ou "$BAM/N_wgs_chr17.bam" |
  bcftools call -mv -Ou | bcftools view -v snps -m2 -M2 -Ou |
  bcftools query -f '%POS\t%ALT[\t%AD]\n' |
  awk -F'\t' '{split($3,d,","); t=d[1]+d[2]; if (t>=30 && d[2]/t>=0.35 && d[2]/t<=0.65) print $1"\t"$2"\t"d[1]"\t"d[2]}' > "$OUT/loh/normal_het.tsv"
awk '{print "chr17\t"$1}' "$OUT/loh/normal_het.tsv" > "$OUT/loh/positions.tsv"
bcftools mpileup -r chr17 -T "$OUT/loh/positions.tsv" -f "$REF" -q 20 -Q 20 -a AD -Ou "$BAM/T_wgs_chr17.bam" |
  bcftools query -f '%POS\t%ALT[\t%AD]\n' > "$OUT/loh/tumor_counts.tsv"
awk -F'\t' 'NR==FNR {alt[$1]=$2; nd[$1]=$3+$4; next}
($1 in alt) {k=split($2,A,","); split($3,D,","); r=D[1]; a=0
  for (i=1;i<=k;i++) if (A[i]==alt[$1]) a=D[i+1]
  t=r+a; if (t<20) next
  w=int($1/5000000); m=(a<r?a:r)/t
  c[w]++; s[w]+=m; if (m<0.1) l[w]++; td[w]+=t; no[w]+=nd[$1]}
END {print "Mb\tsites\tminor_fraction\tpct_one_copy_only\tdepth_T/N"
  for (w=0;w<=16;w++) if (c[w]) printf "%d-%d\t%d\t%.2f\t%.0f\t%.2f\n", w*5, w*5+5, c[w], s[w]/c[w], 100*l[w]/c[w], td[w]/no[w]}' \
  "$OUT/loh/normal_het.tsv" "$OUT/loh/tumor_counts.tsv" > "$OUT/loh/loh_summary.tsv"
echo "Stage 2 finished"
