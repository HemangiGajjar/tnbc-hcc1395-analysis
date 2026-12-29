# Somatic mutations on chromosome 17 in a triple-negative breast cancer cell line

## Question
Which DNA changes on chr17 are present in HCC1395 (tumor) but not in HCC1395BL (matched normal, same donor)?

## Data
SEQC2 Somatic Mutation Working Group exome data (SRA study SRP162370), one replicate per sample
(WES_EA_T_1 and WES_EA_N_1), BWA-aligned and duplicate-marked BAM files from the NCBI FTP site.
Reference: GRCh38.d1.vd1.

## Setup (WSL Ubuntu, conda)
    mamba create -n tnbc  -c conda-forge -c bioconda samtools bcftools bwa gatk4 fastqc fastp snpeff -y
    mamba create -n annot -c conda-forge -c bioconda snpeff bcftools openjdk=21 -y

Two environments are needed: GATK here runs on Java 17, snpEff needs Java 21.

## Run
    conda activate tnbc
    bash scripts/01_chr17_somatic.sh

## Results
| Measure | Tumor | Normal |
|---|---|---|
| Reads on chr17 (total) | 10,790,290 | 10,262,948 |
| Mapped | 99.97% | 99.97% |
| Duplicates (approx.) | 22% | 27% |

- Candidate variants: 551. Passed filtering: 107 (93 SNVs, 12 indels, 2 other).
- 21 variants with predicted HIGH or MODERATE protein impact.
- TP53 p.Arg175His: allele fraction 0.99 in tumor (1 reference / 252 alternate reads) and
  0.012 in normal (210 / 1). This suggests loss of the normal allele.

## Benchmark against the SEQC2 high-confidence call set
Compared within the high-confidence regions, at positions with at least 20 reads in both samples.

| Matched | Missed | Extra | Recall | Precision |
|---|---|---|---|---|
| 61 | 5 | 11 | 92% | 85% |

Of the 107 passed variants, 72 fell in the evaluated positions.

## Limitations
- Chromosome 17 only, one replicate, a cell line rather than a patient tumor.
- No germline population resource, panel of normals or contamination estimate was used.
- Calls were not restricted to the exome capture target regions.
- The benchmark covers only trusted regions with at least 20 reads in both samples.
- Predicted impact does not show that a variant drives cancer.
