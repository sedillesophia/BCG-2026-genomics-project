# BCG 2026 Genomics Project

## Overview
This project focuses on variant calling in 5 (10) family trios to perform 
a rare disease diagnosis using simulated trio-based exome sequencing data. 
The goal is to reproduce a realistic diagnostic genomics workflow, from raw 
data processing to candidate variant identification and interpretation.

### Inheritance Modes
- trio_1, trio_4, trio_5: Autosomal Recessive (AR)
- trio_2: Autosomal Dominant (inherited; affected parent indicated)
- trio_3: Autosomal Dominant (de novo)

---

## Workflow

### 1. Quality Control (FastQC)
```bash
fastqc *.fq.gz -o ~/finals/fasta_results
```

### 2. Alignment (Bowtie2 + Samtools)
A script was run for each trio. Example for trio_1:
```bash
#!/bin/bash

C="HG00418"
F="HG00419"
M="HG00420"
TRIO="trio_1"

OUT="${TRIO}_results_new"
mkdir -p "$OUT"

# Child
bowtie2 -1 "${TRIO}/${C}.targets_R1.fq.gz" -2 "${TRIO}/${C}.targets_R2.fq.gz" \
  -x chr20 --rg-id "child" --rg "SM:child" |
samtools view -Sb - | samtools sort -o "${OUT}/child.bam"

# Father
bowtie2 -1 "${TRIO}/${F}.targets_R1.fq.gz" -2 "${TRIO}/${F}.targets_R2.fq.gz" \
  -x chr20 --rg-id "father" --rg "SM:father" |
samtools view -Sb - | samtools sort -o "${OUT}/father.bam"

# Mother
bowtie2 -1 "${TRIO}/${M}.targets_R1.fq.gz" -2 "${TRIO}/${M}.targets_R2.fq.gz" \
  -x chr20 --rg-id "mother" --rg "SM:mother" |
samtools view -Sb - | samtools sort -o "${OUT}/mother.bam"
```

### 3. Index BAM files
```bash
samtools index *.bam
```

### 4. Quality Check (Qualimap)
```bash
#!/bin/bash

BED_FILE="$PWD/chr20_ILMN_Exome_2.0_Plus_Panel.hg38_padded.bed"

for i in trio_*_results/; do
    for member in child father mother; do
        bam_input="${i}${member}.bam"
        out_folder="${i}qualimap_${member}"
        if [ -f "$bam_input" ]; then
            rm -rf "$out_folder"
            qualimap bamqc \
                -bam "$bam_input" \
                --feature-file "$BED_FILE" \
                --outdir "$out_folder"
        fi
    done
done
```

### 5. MultiQC
```bash
# Per trio
multiqc . -n multiqc_*_report

# For FastQC results
multiqc . -n multi_fasta_all
```

### 6. Variant Calling (FreeBayes)
```bash
freebayes -f chr20.fa -m 20 -C 5 -Q 10 -q 10 --min-coverage 10 \
  child.bam father.bam mother.bam > trio1.vcf
```

### 7. VCF Filtering (bcftools)
```bash
# Compress and index all VCF files
for vcf in trio_*_results/trio*.vcf; do
    if [ -f "$vcf" ]; then
        bgzip -f "$vcf"
        bcftools index "${vcf}.gz"
    fi
done

# Autosomal Recessive (trio 1, 4, 5)
bcftools view -R chr20_ILMN_Exome_2.0_Plus_Panel.hg38_padded.bed trio1.vcf.gz |
bcftools view -S samples.txt |
bcftools view -i 'GT[0]="0/1" && GT[1]="0/1" && GT[2]="1/1"' |
bcftools filter -i 'QUAL>20' -Ov -o trio1.cand.vcf

# Autosomal Dominant - inherited father (trio 2)
bcftools view -R chr20_ILMN_Exome_2.0_Plus_Panel.hg38_padded.bed trio2.vcf.gz |
bcftools view -S samples.txt |
bcftools view -i 'GT[0]="0/0" && GT[1]="0/1" && GT[2]="0/1"' |
bcftools filter -i 'QUAL>20' -Ov -o trio2.cand.vcf

# Autosomal Dominant - de novo (trio 3)
bcftools view -R chr20_ILMN_Exome_2.0_Plus_Panel.hg38_padded.bed trio3.vcf.gz |
bcftools view -S samples.txt |
bcftools view -i 'GT[0]="0/0" && GT[1]="0/0" && GT[2]="0/1"' |
bcftools filter -i 'QUAL>20' -Ov -o trio3.cand.vcf
```

### 8. Genome Coverage (bedtools)
```bash
#!/bin/bash

cases=("trio_1" "trio_2" "trio_3" "trio_4" "trio_5")
members=("child" "mother" "father")

for case in "${cases[@]}"; do
    input_dir="${case}_results"
    output_dir="coverage_${case}"
    if [ -d "$input_dir" ]; then
        mkdir -p "$output_dir"
        for member in "${members[@]}"; do
            bam_file="${input_dir}/${member}.bam"
            if [ -f "$bam_file" ]; then
                bedtools genomecov -ibam "$bam_file" \
                  -bg -trackline \
                  -trackopts "name=\"${case}_${member}\"" \
                  -max 100 > "${output_dir}/${member}_${case}_Cov.bg"
            fi
        done
    fi
done
```

---

## Tools Used
- FastQC
- Bowtie2
- Samtools
- Qualimap
- MultiQC
- FreeBayes
- bcftools / bgzip
- bedtools

