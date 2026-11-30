#!/bin/bash
chrom="Data/ref/cat/cat_chrom_name.txt"
token=$(cut -f1 "$chrom")
chrn=$(echo "$token" | sed 's/[^ ]* */--chr &/g')

## Only select sites located on chrom (col chr)
## Remove indels
## 

vcftools --gzvcf /home/USER/Documents/Y320/Demo_Large_Predators/Data/samples/Lions/Lion_cat_fb.vcf.gz --out /home/USER/Documents/Y320/Demo_Large_Predators/Data/samples/Lions/filtered/filtered_chr_indel_Lion_cat_fb $chrn --remove-indels --recode --recode-INFO-all




bgzip /home/USER/Documents/Y320/Demo_Large_Predators/Data/samples/Lions/filtered/filtered_chr_indel_Lion_cat_fb.recode.vcf

tabix /home/USER/Documents/Y320/Demo_Large_Predators/Data/samples/Lions/filtered/filtered_chr_indel_Lion_cat_fb.recode.vcf.gz
