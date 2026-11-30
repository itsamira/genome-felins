#!/bin/bash
# compress vcf using bgzip (and not using gzip)

fb_vcf="Data/samples/Atul_lion_fb.vcf.gz"
bcf_vcf="Data/samples/Lion_lion_bcf.vcf.gz"
name="Lion_lion"
mkdir Results/Lion/Atul_lion/
mkdir Results/Lion/Atul_lion/plots
mkdir Results/Lion/Atul_lion/plots/fb
mkdir Results/Lion/Atul_lion/plots/bcf
path="Results/Lion/Lion_lion"


bgzip $fb_vcf && bgzip $bcf_vcf

# index the gz files individually
bcftools index $fb_vcf -f && bcftools index $bcf_vcf -f
# see stats for one vcf file
bcftools stats $fb_vcf -s - > "$path/$name"_fb.vchk && bcftools stats $bcf_vcf -s - > "$path/$name"_bcf.vchk
# plot the results
plot-vcfstats $path/"$name"_fb.vchk -s -p $path/plots/fb && plot-vcfstats $path/"$name"_bcf.vchk -s -p $path/plots/bcf

# compare the two vcf files
bcftools stats $fb_vcf.gz $bcf_vcf.gz -s - > $path/$name_compare.vchk



 $path/$name_compare.vchk -p -s $path/plots/compare/


## Apply filtering
# subset to chromosomes X to 19 (CM018459:CM018477-Brooke)
token=$(cut -f1 Results/chrom_name.txt)
chrn=$(echo "$token" | sed 's/[^ ]* */--chr &/g')

# filter to these chromosomes
vcftools --gzvcf $fb_vcf.gz --out $path/fb_chr_indel_filtered $chrn --remove-indels --recode --recode-INFO-all
bgzip $path/fb_chr_indel_filtered
# After filtering, kept 2797835 out of a possible 4482188 Sites (62%)
vcftools --gzvcf $bcf_vcf.gz --out $path/bcf_chr_indel_filtered $chrn --remove-indels --recode --recode-INFO-all
# After filtering, kept 2895274 out of a possible 5183841 Sites (56%)

# http://www.ddocent.com/filtering/
#"Keep variants that have been successfully genotyped in 50% of individuals (--max-missing), a minimum quality score of 30 (minQ), [and a minor allele count of 3 (mac).-adding this would remove all data]"
vcftools --gzvcf $fb_vcf.gz --max-missing 0.5 --minQ 30 --recode --recode-INFO-all --out $path/fb_filtered_1

vcftools --gzvcf $bcf_vcf.gz --max-missing 0.5 --minQ 30 --recode --recode-INFO-all --out $path/bcf_filtered_1


#Apply a minimum depth for a genotype call and a minimum mean depth (10 reads)
vcftools --vcf $path/fb_filtered_1.recode.vcf --minDP 10 --recode --recode-INFO-all --out $path/fb_filtered_2
vcftools --vcf $path/bcf_filtered_1.recode.vcf --minDP 10 --recode --recode-INFO-all --out $path/bcf_filtered_2

# evaluate the potential errors.
curl -L -O https://github.com/jpuritz/dDocent/raw/master/scripts/ErrorCount.sh
chmod +x ErrorCount.sh 
./ErrorCount.sh $path/fb_filtered.recode.vcf 
# less than 0.2%
./ErrorCount.sh $path/bcf_filtered_2.recode.vcf

# http://samtools.github.io/bcftools/howtos/roh-calling.html
# Detecting runs of homozygosity (RoH)
bgzip -c $path/fb_filtered_2.recode.vcf > $path/fb_filtered_2.recode.vcf.gz
tabix -fp vcf $path/fb_filtered_2.recode.vcf.gz
bcftools roh -G30 $path/fb_filtered_2.recode.vcf.gz -s L14114,L14116  > $path/fb_roh.txt

# Check number of sites processed

bgzip $path/fb_filtered_2.recode.vcf
tabix -fp vcf $path/fb_filtered_2.recode.vcf.gz
# Create chromosome map
bcftools view -H $path/fb_filtered_2.recode.vcf.gz | cut -f 1 | uniq | awk '{print $0"\t"$0}' > $path/chrom-map.txt
# Convert to PLINK format
vcftools --gzvcf $path/fb_filtered_2.recode.vcf.gz --plink --chrom-map $path/chrom-map.txt --out $path/fb_filtered_2
# Convert tabs in to spaces (for detectRuns)
sed 's/\t/ /g' $path/fb_filtered_2.ped > $path/fb_filtered_2_tabs.ped

