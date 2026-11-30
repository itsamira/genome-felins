### Using single VCFS
# input
# Filtering based on chromosomes
sp="lion"

for VCFDIR in *.vcf.gz; do
# output
VCFDIR="/media/USER/Transcend_AA/Puma/puma_cheetah/bcftools_call/SAMN14930875_variants.vcf.gz"
VCFNAME=${VCFDIR##*/}

# calculate maxDP = meanDP*(4 sqrt(meanDP))
outdepth=$(vcftools --gzvcf $VCFDIR --depth --stdout)
meanDP=$(echo $outdepth | awk '{print $6}')
maxDP=$(echo "$meanDP+4*sqrt("$meanDP")" | bc)

# command
chrom_fl="/home/USER/Documents/Y320/Demo_Large_Predators/Data/ref/cheetah/cheetah_Hic_chrom_name.txt"
token=$(cut -f1 -d ' ' $chrom_fl)
chrn=$(echo "$token" | sed 's/[^ ]* */--chr &/g')
VCFOUT="filtered/"${VCFNAME%.vcf.gz*}"_fb_chr_DP_GQ"

vcftools --gzvcf $VCFDIR $chrn --remove-indels --minDP 10 --maxDP $maxDP --minQ 30 --minGQ 30 --min-meanDP 10 --max-meanDP $maxDP --recode --stdout | bgzip -c > $VCFOUT.vcf.gz

done

# get stats

for VCF in *.vcf.gz; do
        bcftools stats $VCF -s - > $VCF.stats
        echo $(grep ^PSC $VCF.stats) >> vcf_stats.txt
done

# merge filtered vcfs for ROH analysis


#!done!


chrn=$(echo "$chr" | sed 's/[^ ]* */--chr &/g')