# 1
VCFFULL="Data/samples/Lions/Lion_cat_bcf"
VCFFULL="/media/$USER/Transcend_AA/Lion/lion_lion/vcf/bcftools_call/14114_variants"
# 2
VCFSUB=$VCFFULL"_bcf_chrom"
# 3
VCFOUT="Data/samples/Lions/lion/"${VCFSUB##*/}
# 4
chrom_fl="Data/ref/lion/lion_chrom_name.txt"

## Filtering 
# # Keep sites located at the 19 chromosome only, and remove indels
token=$(cut -f1 $chrom_fl)
chrn=$(echo "$token" | sed 's/[^ ]* */--chr &/g')
vcftools --gzvcf $VCFFULL.vcf.gz $chrn --minQ 30 --remove-indels --recode --recode-INFO-all --stdout | bgzip -c > $VCFOUT.vcf.gz



# loop ##########
for VCF in /media/$USER/Transcend_AA/mbb_workflow/cheetah/variant_calling/bcftools_call/*_variants.vcf.gz; do

VCFFULL=${VCF%.vcf.gz*}
VCFSUB=$VCFFULL"_chrom"
vcftools_OUT="vcftools/"${VCFSUB##*/}

sh vcftools/vcftools-stats.sh $VCFFULL $VCFSUB $vcftools_OUT $chrom_fl
done

##############################################################
### Reports a p-value for each site from A HW equilibrium test. 
vcftools --gzvcf $VCFSUB.vcf.gz --hardy --out $vcftools_OUT

### Merge tables, keep the same header
awk 'FNR==1 && NR!=1{next;}{print}' vcftools/*.imiss >vcftools/miss_ind.csv


### Modify file name
# https://stackoverflow.com/q/6911301
for file in SRR* ; do echo mv "$file" "${file/_Chewbaaka.mapped.dedup.sorted}"; done
/

## change RG in header of merged bam
samtools view -H Atul100x2.mapped.dedup.sorted.bam | sed "s/SM:[^\t]*/SM:NewSM/g" | samtools reheader - Atul100x2.mapped.dedup.sorted.bam > Atul100x2.RG.mapped.dedup.sorted.bam

### Command to separate pooled vcfs to individual vcf
for file in *.vcf*; do
  for sample in `bcftools query -l $file`; do
    bcftools view -c1 -Oz -s $sample -o ${file/.vcf*/.$sample.vcf.gz} $file
  done
done


### Count number of SNPs per chromosome in vcf file
gzip -d $VCFOUT.vcf.gz
grep -v "^#" $VCFOUT.vcf | cut -f 1 | sort | uniq -c

### Get coverage and mean depth per chromosome
samtools coverage $input > C18020.cheetah_samcov.txt

### Get depth average 
meanDP=$(samtools depth SAMN09809203.mapped.dedup.sorted.bam |  awk '{sum+=$3} END { print "Average = ",sum/NR}')

### Subset reference genome for blastn
grep -w -A 10000 -f cheetah_Hic_chrom_name.txt aciJub1_HiC.fasta --no-group-separator > aciJub1_HiC_19chr.fasta

### Get chr length in each vcf files
for vcf in *.vcf.gz; do  bcftools view -c1 -H $vcf | awk '$2 > a[$1] { a[$1] = $2 } END {for( k in a) print k "\t" a[k]}' > ${vcf##*/}_POSend.txt; done

for vcf in *POSend.txt; do
sample=${vcf%%_*}
sed -i "s/$/\t$sample/" $vcf
cat $vcf >> lion_cat_fb_POSend.txt;
done



