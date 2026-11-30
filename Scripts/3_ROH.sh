# Estimate runs of homozygosity in single samples 
# Using pooled vcfs
vcf="/media/$USER/Transcend_AA/Lion/lion_lion/vcf/bcftools_call/Lion_lion_bcf_filter_auto.vcf.gz"
vcfout="Inbreeding/Lion_ref/${vcf##*/}"

vcfmerge="/media/$USER/Transcend_AA/Lion/lion_lion/vcf/bcftools_call/filtered/lion_lion_all_bcf_chr_DP_GQ.vcf.gz"
vcf="/media/$USER/Transcend_AA/Lion/lion_lion/vcf/bcftools_call/filtered/Lion_mtp_bcf_chr_DP_GQ.vcf.gz"
vcf_atul="/media/$USER/Transcend_AA/Lion/lion_lion/vcf/bcftools_call/filtered/Atul_bcf_chr_DP_GQ.vcf.gz"


# Using plink
# see guidelines: https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-020-6463-x
# scanning window threshold (t) = 0.05
# minimum number of SNPs that constituted a ROH (l) = minimum ROH length = 500kb
for vcf in /media/$USER/Transcend_AA/Cheetah/cheetah_cat/freebayes/filtered/*.vcf.gz; do
vcfout="Inbreeding/Cat_ref/plink/${vcf##*/}"
plink --vcf $vcf --vcf-min-qual 30 --aec --homozyg \
--homozyg-window-threshold 0.01 \
--homozyg-kb 500 \
--threads 4
--out ${vcfout%.vcf.gz*}_500kb_0.01t

/media/$USER/Transcend_AA/Cheetah/cheetah_cat/freebayes/filtered/C18020_output_fb_chr_DP_GQ.vcf.gz

for vcf in /media/$USER/Transcend_AA/Cheetah/cheetah_cheetah/freebayes/filtered/*.vcf.gz; do
vcfbcf="Inbreeding/Cheetah_ref/fbroh/${vcf##*/}"
bcftools roh  -G30 --AF-dflt 0.4 --rec-rate 1.9e-6 $vcf --output ${vcfbcf/.vcf*}.roh --threads 16
grep ^RG ${vcfbcf/.vcf*}.roh > ${vcfbcf/.vcf*}_roh_rg.txt
rm ${vcfbcf/.vcf*}.roh 
done
