# Load library
library(ape)
library(pegas)
# Data structure
lion_ref <- "Data/ref/lion/PanLeo_01.fna"
lion_chrom <- "Data/ref/lion/lion_chrom_name.txt"
# lion (Brooke):  X to 19 (CM018459:CM018477)
# cat (Cinnamon) scaffolds with length > 2e07 ? = 19 sequences but missing B2, C2, C3, D
cat_ref <- "Data/ref/cat/GCA_000181335.4_Felis_catus_9.0_genomic.fna"
ref <- read.fastq(cat_ref)
# subset to reads mapped to placed scaffolds 
ref.sub <- ref[-grep("chrUn", names(ref))]
write.FASTA(ref.sub, file="Data/ref/cat/cat_19.fna.gz")
ref <- ape::read.FASTA("Data/ref/cat/cat_19.fna.gz")
sort(lengths(ref))


# \section{Apply filtering}
sam_path <- paste0(getwd(),"/Data/samples/Lions")
sampl <- list.files(sam_path)

chromname_lion <- "Data/ref/lion/lion_chrom_name.txt"
chromname_cat <- "Data/ref/cat/cat_chrom_name.txt"

for (i in c(1,3,14,16)){
vcf_path <- paste0(sam_path, "/", sampl[i])
vcf_out <- paste0(sam_path, "/filtered/filtered_chr_indel_",gsub(".vcf.gz","",sampl[i]))


filter <- file("filter1.sh", "w")
com <- c(paste0("token=$(cut -f1 ",chromname_cat,")"), "\n", 
    paste("chrn=$(echo \"$token\" | sed 's/[^ ]* */--chr &/g')"), "\n", 
    paste("vcftools --gzvcf",vcf_path, "--out", vcf_out, "$chrn --remove-indels --recode --recode-INFO-all"), "\n", 
    paste0("bgzip ", vcf_out,".recode.vcf"), "\n", 
    paste0("tabix ",  vcf_out,".recode.vcf.gz"))

writeLines(com, filter)
close(filter)
# filter to these chromosomes and remove indels using vcftools
system("bash filter1.sh")

#change chrom name
system(paste0("bcftools annotate --rename-chrs ", chromname_cat, " ", vcf_out, ".recode.vcf.gz | bgzip >", vcf_out, ".rename.vcf.gz"))

}




i = 1
sampl <- list.files(paste0(sam_path,"/filtered"))
sampl.1 <- sampl[grep("rename.*.gz", sampl)]
vcf_out <- paste0(sam_path, "/filtered/",sampl.1[[3]])

# Quick visualisation #very slow#
# library(vcfR)
# vcf <- read.vcfR(vcf_out)
# chrom <- create.chromR(vcf=vcf)



# Scan VCF file
library(pegas)
info <- VCFloci(vcf_out)
headr <- VCFheader(vcf_out)
# Filtering of VCF file considering all samples

### Filtering follows http://www.ddocent.com/filtering/ for RADseq, https://onlinelibrary-wiley-com.ezpum.biu-montpellier.fr/doi/full/10.1111/mec.14792 & Nadachowska-Brzyska et al. 2016 to remove false heterozygote site
# Filter 1 : remove positions of the variants that are not SNPs
# Type of NPs
# TYPE <- pegas::getINFO(info, what = "TYPE") 
# what is snp,snp,snp ?
# subset(info, TYPE == "snp","snp","snp")

pl <- getINFO(info, what = "PL")

# get the positions of strict SNPs
snp <- is.snp(info)
# Get Snps only
filter1 <- seq_len(nrow(info))[snp]

# Filter 2 : remove DP < mean(DP)*1/3 per site read depth 
DP <- pegas::getINFO(info, what = "DP") # Get read depth at the locus
filter2 <- which(DP > mean(DP)*1/3)

# Filter 3: Removal of high depth variants: 
# "The cutoff proposed by Heng was to calculate the average depth of called variants and set the cutoff as the average depth plus a multiplier of 3 or 4 times the square root of average depth -  http://arxiv.org/abs/1404.0929" (Loci that have high mean depth are indicative of either paralogs or multicopy loci.)
depthcutoff <- mean(DP) + sqrt(mean(DP))*3
filter3 <- which(DP < depthcutoff)

# Filter 4 : remove any locus that has quality score below 1/4 of its read depth and lower than mean QUAL
QUAL <- info$QUAL
mQUAL <- mean(QUAL[QUAL > 0], na.rm=TRUE)
filter4 <- which(QUAL/DP > 1/4 & QUAL < mQUAL)

# Only in bcf
# //TO DO\\ Filter 5: excluding sites at which the root-mean-square mapping quality (MQ) of reads covering the site was below 25 (Nadachowska-Brzyska et al. 2016).
MQ <- pegas::getINFO(info, what = "MQ")
filter5 <- which(sqrt(MQ^2) > 25)

# Only in freebayes
# Filter 5 : "Allele balance (AB) compares the number of reads for the reference allele to the number of reads for the alternate allele across heterozygotes". Allele balance should be close to 0.5 when heterozygous,  close to zero when homozygous. Allele  balance  filter  (AB):  filtering  sites  where  the  fraction  of  non-reference reads is too low
AB <- pegas::getINFO(info, what = "AB")
# plot AB
filter5 <- which(AB < 0.1 | AB > 0.25 & AB < 0.75)

# Filter 6: Ratio of genotype mapping qualities between reference and alternate alleles: Reads supporting either allele in a heterozygote should have similar mapping quality values
MQM <- pegas::getINFO(info, what = "MQM") #Mean mapping quality of observed alternate alleles
MQMR <- pegas::getINFO(info, what = "MQMR") #Mean mapping quality of observed reference alleles
filter6 <- which(MQM/MQMR > 0.9 & MQM/MQMR < 1.05 | MQMR == 0)

### 
perc <- function(filter, info){
    fil <- (1-length(filter)/nrow(info))*100
    round(fil,2)
}

keep <- Reduce(intersect, list(filter1, filter2, filter3, filter4, filter5, filter6))
# # 
filter.2 <- file(paste(sampl.1[i],"_filter_pegas.log"))
cat(perc(filter1, info), "% are non SNPs \n")
cat(perc(filter2, info), "% have low read depth \n")
cat(perc(filter3, info), "% high depth variants \n")
cat(perc(filter4, info), "% reads have quality score below 1/4 of its read depth \n")
cat(perc(filter5, info), "% sites with low fraction of non-reference reads \n")
cat(perc(filter6, info), "% reads supporting either allele in a heterozygote do not have similar mapping quality values \n")
cat(round((length(keep) / nrow(info))*100,2), "% will be retained from original data \n")

    X <- pegas::read.vcf(fl, which.loci = keep)
    CHROM <- as.character(info$CHROM[keep])
    POS <- info$POS[keep]
    names(X) <- CHROM

    
    saveQ <- readline("Would you like to save the filtered vcf ? (Y/N)")
    if (regexpr(saveQ, 'y', ignore.case = TRUE) == 1){
        fl2 <- gsub(".vcf.gz","_pegas.vcf.gz", fl)
        cat("New vcf will be saved as" ,fl2, " \n")
    
        
    start1 <- Sys.time()
    write.vcf(X, file=fl2, CHROM = CHROM, POS = POS)
    end1 <- Sys.time()
    end1 - start1
    }
    
# Check QUAL columns
info <- VCFloci(fl2)
info[info$POS %in% c(407,527,1713,1916),c(1:5)]
isec.txt <- info[keep, c(1:2)]
write.table(isec.txt, "keep.txt", sep="\t", row.names=FALSE, col.names=FALSE, quote=F, append=F)
isec.file <- paste0(getwd(),"/keep.txt")
system(paste0("vcftools --gzvcf ", fl, " --positions keep.txt --recode --recode-INFO-all --stdout | bgzip -c > ",fl2))


test.info <- VCFloci(paste0(fl2,".vcf.gz"))
test.info[test.info$POS %in% c(407,527,1713,1916),]
test.headr <- VCFheader(paste0(fl2,".vcf.gz"))
fl2
