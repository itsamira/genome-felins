library(pegas)
setwd("Documents/Y320/Demo_Large_Predators/")

# external drive mount point (adjust path if needed)
MEDIA <- file.path("/media", Sys.getenv("USER"), "Transcend_AA")
vcf.ln <- file.path(MEDIA, "Cheetah/cheetah_cheetah/bcftools_call/filtered/C18021_variants_fb_chr_DP_GQ.vcf.gz")
info.vcf <- VCFloci(vcf.ln)
snp <- is.snp(info.vcf)
table(snp)

# POS with multiple alternate variant
nrow(info.vcf[!snp,])

# get chromosomes name
chrs <- unique(info.vcf$CHROM)


# density of variant sites along the chromosome #non-overlapping windows of 1 kbp
var_tab <- function(info.chr, chr, l=10000){ 
    var_chr <- sw(rep(1, nrow(info.chr)), width=l, step=l, POS=info.chr$POS, FUN=sum)

    var_tab <- as.matrix(var_chr)
    mb <- do.call("rbind", strsplit(gsub("\\[|\\]","",  rownames(var_tab)), ",", fixed = TRUE))
    colnames(mb) <- c("mb_from","mb_to")

    var_tab <- data.frame(
        var=var_tab, 
        mb_from=as.numeric(mb[,1]), 
        mb_to=as.numeric(mb[,2]))

    rownames(var_tab) <- NULL
    var_tab$chrom <- chr
    var_tab
}


var_chr <- list()
for (i in chrs){
    chr <- i
    info.chr <- subset(info.vcf, info.vcf$CHROM %in% chr)
    var_chr[[i]] <- var_tab(info.chr, chr, 10000)
}



var_df <- do.call(rbind, var_chr)
var_df$chrom <- as.factor(var_df$chrom)
var_df$chrom <- factor(var_df$chrom, levels = chrs)
var_df$chrom.x <- as.integer(var_df$chrom)
rownames(var_df) <- NULL


var_df$var[var_df$var == 0] <- NA

var_df



# calculate Homozygosity (having the same allele at the same locus on both members of a pair of homologous chromosomes)
library(doParallel)
cl <- detectCores()
registerDoParallel(cl-2)
library(pegas)
res <- data.frame(hz=factor(), Freq=integer(), CHR=character(), ID=factor())

filtered_dir <- file.path(MEDIA, "Cheetah/cheetah_cheetah/bcftools_call/filtered")
k <- grep(".vcf.gz$", list.files(filtered_dir))
vcf.list <- list.files(filtered_dir)[k]

for (vcf.ln in paste0(filtered_dir, "/", vcf.list)){
  info.vcf <- VCFloci(vcf.ln)
  chrs <- unique(info.vcf$CHROM)
  id <- gsub(".*/|_variants.*", "", vcf.ln)

  out <- foreach(i=chrs, .combine=rbind, .packages="pegas") %dopar% {
    
    s <- which(info.vcf$CHROM %in% i)
    vcf <- read.vcf(vcf.ln, which.loci=s)
    hz <- H(na.omit(vcf))
  # 0 = homo, 1 = hetero
    hz <- data.frame(table(hz))
    hz$CHR <- i
    hz$ID <- id
    hz
  # out <- rbind(hz, out)
  
  }

  res <- rbind(res, out)
  rm(out)
  saveRDS(res, "hz_var_cheetah_refgen_bcf.rds")

}
res

library(tidyverse)
sum_out <- res %>% group_by(ID, CHR) %>% mutate(sumL = sum(Freq)) %>% mutate(hz_perc=Freq/sumL)

sum_out %>% filter(hz==1) %>% ggplot(aes(x=CHR, y=hz_perc, col=ID, group=ID)) + geom_point() + geom_line()




saveRDS(var_df, "sw_10kb_cat_14114_bcf.Rds")
