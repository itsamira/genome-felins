library(pegas)
vcf.ln <- "Data/samples/Cheetahs/lynx/cheetah_lynx_bcf_chrom.C18021_subset.vcf.gz"
vcf.ch <- "Data/samples/Cheetahs/cheetah/C18021_bcf_snp_chr_subset.vcf.gz"
vcf.cat <- "Data/samples/Cheetahs/cat/C18021_bcf_snp_chr_subset.vcf.gz"

info.vcf <- VCFloci(vcf.ln)
snp <- is.snp(info.vcf)
sum(snp)/length(snp)

### Get Depth coverage per chromosome
chrs <- unique(info.vcf$CHROM)

library(parallel)
x <- do.call(rbind, mclapply(chrs, function(x)
{
    info.sub <- subset(info.vcf, info.vcf$CHROM %in% x)
    DP <- getINFO(info.sub, what="DP")
    temp <- data.frame(DP=as.numeric(DP), chr=x, pos=info.sub$POS)
}))

ch_lynx <- ggplot(x[which(x$DP > 10 & x$DP < 300),], aes(DP/4, color=chr)) + geom_density() + geom_vline(aes(xintercept=26.2), linetype="dashed") + geom_vline(aes(xintercept=mean(x$DP/4)))


info.vcf <- VCFloci(vcf.ch)
snp <- is.snp(info.vcf)
sum(snp)/length(snp)

### Get Depth coverage per chromosome
chrs <- unique(info.vcf$CHROM)

y <- do.call(rbind, mclapply(chrs, function(x)
{
    info.sub <- subset(info.vcf, info.vcf$CHROM %in% x)
    DP <- getINFO(info.sub, what="DP")
    temp <- data.frame(DP=as.numeric(DP), chr=x, pos=info.sub$POS)
}))


plot(density(y$DP))

ch_ch <- ggplot(y[which(y$DP > 10 & y$DP < 100),], aes(DP, color=chr)) + geom_density() + geom_vline(aes(xintercept=34.4), linetype="dashed") + geom_vline(aes(xintercept=mean(y$DP)))

###
info.vcf <- VCFloci(vcf.cat)
snp <- is.snp(info.vcf)
sum(snp)/length(snp)

### Get Depth coverage per chromosome
chrs <- unique(info.vcf$CHROM)

z <- do.call(rbind, mclapply(chrs, function(x)
{
    info.sub <- subset(info.vcf, info.vcf$CHROM %in% x)
    DP <- getINFO(info.sub, what="DP")
    temp <- data.frame(DP=as.numeric(DP), chr=x, pos=info.sub$POS)
}))

plot(density(z$DP))

ch_cat <- ggplot(z[which(z$DP > 10 & z$DP < 100),], aes(DP, color=chr)) + geom_density() + geom_vline(aes(xintercept=35.3), linetype="dashed") + geom_vline(aes(xintercept=mean(z$DP)))

ch_cat
ch_ch
ch_lynx 
#(male lynx), possibly why DP chr X is very low
