library(pegas)

vcf <- "Data/samples/cheetah_puma_fil.vcf.gz"

info <- VCFloci(vcf)

chr <- paste0("HiC_scaffold_", c(1:9,11:19))
s <- which(info$CHROM %in% chr)

vcf.1 <- read.vcf(vcf, which.loci=s)

xx <- apply(vcf.1, 2, function(y) any(y == "./."))

vcf.2 <- vcf.1[,!xx]

saveRDS(vcf.2, "Data/samples/cheetah_puma_fil_HiC_scaffold_auto.rds")