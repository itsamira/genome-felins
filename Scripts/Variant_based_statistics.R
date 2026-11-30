# calculate Homozygosity (having the same allele at the same locus on both members of a pair of homologous chromosomes)
# works with single sample vcf only for now
args= commandArgs(TRUE)
vcf.ln = args[1]


library(doParallel)
cl <- detectCores()
registerDoParallel(cl)

library(pegas)
res <- data.frame(ID=factor(), CHR=character(), POS=numeric(), prop.hz=numeric())


info.vcf <- VCFloci(vcf.ln)
chrs <- unique(info.vcf$CHROM)
id <- gsub(".*/|_output*", "", vcf.ln)

  out <- foreach(i=chrs, .combine=rbind, .packages="pegas") %dopar% {
    # Calculate freq of homo.heterozygotes loci / chromosomes
    s <- which(info.vcf$CHROM %in% i)
    vcf <- read.vcf(vcf.ln, which.loci=s)
    names(vcf) <- info.vcf$POS[info.vcf$CHROM %in% i]
    # Remove cols with missing data = "./."
    vcfsub <- vcf
    vcf.na <- na.omit(vcfsub, na.alleles = ".")

    if (nrow(vcf.na) == 0) hz <- NA else hz <- data.frame(H(vcf.na[1,]))
  # 0 = homo (C/C), 1 = hetero (C/G)

    # hz.freq <- data.frame(table(hz))
    # hz.freq$CHR <- i
    # hz.freq$ID <- id


  # 1MB bins
  bins = 1000000
  x <- seq(range(rownames(hz))[1], range(rownames(hz))[2], bins)
  hz$int <- findInterval(rownames(hz), x, all.inside=T)
  hz.bins <- table(hz$int, hz$Hs)
  prop.Hz <- hz.bins[,2]/rowSums(hz.bins)
  hz.bins <- data.frame(ID=id, CHR=i, POS=x[as.numeric(names(prop.Hz))], prop.hz=prop.Hz)
  # out <- rbind(hz, out)
  hz.bins
  }

  res <- rbind(hz.bins, res)
  rm(out)
  saveRDS(res, "Variant_chr/RG_cat_fb.rds")

}