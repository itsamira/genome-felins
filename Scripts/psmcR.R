library(pegas)
library(psmcr)

args= commandArgs(TRUE)
input1 = args[1]

if (!file.exists(input1))
{
   cat('Cannot find', input1, 'exiting!\n')
   stop()
}

ref <- read.FASTA("Data/cat/Felis_catus_9.0_genomic_auto.fasta")
names(ref) <- gsub(" .*", "", names(ref))


# Subset to autosomes chromosome

par_c <- paste("--chr", names(ref))

tmp.vcf <- tempfile(tmpdir="Data/tmp", fileext = ".vcf.gz")

cmd <- paste("vcftools --gzvcf ", input1, paste0(par_c, collapse=" "), "--minQ 30 --remove-indels --recode --recode-INFO-all --stdout | bgzip -c >", tmp.vcf, sep=" ")

system(cmd)

x <- VCF2DNAbin(file=tmp.vcf, refgenome=ref)

x <- seqBinning(x, bin.size=100)

ts <- min(lengths(x))
ts <- signif(ts, 1)

out <- psmc(x, parapattern = "1+1+1+1+1+1", maxt = 15, niters = 30, trratio = 4, B = 100, trunksize = ts, decoding = FALSE, quiet = FALSE,
     raw.output = FALSE, mc.cores = 4)

saveRDS(out, paste0(input1,"1*6.rds"))


# default parameters and 100 bootstrap replicates
out.1 <- psmc(x, maxt = 15, niters = 30, trratio = 4, B = 100, trunksize = ts, decoding = FALSE, quiet = FALSE,
     raw.output = FALSE, mc.cores = 4)

saveRDS(out.1, paste0(input1,"dp.rds"))

rm(tmp.vcf)
