# perform linkag pruning
VCF="/media/$USER/Transcend_AA/Lion/lion_lion/vcf/bcftools_call/Lion_lion_6_bcf_filter_auto.vcf.gz"

# command
plink --vcf $VCF --double-id --allow-extra-chr \
--set-missing-var-ids @:# \
--indep-pairwise 50 10 0.8 --out Lion_lion_bcf

# prune and create pca
plink --vcf $VCF --double-id --allow-extra-chr --set-missing-var-ids @:# \
--extract Lion_lion_bcf.prune.in \
--make-bed --pca --out Lion_lion_bcf


## IN R ##
# load tidyverse package
library(tidyverse)

# read in data
pca <- read_table2("./Lion_lion_bcf.eigenvec", col_names = FALSE)
eigenval <- scan("./Lion_lion_bcf.eigenval")
pve <- data.frame(PC = 1:6, pve = eigenval/sum(eigenval)*100)


# remove nuisance column
pca <- pca[,-1]
# set names
names(pca)[1] <- "ind"
names(pca)[2:ncol(pca)] <- paste0("PC", 1:(ncol(pca)-1))


b <- ggplot(pca, aes(PC1, PC2, col = ind)) + geom_point(size = 3)
b <- b + coord_equal() + theme_light()

png("PCA_lion_lion_bcf.png")
b + xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) + ylab(paste0("PC2 (", signif(pve$pve[2], 3), "%)"))
dev.off()
