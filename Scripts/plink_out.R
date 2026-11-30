library(tidyverse)



ROHs_bin <- function(rg, format="plink"){


    if (format == "plink"){
        colnames(rg)[colnames(rg) == "KB"] <- "length_bp"
        rg$length_bp <- rg$length_bp*1e3
    }
    
    br <- c(500e3,1e6,2e6,10e10)
    rg$rg_cut <- cut(rg$length_bp, br)
    x <- table(rg$CHR, rg$rg_cut)
    x <- as.data.frame(x)
    colnames(x) <- c("CHR","rg_cut","freq")
    rownames(x) <- NULL
    z <- aggregate(length_bp ~ CHR + rg_cut, data = rg, FUN = sum)
    x <- merge(x, z)    
    x
}

dir = "Inbreeding/Lion_ref/bcfroh/"
yint <- y[FALSE,]

for (j in grep("roh_rg.txt$", list.files(dir))){
hom <- paste0(dir,list.files(dir)[[j]])
rg <- read.table(hom, header=FALSE)
# for bcfroh
rg <- rg[,-1]
colnames(rg) <- c("ID","CHR","start","end","length_bp","n","qual")

y <- ROHs_bin(rg, format="bcfroh")

y$ID <- gsub("^.*\\/|_bcf.*", "", hom) 

yint <- rbind(yint,y)

# saveRDS(yint, "Plink_summary_cheetah_ref_bcf.rds")
}


library(ggplot2)

pl <- ggplot(yint) + geom_boxplot(aes(x=rg_cut, y=length_bp)) + facet_wrap(~ID) + theme_bw()
pl

ggsave("Results/bcfroh_boxplot_lion_ref_bcf.png", pl)
