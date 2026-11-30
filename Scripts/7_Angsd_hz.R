library(tidyr)
library(dplyr)
library(ggplot2)

dir = "/home/USER/Documents/Y320/Demo_Large_Predators/angsd/cheetah/"

fl <- list.files(dir)[5]
df <- read.table(paste0(dir,fl))

#ref = "/home/USER/Documents/Y320/Demo_Large_Predators/Data/ref/lion/lion_chrom_name_all.txt"
ref = "/home/USER/Documents/Y320/Demo_Large_Predators/Data/ref/cheetah/cheetah_Hic_chrom_name.txt"
chr <- read.table(ref, stringsAsFactors=F)

x <- vector()
for (i in 1:19) x <- c(x, sapply(chr$V2, rep, 10)[,i])
x

df$chr <- x

hz <- df %>% group_by(chr) %>% summarise(Hz=mean(V2/(V1+V2+V3)), Hz.sd=sd(V2/(V1+V2+V3)))



hz$sample <- gsub("\\..*$", "", fl)
hz$ref <- "aciJub1"
hz_all <- rbind(hz_all, hz)

nrow(hz_all)

library(ggsignif)

#saveRDS(hz_all, "/home/USER/Documents/Y320/Demo_Large_Predators/Inbreeding/angsd_hz_merge.rds")
hz_all <- readRDS("/home/USER/Documents/Y320/Demo_Large_Predators/Inbreeding/angsd_hz_merge.rds")
hz_all$sample <- factor(hz_all$sample, levels=levels(hz_all$sample)[c(4:8,11,1:3,9,10)])
pal <- RColorBrewer::brewer.pal(n = 11, name = 'RdYlBu')[c(1:6,9:11,8,7)]
brown <- RColorBrewer::brewer.pal(n = 11, name = 'RdYlBu')[5:6]
pal[5:6] <- brown

hz_all %>% ggplot(aes(x=chr, y=Hz*100, group=sample, col=sample, shape=ref)) + geom_point() + geom_line() + 
  facet_wrap(~ref, ncol=1, scale="free_y") + 
theme_minimal() + scale_colour_manual(values=pal) + guides(shape="none") + ylab("% heterozygosity") 


ggsave("/home/USER/Documents/Y320/Demo_Large_Predators/Figures/Angsd_hz_chr_v1.png", height=7)

p1 <- hz_all %>% filter(chr != "X") %>% 
  ggplot(aes(x=sample, y=Hz/1e-4, group=sample, fill=sample, shape=ref), ) + 
  geom_boxplot(outlier.color="white") + facet_grid(~ref, scales="free_x") + 
  scale_fill_manual(values=rev(inferno(15)[4:15])) + theme_classic() + guides(shape="none") + xlab("") + guides(shape="none")

p1 + point_plot + geom_point(data=hz_all[which(hz_all$chr == "X"),], size=5, 
                             aes(x=sample, colour=sample, y=Hz/1e-4, group=sample), shape=4) +  
  theme(axis.text.x = element_text(angle = 45, hjust=1), legend.position = "none",
        strip.text=element_text(size=12),
        axis.text.y = element_text(color="white")) + 
  scale_colour_manual(values=rev(inferno(15)[4:15])) +
  ylab(parse(text="heterozygosity~(10^-4)")) + xlab("Samples")

ggsave("/home/USER/Documents/Y320/Demo_Large_Predators/Figures/Angsd_hz_boxplot_v1.png", width=10, height=5)

hz_all %>% filter(grepl("Panleo",sample)) %>% ggplot(aes(x=sample, y=Hz*100, group=sample, fill=sample, shape=ref)) + geom_boxplot() + facet_grid(~ref, scales="free_x")

###
hz_all$sp <- hz_all$sample
levels(hz_all$sp) <- c(rep("Cheetah",6),rep("Asiatic lion",5))

###
hz_all %>% group_by(sp, ref) %>% filter(!grepl("Panleo",sample)) %>% summarise(mean_Hz=mean(Hz), mean_Hz_sd=mean(Hz.sd), sd=sd(Hz), n=n_distinct(sample))

#Test for the differences
smpl <- unique(hz_all$sample)
res.df <- data.frame(sample=smpl, pvalue_all=NA, pvalue_auto=NA)
mean.df <- data.frame()

i = 6
for (i in 1:length(smpl)){
hz_smpl <- hz_all[which(hz_all$sample %in% smpl[i] & hz_all$chr != "X"),]
mean.df <- rbind(mean.df, cbind(sample=smpl[i], aggregate(Hz ~ ref, data = hz_smpl, mean)))

res <- try(wilcox.test(Hz ~ ref , data= hz_smpl))
# Ho aciJub1 > Felcat9
if (class(res)  == "try-error") next
res.df[i,"pvalue_all"] <- res$p.value

res <- wilcox.test(Hz ~ ref , data= subset(hz_smpl, chr != "X"))
# Ho aciJub1 > Felcat9
res.df[i,"pvalue_auto"] <- res$p.value

}
res.df
mean.df

cheetah <- mean.df[1:9,]
lion <- mean.df[10:19,]

lion %>% filter() %>% group_by(ref, sample) %>% summarise(mean=mean(Hz), sd=sd(Hz))

x <- hz_all %>% filter(chr != "X" & sample == "Rico" & ref == "aciJub1")
w <- hz_all %>% filter(chr != "X" & sample == "Chewbaaka" & ref == "aciJub1")

mtp <- hz_all %>% filter(chr != "X" & sample %in% c("Ajabu","Aywa","Azrael","Bappe") & ref == "aciJub1")
mean(mtp$Hz)
wilcox.test(x$Hz, w$Hz, "greater")

hz_all$sp <- hz_all$sample
levels(hz_all$sp) <- c(rep("Lion",3), rep("Cheetah",5), "Lion","Lion","Cheetah")
hz_all$ref2 <- hz_all$ref
hz_all$ref2 <- as.factor(hz_all$ref2)
levels(hz_all$ref2) <- c("cons","dom","cons")


hz_all %>% group_by(sp, ref2) %>% summarise(mean(Hz))

x <- hz_all %>% filter(sp == "Lion")
summary(aov(x$Hz ~ x$ref2))

y <- hz_all %>% filter(sp == "Cheetah")
wilcox.test(y$Hz ~ y$ref2, paired=T)
summary(aov(y$Hz ~ y$ref2))
