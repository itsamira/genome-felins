var_df <- readRDS("/home/USER/Documents/Y320/Demo_Large_Predators/sw_1kb_cheetah_18020_bcf.Rds")

unique(var_df$chrom)
unique(var_df$chrom.x)

# if cheetah = ref genome
chrm.sort <- "Data/ref/cheetah/cheetah_Hic_chrom_name.txt"
yy <- read.table(chrm.sort)
levels(var_df$chrom) <- yy[,2]
var_df$chrom <- factor(var_df$chrom, levels=sort(levels(var_df$chrom)))
var_df$chrom.x <- as.integer(var_df$chrom)

library(ggplot2)


p <- ggplot(var_df) +
  geom_rect(aes(
    xmin= chrom.x-0.3,
    xmax= chrom.x+0.3,
    ymin = mb_from,
    ymax = mb_to,
  ), 
  fill = "transparent",
  colour = "grey"
  ) +
  geom_rect(aes(
    xmin= chrom.x-0.3,
    xmax= chrom.x+0.3,
    ymin = mb_from,
    ymax = mb_to,
    fill = var), 
    ) + 
    scale_fill_distiller(palette = "Spectral", na.value="white") + 
    scale_x_continuous(breaks=var_df$chrom.x, labels=var_df$chrom) + theme_minimal()



ggsave("14114_cat_bcf_sw.png", plot = p, width=20)


