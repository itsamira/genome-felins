


cat <- "/home/USER/Documents/Y320/Demo_Large_Predators/psmcr/Results/Lion/"
psmcr <- grep("dp.rds", list.files(cat))
list.files(cat)[psmcr]

psmcr <- psmcr[3:6]# cheetah
psmcr <- psmcr[1:2]# lion

sp <- c(rep("Lion",4))
library(psmcr)
ref = "Panleo1"
spmu <- data.frame(sp=c("Lion","Cheetah"), mu=c(0.45e-8,9e-9))
# mutations per base pair per generation
# 0.45*10-8 = Lions : assuming a yearly mutation rate of 9 · 10-8 (12) and a generation time of 5 years (24)). - Manuel et al. 2020
# 0.5*10-8 = Lions : a generation time of 5 years (24)) and uses mutation rate from Cho et al. 0.5 × 10 −8 - Armstrong et al. 2020
# Cho uses neutral mutation rate: but the human germline mutation rate is approximately 0.5×10−9 per basepair per year.".
# 0.9*10-8 = Cheetahs : The generation time was set to 3 years and the mutation rate (per year??) to 0.3 × 10 −8 (Dobrynin et al.)
# human genome mutation rate is similarly estimated to be ~1.1×10−8 per site per generation
spmu <- data.frame(sp=c("Lion","Cheetah"), mu=c(1.1e-8,6.6e-9))
#  0.2 × 10−8 per base pair per year Kumar and Subramanian (2002)
# Lions = 1.1x10-8 = 2.2 × 10−9*5
# Cheetah = 6.6x10-9 = 2.2 × 10−9*3
psmc.df <- data.frame()

for (i in 1:length(psmcr)){
  input_file <- list.files(cat)[psmcr[i]]
  input <- readRDS(paste0(cat,input_file))
  sample <- paste(gsub("_.*", "", input_file))
  mu <- spmu[spmu$sp %in% sp,]$mu
  plot(input, main=sp[i], sub=sample, mu=mu, g=1)
}

.getBootstrap.psmc <- function(x, mutation.rate, g, scaled, bin.size)
{
  boot <- x$bootstrap
  THETA0 <- rep(boot$theta0, each = x$n)
  if (scaled) {
    Tk.boot <- boot$tk / (THETA0 * bin.size)
    Nk.boot <- THETA0 * boot$lk / bin.size
  } else {
    denom <- 4 * mutation.rate * g * bin.size
    N0.boot <- boot$theta0 / denom
    Tk.boot <- 2 * N0.boot * boot$tk
    Nk.boot <- N0.boot * boot$lk
  }
  list(Tk.boot = Tk.boot, Nk.boot = Nk.boot)
}


for (i in 1:length(psmcr)){
  input_file <- list.files(cat)[psmcr[i]]
  input <- readRDS(paste0(cat,input_file))
  sample <- paste(gsub("_.*", "", input_file))
  mu <- spmu[spmu$sp %in% sp,]$mu
  obj <- .getBootstrap.psmc(input, mutation.rate = mu, g=1, scaled=FALSE, bin.size=100)
  Tk.boot <- obj$Tk.boot
  Nk.boot <- obj$Nk.boot
  xy <- data.frame(.getXYplot.psmc(input, mutation.rate = mu, g=1, scaled = FALSE, bin.size = 100), boot=0)

  for (j in 1:100) xy <- rbind(xy, cbind(xx=Tk.boot[,j], yy=Nk.boot[,j], boot=j))
  
  xy$ID <- sample
  xy$sp <- sp[i]
  xy$ref <- ref
  
  psmc.df <- rbind(psmc.df, xy)
}


psmc.df$ID <- as.factor(psmc.df$ID)



library(tidyr)
library(dplyr)
library(ggplot2)
require(scales)

# Last Glaciation
# mid- Brunhes Transition (MIS13-MIS11) 524 - 424 kya - characterised by enhanced warmth during interglacial episodes after MIS 13
# Middle Paleolithic populations into Arabia during the ﬁnal humid phase of Marine Isotope Stage 5 -80-130 (https://hal.archives-ouvertes.fr/hal-01828529/document)
# LGM 23-19 kyr
# Population expansion in Africa 100 - 50 kyr
# Population expansion in Europe 23 kyr
# Toba explosion 71 kyr
# Hewitt (2000)

# From Manuel et al. 2020
# Table S3 
# Asia | Barbary 32157
# Asia | C Africa 36773
# Asia | RSA 62683
# Asia | S Africa 66956

## from Dobrynin
# geom_vline(xintercept=c(12000, 24000, 131000), color="darkgrey", alpha=0.6)
psmc.df <- readRDS("/home/USER/Documents/Y320/Demo_Large_Predators/psmcr/Lion_psmc_1.1e-08_v1.rds")
psmc.df$mut <- "1.1e-08"
psmc.df$ref <- as.factor(psmc.df$ref)

#psmc.df.2 <- readRDS("/home/USER/Documents/Y320/Demo_Large_Predators/psmcr/Lion_psmc_4.5e-09_v1.rds")
#psmc.df.2$mut <- "6.6e-09"
#psmc.df.1 <- rbind(psmc.df, psmc.df.2)
#psmc.df.2 <- psmc.df.1[which(psmc.df.1$xx > 5e3),]
#psmc.df.2$ref <- as.factor(psmc.df.2$ref)
#psmc.df.2$ref <- factor(psmc.df.2$ref, levels=rev(levels(psmc.df.2$ref)))



psmc.lion <- psmc.df


# Lion
pal <- RColorBrewer::brewer.pal(n = 11, name = 'RdYlBu')[c(9:11,8)]
levels(psmc.df$ID) <- c("Surina","Kiran","Atul","Brooke")
div <- c(32157, 36773, 66956)
div <- c(36773, 66956)

#####################
psmc.df.2 <- readRDS("/home/USER/Documents/Y320/Demo_Large_Predators/psmcr/Cheetah_psmc_6.6e-09_v1.rds")
psmc.df.2$mut <- "6.6e-09"

#psmc.df <- readRDS("/home/USER/Documents/Y320/Demo_Large_Predators/psmcr/Cheetah_psmc_9e-09_v1.rds")
#psmc.df$mut <- "9e-09"
library("scales")
reverselog_trans <- function(base = exp(1)) {
  trans <- function(x) -log(x, base)
  inv <- function(x) base^(-x)
  trans_new(paste0("reverselog-", format(base)), trans, inv, 
            log_breaks(base = base), 
            domain = c(1e-100, Inf))
}

psmc.df.1 <- rbind(psmc.df, psmc.df.2)
psmc.df.2 <- psmc.df.1[which(psmc.df.1$xx > 5e3),]
psmc.df.2$ref <- as.factor(psmc.df.2$ref)
pal <- RColorBrewer::brewer.pal(n = 11, name = 'RdYlBu')[c(1:6)]
levels(psmc.df$ID) <- c("Ajabu","Aywa","Azrael","Bappé","Chewbaaka","Rico")
div <- c(I=12000, II=24000, III=131000)

psmc.cheetah <- psmc.df.2


psmc.df.2 %<>% mutate(shifts = ifelse(lead(yy) == yy, FALSE, TRUE))

psmc.df.3 <- psmc.df.2[which(psmc.df.2$shifts == TRUE),]
psmc.df.3 %<>% group_by(boot,ID,ref,sp,mut) %>% mutate(diff=ifelse(yy==max(yy), 1, yy/max(yy)))

#write.csv(psmc.df.3, "/home/USER/Documents/Y320/Demo_Large_Predators/Figures/Cheetah_Ne.csv")
# Plot # Add vlines
p1 <- ggplot() + geom_vline(xintercept=div, color="darkgrey", alpha=0.6) + 
  annotate("rect", xmin = c(11700, 19*10^3,115*10^3), xmax = c(12900, 26.5*10^3,130*10^3), 
           ymin = -Inf, ymax = Inf, fill = c("black"), alpha=0.3) + # last glacial maximum, last interglacial
  annotate("rect", xmin = c(9500,32200),, xmax = c(16000,63800), 
           ymin = -Inf, ymax = Inf, fill = c("grey"), alpha=0.5) + # First and second global time of inferred shifts in extinction rate
  geom_line(data=subset(psmc.df.2, boot == 0), aes(x=xx,y=yy/10^4, col=ID, lty=mut), size=1)


# Add bootstrap lines
for (j in 1:100) p1 <- p1 + geom_line(data=subset(psmc.df.2, boot == j), aes(x=xx, y=yy/10^4, col=ID, lty=mut), size = 0.2,alpha=0.05, show.legend = F)

p1.bis <- p1 + facet_wrap(~ref, ncol=1) + ylim(c(0,12)) +
  scale_x_log10(breaks=c(10^4, 5*10^4, 10^5, 5*10^5, 10^6), labels = c("10 ky", "50 ky", "100 ky", "500 ky", "1 Mya")) + 
  annotation_logticks(sides="b") + scale_linetype_manual(values=c("solid","dashed"), name="Mutation rate") +
  theme_minimal() +  scale_colour_manual(values=pal, name="Samples") + 
  labs(y=parse(text='Effective~population~size~(10^4)'), x="")



### Combine cheetah and lion together
# set color
psmc.Lion <- psmc.df
psmc.Cheetah <- psmc.df.2

colp <- viridis::inferno(15)[4:15]
scales::show_col(colp)

# Brooke = blue = #277F8EFF
samp <- union(levels(psmc.Lion$ID), levels(psmc.Cheetah$ID))
colp[3:6]
rev(colp[c(2:3,5:6)])

colp <- c(rev(colp[c(2:5)]), colp[c(12,11, 10,9,7,8)])

colp <- setNames(colp, samp)
colp[names(colp) == "Brooke"] <- "#277F8EFF"


psmc.sp <- rbind(psmc.Lion, psmc.Cheetah)
ID_s <- cbind.data.frame(source=c(rep("MTP",2),"NCBI","NCBI",rep("MTP",4),"NCBI","NCBI"),ID=levels(psmc.sp$ID))
psmc.sp$source <- ID_s$source[match(psmc.sp$ID,ID_s$ID)]
psmc.sp$sp[is.na(psmc.sp$sp)] <- "Cheetah"
psmc.sp1 <- droplevels(psmc.sp[psmc.sp$xx > 5e3 & psmc.sp$ref !="Felcat9",])
p1 <- ggplot() + 
  #geom_vline(xintercept=div, color="darkgrey", alpha=0.6) + 
  annotate("rect", xmin = c( 19*10^3,115*10^3), xmax = c(23.5*10^3,130*10^3), 
           ymin = -Inf, ymax = Inf, fill = c("grey"), alpha=0.1) + # last glacial maximum, last interglacial
  annotate("rect", xmin = c(9500,32200),, xmax = c(16000,63800), 
           ymin = -Inf, ymax = Inf, fill = c("grey"), alpha=0.2) + # First and second global time of inferred shifts in extinction rate
  geom_line(data=subset(psmc.sp1, boot == 0), aes(x=xx,y=yy/10^4, col=ID, lty=source), size=1)

#p1 <- p1 + scale_x_reverse()
# Add bootstrap lines
for (j in 1:100) p1 <- p1 + geom_line(data=subset(psmc.sp1, boot == j), 
                                      aes(x=xx, y=yy/10^4, col=ID, lty=source), size = 0.2,alpha=0.05, show.legend = F)


p1 + 
  ylim(c(0,7.5)) +
  #facet_wrap(~ref, ncol=1) + 
  scale_x_continuous(breaks=c(10^4, 5*10^4, 10^5, 5*10^5, 10^6), labels = c("10 ky", "50 ky", "100 ky", "500 ky", "1 Mya"), trans=reverselog_trans(10)) + 
  annotation_logticks(sides="b", color="white") + scale_linetype_manual(values=c("solid","dashed"), name="Mutation rate") + 
  guides(linetype="none") +
  theme_minimal() +  scale_colour_manual(values=colp, name="Samples") + 
  labs(y=parse(text='Effective~population~size~(10^4)'), x="") + point_plot +
  theme(strip.text = element_text(color="white"), axis.ticks = element_line(color="white"))








# Add bootstrap lines
for (j in 1:100) p1 <- p1 + geom_line(data=subset(psmc.sp, boot == j), aes(x=xx, y=yy/10^4, col=ID, lty=mut), size = 0.2,alpha=0.05, show.legend = F)

# Annotate vlines
labs <- data.frame(div, nom=c("III","II","I"))
labs <- rbind(labs,labs)
labs$ref <- as.factor(c(rep(levels(psmc.df.2$ref)[1],3)))
clim <- data.frame(nom=c("YD", "LGM","Toba","LIG"), div=c(12500, 22000, 74000,123000), ref=c(rep(levels(psmc.df.2$ref)[1],4)))

# Add theme
p1.f <- p1.bis + 
  geom_label(aes(x=div, label = nom), fill="white", y=12, data = labs,  label.padding = unit(0.1, "lines")) +
  geom_text(aes(x=div, label = nom), y=10, data = clim, angle=90) +
  geom_vline(xintercept=74000, color="darkgrey", alpha=0.6) +
  theme(legend.position = "bottom", legend.box="vertical", legend.margin=margin())
p1.f


#ggsave(paste0("/home/USER/Documents/Y320/Demo_Large_Predators/Figures/Cheetah_psmc_mu_bis_v1.png"), dpi=300, width=15, height=20, scale=0.4)

  

ggsave(paste0("/home/USER/Documents/Y320/Demo_Large_Predators/Figures/Cheetah_psmc_",mu,"_v2.png"), width=12)

saveRDS(psmc.df, paste0("/home/USER/Documents/Y320/Demo_Large_Predators/Figures/Lion_psmc_",mu,"_v1.rds"))


psmc.all <- rbind(psmc.Lion, psmc.cheetah)

psmc.all[which(psmc.all$sp == "Cheetah" & psmc.all$ref == "PanLeo1"),"sp"] <- "Lion"
psmc.all$sp[which(is.na(psmc.all$sp))] <- "Cheetah"
psmc.all$sp[which(psmc.all$ID == "Brooke")] <- "AfricLion"

psmc.all %>% group_by(sp,mut, ref) %>% summarise(Ne10 = mean(yy[which.min(abs(xx-10000))]), Ne10sd=sd(yy[which.min(abs(xx-10000))], na.rm=T))
data_wide <- spread(psmc.all, mut, Ne10)
data_wide



## Mut
