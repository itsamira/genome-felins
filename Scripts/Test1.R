# Cheetah reference genome & freebayes
# From Dobrynin et al. 2015
The generation time was set to 3 years and
the mutation rate to 0.3 × 10 −8 per generation


# For Puma from Saremi et al. 2019
Generation time 5 years and mutation rate of 0.5e-8 per bp per generation

library(psmcr)

input <- readRDS("/home/USER/Documents/Y320/Demo_Large_Predators/psmcr/Results/Cheetah/C18022_output_fb_chr_DP_GQ.vcf.gzdp.rds")

plot(input, mutation.rate = 0.3e-8)

# Function to plot
.getXYplot.psmc <- function(x, mutation.rate, g, scaled, bin.size)
{
    RS <- x$RS[x$RS[, "iter"] == x$niters, ]
    theta0 <- x$parameters[nrow(x$parameters), "theta0"]
    if (scaled) {
        ##xx <- RS[, "t_k"] / (theta0 / bin.size)
        xx <- RS[, "t_k"] / (theta0 * bin.size)
        yy <- theta0 * RS[, "lambda_k"] / bin.size
    } else {
        ##N0 <- theta0/(4 * mutation.rate / bin.size)
        denom <- 4 * mutation.rate * g * bin.size
        N0 <- theta0 / denom
        xx <- 2 * N0 * RS[, "t_k"]
        yy <- N0 * RS[, "lambda_k"]
    }
    list(xx = xx, yy = yy)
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




input_dir <- "psmcr/Results/cat_ref"
input_fl <- list.files(input_dir)
dp.rds <- grep("_dp.rds", input_fl)
mu <- 0.3e-8
psmc.df <- data.frame()
psmc.boot <- data.frame()

for (i in seq_along(dp.rds)){
  input <- readRDS(paste(input_dir,input_fl[dp.rds][[i]], sep="/"))
  xy <- data.frame(.getXYplot.psmc(input, mutation.rate = mu, g=1, scaled = FALSE, bin.size = 100))
  xy$ID <- gsub("_.*", "", input_fl[dp.rds][[i]])
  psmc.df <- rbind(psmc.df, xy)
}

  obj <- .getBootstrap.psmc(input, mutation.rate = mu, g = 1,
                          scaled = FALSE, bin.size = 100)
Tk.boot <- obj$Tk.boot
Nk.boot <- obj$Nk.boot

boot <- c()
for (j in 1:100){
  boot <- rbind(boot, data.frame(Tk.boot=Tk.boot[,j], Nk.boot=Nk.boot[,j], boot=j))
}
boot$ID <- gsub("_.*", "", input_fl[dp.rds][[i]])

psmc.boot <- rbind(psmc.boot, boot)

}

library(ggplot2)


j <- ggplot(xy) + geom_line(aes(x=xx, y=yy))
for (i in 1:100){
  k <- k + geom_line(aes_string(x=Tk.boot[,i], y=Nk.boot[,i]), alpha=0.1)
}
k


ggplot() + geom_line(data=psmc.boot[1:3000,], aes(x=Tk.boot, y=Nk.boot, group=boot, col=ID))  


                     
geom_line(data=psmc.df, aes(x=xx,y=yy,group=ID, col=ID, linetype=ID))
  
  
  theme_bw() + labs(x="µ = 0.3e-8 bp per gen.", y = "Ne") + 
  scale_x_reverse(lim=c(1e6,0), labels=rev(c("1 Mya", "750kya", "500 kya", "250 kya", "Present")))

ggplot(psmc.df) + geom_line(aes(x=xx,y=yy,group=ID, col=ID, linetype=ID))  + theme_bw() + labs(x="µ = 0.3e-8 bp per gen.", y = "Ne") + 
  scale_x_reverse(lim=c(2e5,0)) + geom_vline(aes(xintercept=1e4))


x=c(1,5)
y=c(1,5)
plot(y~x, type="n")
abline(v=c(1.5, 2, 3), lty=c(2,1,2))
usr <- par('usr')
usr
rect(2, usr[3], 3, usr[4], col="grey")

