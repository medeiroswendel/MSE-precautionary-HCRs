## Manuscript figures
## ---------------------------------------------------------------------------
##  - conceptual sketch of the hockey-stick MSY rule
##  - conceptual sketch of the catch fractiles
##  - conditioning figure: recruitment deviations, fitted ESB/ESBmsy and the
##    conditioned historic F, per stock
## ---------------------------------------------------------------------------
## tobm@aqua.dtu.dk


## Packages
## ---------------------------
require(iamse)
require(spict)

source("00_funcs.R")


## Directories
## ---------------------------
dat.dir <- "../data"
fig.dir <- "../figs"
res.dir <- "../res"


## Variables
## -----------------------------
save.figs <- TRUE

## conceptual plot of hockey-stick MSY rule
## ---------------------------------------------------------
bbmax = 1.8
ffmax = 1.9
bs <- seq(0,bbmax,length.out = 1e3)
hockeystick <- function(b, fmsy, BT, BL){
    f <- rep(NaN, length(b))
    if(BT != BL){
        hsSlope <- 1/(BT-BL)
        hsIntercept <- - hsSlope * BL
        for(i in 1:length(b)){
            f[i] <- fmsy * min(1, max(0,hsSlope * b[i] + hsIntercept))
        }
    }else{
        for(i in 1:length(b)){
            f[i] <- fmsy * ifelse(1/BL * b[i] < 1, 0, 1)
        }
    }
    if(BT == 0 && BL == 0) f <- rep(fmsy, length(b))
    return(f)
}
fmsy = 1
bmsy = 1
f1 <- hockeystick(bs, fmsy=fmsy, BT = 0, BL = 0)
f2 <- 0.9 * hockeystick(bs, fmsy=fmsy, BT = 0, BL = 0)
BL3 = 0
BT3 = 0.5
f3 <- hockeystick(bs, fmsy=fmsy, BT = BT3, BL = BL3)
BT3 = 1
f3a <- hockeystick(bs, fmsy=fmsy, BT = BT3, BL = BL3)
legtext <- c(expression(ICES * " + " * f^{C} %in% "[0.05,0.35]"),
             expression(B[MSY] * " + " * f^{C} %in% "[0.05,0.35]"))
cols <- c(colfuncGreen(3)[2], colfuncPurple(3)[2])



if(save.figs) png(file.path(fig.dir,"hcr_schematic.png"),
                  res  = 190, width = 1200, height = 900)
par(mar=c(3.5,3.5,1,2),xpd=FALSE,srt=0)
plot(bs,f1,ty='n', ylim=c(0,ffmax), xlim=c(0,1.05*bbmax),
     xaxt= "n", yaxt= "n", yaxs="i", xaxs="i",
     frame.plot = FALSE, ylab = "", xlab = "")
mtext(bquote(B),1, 1.7, cex = 1.1,adj = 1.03)
mtext(bquote(F),2, 2, cex = 1.1, las = 2, padj = -11)
u <- par("usr")
arrows(u[1], u[3], u[2], u[3], code = 2, xpd = TRUE, length = 0.2,lwd=2)
arrows(u[1], u[3], u[1], u[4], code = 2, xpd = TRUE, length = 0.2,lwd=2)
segments(-2, fmsy, bmsy, fmsy,lty=3, col="grey70", lwd=1.5)
segments(bmsy, -2, bmsy, fmsy,lty=3, col="grey70", lwd=1.5)
segments(0.5*bmsy, -2, 0.5*bmsy, fmsy,lty=3, col="grey70", lwd=1.5)
segments(BT3, -2, BT3, fmsy,lty=3, col="grey70", lwd=1.5)
## HCRs
lines(bs,f3, lwd=2.5, col = cols[1], lty=1)
lines(bs,f3a, lwd=2.5, col = cols[2], lty=2)
## legend
legend("topright", legend = legtext,
       col = cols, lwd=2.5, lty=c(1,2),
       box.lwd = 1.5,
       cex = 0.7,
       y.intersp = 1.6, bg="white")
## labelling
par(xpd=TRUE)
text(-0.12,fmsy, labels = expression(F[MSY]), cex = 1.1)
text(bmsy,-0.1, labels = expression(B[MSY]), cex = 1.1)
## text(0.29,-0.1, labels = expression("0.3"*B[MSY]), cex = 0.7)
text(0.54,-0.1, labels = expression("MSY "*B[trigger]), ## expression("0.5"*B[MSY]),
     cex = 0.7)
if(save.figs) dev.off()




## conceptual plot of catch fractiles
## ---------------------------------------------------------
if(save.figs) png(file.path(fig.dir,"cfractile_schematic.png"),
                  res  = 190, width = 1350, height = 1100)
par(mar=c(4,4,1,1),xpd=FALSE,srt=0)
plot(1,1,ty='n',
     ylim=c(0,1), xlim=c(0,1),
     xaxt= "n", yaxt= "n", yaxs="i", xaxs="i",
     frame.plot = FALSE, ylab = "", xlab = "")
cpred <- 30
sdi <- 0.1
xs <- seq(cpred-8,cpred+12,0.01)
ys <- dnorm(log(xs), log(cpred), sdi)
plot(xs,ys, ty = "n",
     ylim = c(0,max(ys)*1.1),
     xlab = "", ylab = "")
lines(xs, ys, lwd = 2, col = "black")
xi <- exp(qnorm(0.35,log(cpred),sdi))
yi <- dnorm(log(xi), log(cpred), sdi)
segments(xi, -2, xi, yi, lty=3, col="grey70", lwd=1.5)
text(xi-1,yi+0.1, expression(f^{C}*"=0.35"), col = "grey50")
xi <- exp(qnorm(0.25,log(cpred),sdi))
yi <- dnorm(log(xi), log(cpred), sdi)
segments(xi, -2, xi, yi, lty=3, col="grey70", lwd=1.5)
text(xi-1,yi+0.1, expression(f^{C}*"=0.25"), col = "grey50")
xi <- exp(qnorm(0.15,log(cpred),sdi))
yi <- dnorm(log(xi), log(cpred), sdi)
segments(xi, -2, xi, yi, lty=3, col="grey70", lwd=1.5)
text(xi-1,yi+0.1, expression(f^{C}*"=0.15"), col = "grey50")
xi <- exp(qnorm(0.05,log(cpred),sdi))
yi <- dnorm(log(xi), log(cpred), sdi)
segments(xi, -2, xi, yi, lty=3, col="grey70", lwd=1.5)
text(xi-1,yi+0.1, expression(f^{C}*"=0.05"), col = "grey50")
mtext("Density", 2, 2.5)
mtext(expression(C[pred] * " ['000t]"), 1, 2.5)
box(lwd = 1.5)
if(save.figs) dev.off()



## Conditioning figure
## ---------------------------------------------------------
## Everything below comes out of the iamse.cond objects stored by
## 03_condition_oms.R - the conditioning is not repeated here.
## For a quick six-panel diagnostic per stock use
## iamse::plotiamse.conditioning(cond) instead.

scen <- 1
species <- c("SBR","BRF","FOR","RPG")
nspec <- length(species)

load(file.path(dat.dir, paste0("dat_set_scen_",scen,".RData")))


if(save.figs) png(file.path(fig.dir,"conditioning.png"),
                  res = 190, width = 2200, height = 2000)
layout(matrix(1:(3*nspec), nspec, 3))
par(mar = c(3,3,1,1), oma = c(2,2,2,1))
for(speci in 1:nspec){

    spec <- species[speci]
    print(spec)
    indi <- which(names(dataList) == spec)
    dat <- dataList[[indi]]$dat
    cond <- dataList[[indi]]$cond

    fest.tab <- cond$FM
    esb.tab <- cond$esb
    years <- seq_len(dat$ny)
    ## the assessment, on the same annual grid as the operating model
    bbmsy.spict <- cond$obs$bbmsy
    f.spict <- cond$obs$ffmsy * cond$fmsy

    ## Generated recruitment deviations
    tmpi <- lapply(cond$errs$time, function(x) x$eR)
    plot(years, tmpi[[1]], ty = "n",
         xlab = "", ylab = "",
         ylim = c(0, max(unlist(tmpi[1:3]))))
    for(i in 1:3) lines(years, tmpi[[i]], lty = i+1,
                        col = adjustcolor("grey50",1), ty = "b", pch = i-1)
    if(speci == nspec)
        legend("topright", legend = c("replicate","median","SPiCT"),
               col = c("grey50", 4, 3), lty = c(3,1,2), lwd = 2, bg = "white")
    box(lwd=1.5)
    if(speci == 1) mtext("Recruitment deviations", 2, 2.8)
    mtext(spec, 3, 0.5, font = 2)

    ## Fitted ESB/ESBmsy
    bbmsy <- colMeans(esb.tab) / cond$esbmsy
    plot(years, bbmsy, type = "n",
         ylim = c(0,1.1) * range(bbmsy, bbmsy.spict),
         xlab = "", ylab = "")
    abline(h = 1, col = "grey60", lty = 3)
    for(i in 1:nrow(esb.tab)) lines(years, esb.tab[i,] / cond$esbmsy,
                                    col = adjustcolor("grey80",0.4))
    for(i in 1:3) lines(years, esb.tab[i,] / cond$esbmsy, lty = i+1,
                        col = adjustcolor("grey50",1), ty = "b", pch = i-1)
    lines(years, bbmsy, lwd = 2, col = 4)
    lines(years, bbmsy.spict, lwd = 2, col = 3, lty = 2)
    box(lwd=1.5)
    if(speci == 1) mtext(expression("ESB/"*ESB[MSY]), 2, 2.8)

    ## Conditioned historic F
    plot(years, fest.tab[1,], type = "n",
         ylim = c(0.9,1.1) * range(fest.tab, f.spict),
         xlab = "", ylab = "")
    for(i in 1:nrow(fest.tab)) lines(years, fest.tab[i,],
                                     col = adjustcolor("grey80",0.4))
    for(i in 1:3) lines(years, fest.tab[i,], lty = i+1,
                        col = adjustcolor("grey50",1), ty = "b", pch = i-1)
    lines(years, colMeans(fest.tab), lwd = 2, col = 4)
    lines(years, f.spict, lwd = 2, col = 3, lty = 2)
    box(lwd=1.5)
    if(speci == 1) mtext("F", 2, 2.8)
    mtext("Time", 1, 2.8)
}
if(save.figs) dev.off()
