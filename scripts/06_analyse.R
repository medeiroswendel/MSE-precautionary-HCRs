## Analyse the MSE results
## ---------------------------------------------------------------------------
## Loads the per-seed result chunks written by 05_run_mse.R, merges them with
## combine.resMSE(), computes performance metrics and draws the trade-off and
## time-series figures.
## ---------------------------------------------------------------------------
## tobm@aqua.dtu.dk


## Package
## ---------------------------
## remotes::install_github("tokami/iamse", ref = "condition_spict")
require(iamse)


## Extra functions
source("00_funcs.R")



## Directories
## ---------------------------
dat.dir <- "../data"
fig.dir <- "../figs"
#res.dir <- "/media/tobm/tobm_ext/outsourcing/wendell_mse/res"
res.dir <- "../res"


## Load life history parameters
## -----------------------------
lhp <- read.csv(file.path(dat.dir, "lhp_v7.csv"))


## Variables
## -----------------------------
## species
species <- c("SBR","RPG","FOR","BRF")
nspec <- length(species)
## Noise scenarios (0 = low noise, 1 = intermediate noise, 2 = noise based on spict assessment)
scen <- 11
## Exclude non-converged runs?
exclude.nonconv <- FALSE
## number of threads for parallel processing
ncores <- 5
## number of projection years
nysim <- "flex"
## replicates
nrep <- 50
##
save.figs <- TRUE


res.dir <- file.path(res.dir, paste0("scen_",scen))
dir(res.dir)

dir.create(file.path(fig.dir, paste0("scen_",scen)), showWarnings = FALSE)
if(exclude.nonconv){
    fig.dir <- file.path(fig.dir, paste0("scen_",scen), "nonConv_excluded")
}else{
    fig.dir <- file.path(fig.dir, paste0("scen_",scen), "nonConv_included")
}
dir.create(fig.dir, showWarnings = FALSE)

labi <- paste0("_nrep_",nrep,
               "_nysim_",nysim,
               "_scen_", scen)

## Data
## ----------------
## Scenarios that change only the advice rule re-use the baseline operating
## model, see om.scen() in 00_funcs.R.
scen.dat <- om.scen(scen)



scen.dat <- om.scen(scen)
load(file.path(dat.dir,
               paste0("dat_set_scen_", scen.dat, ".RData")))


## Generation times of the operating models, written by 02_gen_times.R
gen.times.file <- file.path(dat.dir, "gen_times.csv")
if(!file.exists(gen.times.file))
    stop("Missing ", gen.times.file, ". Run 02_gen_times.R first.")
gen.times <- read.csv(gen.times.file, stringsAsFactors = FALSE)

conv.tab <- probs <- NULL
nreps <- rep(NA, nspec)
## the file label used per species, reused by the combined figure below
labis <- setNames(rep(NA_character_, nspec), species)
for(speci in 1:nspec){

    ## select species
    spec <- species[speci]
    print(spec)
    indi <- which(names(dataList) == spec)
    ind.spec <- which(colnames(lhp) == spec)
    dat <- dataList[[indi]]$dat
    set <- dataList[[indi]]$set

    ## generation time of THIS operating model (02_gen_times.R), used below
    ## for the rebuilding-time window and the short/long-term metric periods
    indg <- which(gen.times$species == spec & gen.times$scen == scen.dat)
    if(length(indg) != 1)
        stop("No generation time for ", spec, " under scenario ", scen.dat,
             " in ", gen.times.file, ". Re-run 02_gen_times.R.")
    gentime <- gen.times$gen_time[indg]
    print(gentime)


    ## MSE settings
    ## -------------------
    set$nrep <- nrep
    nysim <- set$nysim


    labi <- paste0("_nrep_",nrep,
                   "_nysim_",nysim,
                   "_scen_", scen)

    ## Load MSE results
    ## Load the per-seed chunks. Each is thinned as it is read: a full chunk is
    ## ~770 MB in memory and all ten of a species ~7.7 GB, which does not fit
    ## alongside the previous species. thin.resMSE() drops the per-replicate
    ## observations, deviations and reference table - none of which the metrics
    ## or the plots read - leaving ~45 MB per chunk. Free each chunk as soon as
    ## it has been stored, and drop the list of chunks once combined.
    indi <- grep(paste0("spec_",spec,labi), dir(res.dir))
    if(length(indi) == 0)
        stop("No result files matching 'spec_", spec, labi, "' in ", res.dir, ".")
    resi <- vector("list", length(indi))
    for(i in 1:length(indi)){
        print(dir(res.dir)[indi[i]])
        tmp <- load(file.path(res.dir,
                              dir(res.dir)[indi[i]]))
        resi[[i]] <- thin.resMSE(resMSE)
        rm(resMSE); gc(verbose = FALSE)
    }
    set$nrep <- nreps[speci] <- length(indi) * set$nrep


    resMSE <- combine.resMSE(resi)
    rm(resi); gc(verbose = FALSE)


    ## Use only converged runs
    if(exclude.nonconv){
        resMSE.conv <- get.converged(resMSE, convyears = "all",
                                     convhcrs = names(set$hcr)[-(1:2)])
    }else{
        resMSE.conv <- resMSE
    }

    length(resMSE.conv[[1]])

    conv.tab <- cbind(conv.tab, sapply(resMSE.conv,length))
    conv.tab


    ## Blim ----------------------------------
    #dat$refdist$Blim <- dat$refdist$B0 * 0.2
    #dat$ref$Blim <- dat$ref$B0 * 0.2 ## alternative: quantile(dat$refdist$Blim,0.975)

    ## or account for shape of production curve
    dat$refdist$Blim <- dat$refdist$Bmsy * 0.3
    dat$ref$Blim <- median(dat$refdist$Blim)
    ## dat$ref$Blim <- quantile(dat$refdist$Blim,0.99)

    hist(dat$refdist$Blim)
    abline(v = dat$ref$Blim, col = 2)

    ## dat$ref$Blim <- quantile(dat$refdist$Blim,0.975)
    ## dat$refdist$ESBlim <- dat$refdist$ESBmsy * 0.3
    ## dat$ref$ESBlim <- quantile(dat$refdist$ESBlim,0.975)

    print(unique(dat$ref$Blim))
    print(nysim)


    ## rebuilding times -----------------------
    tmp <- est.metrics(resMSE.conv["noF"], dat, set,
                       mets = c("t2risk5",
                                "t2bmsy",
                                "t2btrigger"),
                       nysim = NULL
                       )
    tref <- 10 ## 10 years reference as specified in MSA
    rebuild.times <- data.frame(tmin = tmp$noF[,2],
                                tmax = tmp$noF[,2] + gentime,
                                tref = 10)


    ## other metrics --------------------------
    mets.labs.full <- c("PBBlimnew",
                        "CMSYnew",
                        "AAVCnew",
                        "AAVBnew",
                        "PBBlimnew_st",
                        "CMSYnew_st",
                        "AAVCnew_st",
                        "AAVBnew_st",
                        "PBBlimnew_lt",
                        "CMSYnew_lt",
                        "AAVCnew_lt",
                        "AAVBnew_lt",
                        "BBmsynew","FFmsynew",
                        "BBmsynew_st","FFmsynew_st",
                        "BBmsynew_lt","FFmsynew_lt",
                        "t2risk5",
                        "t2bmsy",
                        "t2btrigger"
                        )


    ## Calculate the metrics (yield, risk, stability, rebuilding times).
    ## The full list above is needed: the trade-off plots below request
    ## CMSYnew, PBBlimnew, AAVCnew, AAVBnew, their _st / _lt variants and the
    ## t2* rebuilding times, and est.metrics() only returns what it is asked
    ## for. (A shorter list was set here during development; asking for a
    ## metric that was not computed makes the trade-off plots fail.)
    mets <- est.metrics(resMSE.conv, dat, set,
                        mets = mets.labs.full,
                        gen.time = gentime,
                        nysim = NULL,
                        kobe.probs = c(0.25,0.5,0.75))

    summi.conv <- summary(resMSE.conv)

    print(conv.tab)


    ## Plots
    cols0 <- c("grey20",
               rev(colfuncGreen(7)),
               rev(colfuncPurple(7)),
               rev(colfuncOrange(7)),
               rev(colfuncBlue(7)))
    cols.conni <- c(cols0[1+3],cols0[8+3],cols0[15+3],cols0[22+3])

    if(scen == 11){
        cols <- cols0
        pchs <- c(17, rep(16,7), rep(15,7), rep(17,7), rep(18,7))
        labs <- c("Ref.",
                  "ICES",
                  expression(f^{C}*"=0.30"),
                  expression(f^{C}*"=0.25"),
                  expression(f^{C}*"=0.20"),
                  expression(f^{C}*"=0.15"),
                  expression(f^{C}*"=0.10"),
                  expression(f^{C}*"=0.05"),
                  expression(B[MSY]),
                  expression(B[MSY]*"+"*f^{C}*"=0.30"),
                  expression(B[MSY]*"+"*f^{C}*"=0.25"),
                  expression(B[MSY]*"+"*f^{C}*"=0.20"),
                  expression(B[MSY]*"+"*f^{C}*"=0.15"),
                  expression(B[MSY]*"+"*f^{C}*"=0.10"),
                  expression(B[MSY]*"+"*f^{C}*"=0.05"),
                  "ICES-noBlim",
                  expression(f^{C}*"=0.30-noBlim"),
                  expression(f^{C}*"=0.25-noBlim"),
                  expression(f^{C}*"=0.20-noBlim"),
                  expression(f^{C}*"=0.15-noBlim"),
                  expression(f^{C}*"=0.10-noBlim"),
                  expression(f^{C}*"=0.05-noBlim"),
                  expression(B[MSY]*"-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.30-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.25-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.20-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.15-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.10-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.05-noBlim")
                  )
        conni <- list(names(set$hcr)[3:9], names(set$hcr)[10:16],names(set$hcr)[17:23], names(set$hcr)[24:30])
    }else{
        cols <- cols0[c(1,
                        1+seq(1,7,2),
                        8+seq(1,7,2),
                        15+seq(1,7,2),
                        22+seq(1,7,2))]
        pchs <- c(17, rep(16,4), rep(15,4), rep(17,4), rep(18,4))
        labs <- c("Ref.",
                  "ICES",
                  expression(f^{C}*"=0.25"),
                  expression(f^{C}*"=0.15"),
                  expression(f^{C}*"=0.05"),
                  expression(B[MSY]),
                  expression(B[MSY]*"+"*f^{C}*"=0.25"),
                  expression(B[MSY]*"+"*f^{C}*"=0.15"),
                  expression(B[MSY]*"+"*f^{C}*"=0.05"),
                  "ICES-noBlim",
                  expression(f^{C}*"=0.25-noBlim"),
                  expression(f^{C}*"=0.15-noBlim"),
                  expression(f^{C}*"=0.05-noBlim"),
                  expression(B[MSY]*"-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.25-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.15-noBlim"),
                  expression(B[MSY]*"+"*f^{C}*"=0.05-noBlim")
                  )
        conni <- list(names(set$hcr)[3:6], names(set$hcr)[7:10],
                      names(set$hcr)[11:14], names(set$hcr)[15:18])
    }

    ## whole period
    if(save.figs) png(file.path(fig.dir, paste0("tradeOff_",spec,labi,".png")),
                          res = 190, width = 2900, height = 1400)
        par(mfrow = c(1,2), mar = c(5,5,2.5,2), oma = c(0,0,0,0))
        plotiamse.tradeoff(mets, c("CMSYnew","PBBlimnew"), cross.hcrs = "refFmsy",
                            hcrs = names(set$hcr)[-1], cols = cols,
                            pchs = pchs, xlim = c(0,NA),
                            labs = labs,
                            plot.legend = FALSE,
                            connect = conni,
                            cols.connect = cols.conni,
                            ylab = "", xlab = "")
        mtext(expression("C/"*C[Ref]), 2, 3)
        mtext(expression("Risk of B < "* B[lim]), 1, 3)
        mtext("A)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
        ylims <- frange(sapply(mets[-1],
                           function(x) x[rownames(x) == "AAVCnew",1:3]),
                   mult = c(0.9, 1.4))
        xlims <- frange(sapply(mets[-1],
                           function(x) x[rownames(x) == "AAVBnew",1:3]),
                   mult = c(0.9, 1.04))
        plotiamse.tradeoff(mets, c("AAVCnew","AAVBnew"),
                            hcrs = names(set$hcr)[-1],
                            xlim = xlims, ylim = ylims,
                            cols = cols, pchs = pchs,
                            labs = labs,
                            connect = conni,
                            cols.connect = cols.conni,
                            ylab = "",
                            xlab = "")
        mtext(expression(IAV[B]), 1, 3)
        mtext(expression(IAV[C]), 2, 3)
        mtext("B)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
        if(save.figs) dev.off()


        ## rebuilding time (P(B < Blim) < 5%)
        if(save.figs) png(file.path(fig.dir, paste0("tradeOff_rebuildTime_",
                                                    spec,labi,".png")),
                          res = 190, width = 2900, height = 1400)
        par(mfrow = c(1,2), mar = c(5,5,2.5,2), oma = c(0,0,0,0))
        plotiamse.tradeoff(mets, c("CMSYnew","t2risk5"), cross.hcrs = "refFmsy",
                            hcrs = names(set$hcr)[-1], cols = cols,
                            shade = rebuild.times[1,],
                            pchs = pchs, ## xlim = c(0,NA),
                            labs = labs,
                            plot.legend = FALSE,
                            connect = conni,
                            cols.connect = cols.conni,
                            ylab = "", xlab = "")
        mtext(expression("C/"*C[Ref]), 2, 3)
        mtext(expression(min*"{t: P(B < " * B[lim] * ") < 5%}"), side = 1, line = 3)
        mtext("A)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
        ylims <- frange(sapply(mets[-1],
                           function(x) x[rownames(x) == "AAVCnew",1:3]),
                   mult = c(0.9, 1.4))
        xlims <- frange(sapply(mets[-1],
                           function(x) x[rownames(x) == "AAVBnew",1:3]),
                   mult = c(0.9, 1.04))
        plotiamse.tradeoff(mets, c("AAVCnew","AAVBnew"),
                            hcrs = names(set$hcr)[-1],
                            xlim = xlims, ylim = ylims,
                            cols = cols, pchs = pchs,
                            labs = labs,
                            connect = conni,
                            cols.connect = cols.conni,
                            ylab = "",
                            xlab = "")
        mtext(expression(IAV[B]), 1, 3)
        mtext(expression(IAV[C]), 2, 3)
        mtext("B)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
        if(save.figs) dev.off()

        ## rebuilding time (P(B > Bmsy) > 50%)
        if(save.figs) png(file.path(fig.dir, paste0("tradeOff_rebuildTime2_",
                                                    spec,labi,".png")),
                          res = 190, width = 2900, height = 1400)
        par(mfrow = c(1,2), mar = c(5,5,2.5,2), oma = c(0,0,0,0))
        plotiamse.tradeoff(mets, c("CMSYnew","t2bmsy"), cross.hcrs = "refFmsy",
                            hcrs = names(set$hcr)[-1], cols = cols,
                            shade = rebuild.times[2,],
                            pchs = pchs, ## xlim = c(0,NA),
                            labs = labs,
                            plot.legend = FALSE,
                            connect = conni,
                            cols.connect = cols.conni,
                            ylab = "", xlab = "")
        mtext(expression("C/"*C[Ref]), 2, 3)
        mtext(expression(min*"{t: P(B > " * B[MSY] * ") > 50%}"), side = 1, line = 3)
        mtext("A)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
        ylims <- frange(sapply(mets[-1],
                           function(x) x[rownames(x) == "AAVCnew",1:3]),
                   mult = c(0.9, 1.4))
        xlims <- frange(sapply(mets[-1],
                           function(x) x[rownames(x) == "AAVBnew",1:3]),
                   mult = c(0.9, 1.04))
        plotiamse.tradeoff(mets, c("AAVCnew","AAVBnew"),
                            hcrs = names(set$hcr)[-1],
                            xlim = xlims, ylim = ylims,
                            cols = cols, pchs = pchs,
                            labs = labs,
                            connect = conni,
                            cols.connect = cols.conni,
                            ylab = "",
                            xlab = "")
        mtext(expression(IAV[B]), 1, 3)
        mtext(expression(IAV[C]), 2, 3)
        mtext("B)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
        if(save.figs) dev.off()



        ## rebuilding time (P(B > MSY Btrigger) > 50%)
        if(save.figs) png(file.path(fig.dir, paste0("tradeOff_rebuildTime3_",
                                                    spec,labi,".png")),
                          res = 190, width = 2900, height = 1400)
        par(mfrow = c(1,2), mar = c(5,5,2.5,2), oma = c(0,0,0,0))
        plotiamse.tradeoff(mets, c("CMSYnew","t2btrigger"), cross.hcrs = "refFmsy",
                            hcrs = names(set$hcr)[-1], cols = cols,
                            shade = rebuild.times[3,],
                            pchs = pchs, ## xlim = c(0,NA),
                            labs = labs,
                            plot.legend = FALSE,
                            connect = conni,
                            cols.connect = cols.conni,
                            ylab = "", xlab = "")
        mtext(expression("C/"*C[Ref]), 2, 3)
        mtext(expression(min*"{t: P(B > " * "MSY " * B[trigger] * ") > 50%}"), side = 1, line = 3)
        mtext("A)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
        ylims <- frange(sapply(mets[-1],
                           function(x) x[rownames(x) == "AAVCnew",1:3]),
                   mult = c(0.9, 1.4))
        xlims <- frange(sapply(mets[-1],
                           function(x) x[rownames(x) == "AAVBnew",1:3]),
                   mult = c(0.9, 1.04))
        plotiamse.tradeoff(mets, c("AAVCnew","AAVBnew"),
                            hcrs = names(set$hcr)[-1],
                            xlim = xlims, ylim = ylims,
                            cols = cols, pchs = pchs,
                            labs = labs,
                            connect = conni,
                            cols.connect = cols.conni,
                            ylab = "",
                            xlab = "")
        mtext(expression(IAV[B]), 1, 3)
        mtext(expression(IAV[C]), 2, 3)
        mtext("B)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
        if(save.figs) dev.off()


        ## long-term
        if(save.figs) png(file.path(fig.dir, paste0("tradeOff_lt_",spec,labi,".png")),
                          res = 190, width = 2900, height = 1400)
        par(mfrow = c(1,2), mar = c(5,5,2.5,2), oma = c(0,0,0,0))
        plotiamse.tradeoff(mets, c("CMSYnew_lt","PBBlimnew_lt"), cross.hcrs = "refFmsy",
                        hcrs = names(set$hcr)[-1], cols = cols,
                        pchs = pchs, xlim = c(0,NA),
                        labs = labs,
                        plot.legend = FALSE,
                        connect = conni,
                        cols.connect = cols.conni,
                        ylab = "", xlab = "")
    mtext(expression("C/"*C[Ref]), 2, 3)
    mtext(expression("Risk of B < "* B[lim]), 1, 3)
    mtext("A)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
    ylims <- frange(sapply(mets[-1],
                       function(x) x[rownames(x) == "AAVCnew_lt",1:3]),
               mult = c(0.9, 1.4))
    xlims <- frange(sapply(mets[-1],
                       function(x) x[rownames(x) == "AAVBnew_lt",1:3]),
               mult = c(0.9, 1.04))
    plotiamse.tradeoff(mets, c("AAVCnew_lt","AAVBnew_lt"), hcrs = names(set$hcr)[-1],
                        cols = cols, pchs = pchs,
                        xlim = xlims, ylim = ylims,
                        labs = labs,
                        connect = conni,
                        cols.connect = cols.conni,
                        ylab = "",
                        xlab = "")
    mtext(expression(IAV[B]), 1, 3)
    mtext(expression(IAV[C]), 2, 3)
    mtext("B)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
    if(save.figs) dev.off()


    ## short-term
    if(save.figs) png(file.path(fig.dir, paste0("tradeOff_st_",spec,labi,".png")),
        res = 190, width = 2900, height = 1400)
    par(mfrow = c(1,2), mar = c(5,5,2.5,2), oma = c(0,0,0,0))
    plotiamse.tradeoff(mets, c("CMSYnew_st","PBBlimnew_st"), cross.hcrs = "refFmsy",
                        hcrs = names(set$hcr)[-1], cols = cols,
                        pchs = pchs, xlim = c(0,NA),
                        labs = labs,
                        plot.legend = FALSE,
                        connect = conni,
                        cols.connect = cols.conni,
                        ylab = "", xlab = "")
    mtext(expression("C/"*C[Ref]), 2, 3)
    mtext(expression("Risk of B < "* B[lim]), 1, 3)
    mtext("A)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
    ylims <- frange(sapply(mets[-1],
                       function(x) x[rownames(x) == "AAVCnew_st",1:3]),
               mult = c(0.9, 1.4))
    xlims <- frange(sapply(mets[-1],
                       function(x) x[rownames(x) == "AAVBnew_st",1:3]),
               mult = c(0.9, 1.04))
    plotiamse.tradeoff(mets, c("AAVCnew_st","AAVBnew_st"),
                        hcrs = names(set$hcr)[-1],
                        xlim = xlims, ylim = ylims,
                        cols = cols, pchs = pchs,
                        labs = labs,
                        connect = conni,
                        cols.connect = cols.conni,
                        ylab = "",
                        xlab = "")
    mtext(expression(IAV[B]), 1, 3)
    mtext(expression(IAV[C]), 2, 3)
    mtext("B)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
    if(save.figs) dev.off()


    ## Kobe plot
    if(save.figs) png(file.path(fig.dir, paste0("kobe_",spec,labi,".png")),
                      res = 190, width = 2600, height = 950)
    par(mfrow = c(1,3), mar = c(5,1,2.5,0.5), oma = c(0,4,0,1))
    plotiamse.tradeoff(mets, c("FFmsynew_st","BBmsynew_st"),
                        hcrs = names(set$hcr)[-1], cols = cols,
                        pchs = pchs, alpha = 0.1,
                        xlim = c(0,2), ylim = c(0,3),
                        labs = labs,
                        plot.legend = FALSE,
                        ylab = "", xlab = "")
    abline(h = 1, col = "grey50", lty = 2)
    abline(v = 1, col = "grey50", lty = 2)
    mtext("A)", 3, 0.5, adj = -0.02, font = 2, cex = 1)
    plotiamse.tradeoff(mets, c("FFmsynew","BBmsynew"),
                        hcrs = names(set$hcr)[-1],
                        cols = cols, pchs = pchs,
                        alpha = 0.1, yaxt = "n",
                        xlim = c(0,2), ylim = c(0,2),
                        labs = labs,
                        connect = list(names(set$hcr)[3:6],
                                     names(set$hcr)[7:10]),
                        cols.connect = c(cols[5],cols[9]),
                        plot.legend = FALSE,
                        ylab = "",
                        xlab = "")
    abline(h = 1, col = "grey50", lty = 2)
    abline(v = 1, col = "grey50", lty = 2)
    mtext("B)", 3, 0.5, adj = -0.02, font = 2, cex = 1)
    plotiamse.tradeoff(mets, c("FFmsynew_lt","BBmsynew_lt"),
                        hcrs = names(set$hcr)[-1],
                        cols = cols, pchs = pchs,
                        alpha = 0.1, yaxt = "n",
                        xlim = c(0,2), ylim = c(0,2),
                        labs = labs,
                        connect = list(names(set$hcr)[3:6],
                                     names(set$hcr)[7:10]),
                        cols.connect = c(cols[5],cols[9]),
                        leg.ncol = 1,
                        ylab = "",
                        xlab = "")
    abline(h = 1, col = "grey50", lty = 2)
    abline(v = 1, col = "grey50", lty = 2)
    mtext("C)", 3, 0.5, adj = -0.02, font = 2, cex = 1)
    mtext(expression("F/" * F[FMSY]), 2, 2.2, outer = TRUE)
    mtext(expression("B/" * B[MSY]), 1, -1.5, outer = TRUE)
    if(save.figs) dev.off()



    ## ========================================================
    ## TIME-SERIES PLOT
    ## ========================================================
    
    ## HCR groups, colours and buffers
    
    if(scen == 11){
      
      hcr_groups <- list(
        names(set$hcr)[3:9],
        names(set$hcr)[10:16],
        names(set$hcr)[17:23],
        names(set$hcr)[24:30]
      )
      
      col_groups <- list(
        cols0[2:8],
        cols0[9:15],
        cols0[16:22],
        cols0[23:29]
      )
      
      buffers <- c(
        0.35, 0.30, 0.25, 0.20,
        0.15, 0.10, 0.05
      )
      
    }else{
      
      hcr_groups <- list(
        names(set$hcr)[3:6],
        names(set$hcr)[7:10],
        names(set$hcr)[11:14],
        names(set$hcr)[15:18]
      )
      
      col_groups <- list(
        cols0[c(2, 4, 6, 8)],
        cols0[c(9, 11, 13, 15)],
        cols0[c(16, 18, 20, 22)],
        cols0[c(23, 25, 27, 29)]
      )
      
      buffers <- c(
        0.35, 0.25, 0.15, 0.05
      )
      
    }
    
    ## ========================================================
    ## LEGEND LABELS
    ## ========================================================
    
    hcr_titles <- expression(
      "ICES-type",
      "Higher-threshold",
      "ICES-type (no "*B[lim]*")",
      "Higher-threshold (no "*B[lim]*")"
    )
    
    buffer_labs <- as.expression(
      lapply(buffers, function(b){
        bquote(f^C == .(sprintf("%.2f", b)))
      })
    )
    
    ## Check consistency between HCRs, colours and labels
    
    stopifnot(
      all(lengths(hcr_groups) == lengths(col_groups)),
      all(lengths(hcr_groups) == length(buffer_labs)),
      !anyNA(unlist(hcr_groups))
    )
    ## Check HCR order and buffer correspondence
    print(
      do.call(
        cbind,
        hcr_groups
      )
    )
    ## ========================================================
    ## PNG DEVICE
    ## ========================================================
    
    if(save.figs){
      
      png(
        filename = file.path(
          fig.dir,
          paste0("ts_", spec, labi, ".png")
        ),
        width = 14,
        height = 12,
        units = "in",
        res = 600,
        pointsize = 12,
        bg = "white"
      )
      
    }
    
    ## ========================================================
    ## LAYOUT
    ## ========================================================
    
    layout(
      matrix(
        c(
          1,  2,  3,  4,
          5,  6,  7,  8,
          9, 10, 11, 12,
          13, 13, 13, 13,
          14, 15, 16, 17
        ),
        ncol = 4,
        byrow = TRUE
      ),
      heights = c(1, 1, 1, 0.15, 0.80),
      widths = rep(1, 4)
    )
    
    ## ========================================================
    ## GRAPHICAL PARAMETERS
    ## ========================================================
    
    par(
      mar = c(2.5, 1, 2.0, 0.5),
      oma = c(0.5, 4.5, 0.5, 1),
      cex = 1,
      cex.axis = 1.1,
      cex.lab = 1.2,
      mgp = c(2.5, 0.7, 0),
      tcl = -0.3,
      las = 0,
      bg = "white"
    )
    
    ## ========================================================
    ## ROW 1: CATCH
    ## ========================================================
    
    ylims <- range(
      sapply(
        summi.conv,
        function(x) range(x$CW)
      )
    ) * c(0, 1)
    
    for(j in 1:4){
      
      plotiamse.cw(
        dat,
        set,
        resMSE.conv,
        hcrs = hcr_groups[[j]],
        cols = col_groups[[j]],
        ylab = "",
        ylim = ylims,
        yaxt = if(j == 1) "s" else "n",
        plot.legend = FALSE
      )
      
      if(j == 1){
        
        mtext(
          "Catch",
          side = 2,
          line = 3.5,
          cex = 1.2,
          las = 0
        )
        
      }
      
      mtext(
        paste0(LETTERS[j], ")"),
        side = 3,
        line = 0.5,
        adj = -0.04,
        font = 2,
        cex = 1.1
      )
      
    }
    
    ## ========================================================
    ## ROW 2: FISHING MORTALITY
    ## ========================================================
    
    ylims <- range(
      sapply(
        summi.conv,
        function(x) range(x$FM)
      )
    ) * c(0, 1)
    
    for(j in 1:4){
      
      plotiamse.f(
        dat,
        set,
        resMSE.conv,
        hcrs = hcr_groups[[j]],
        cols = col_groups[[j]],
        ylab = "",
        ylim = ylims,
        yaxt = if(j == 1) "s" else "n",
        plot.legend = FALSE
      )
      
      if(j == 1){
        
        mtext(
          "Fishing mortality",
          side = 2,
          line = 3.5,
          cex = 1.2,
          las = 0
        )
        
      }
      
      mtext(
        paste0(LETTERS[j + 4], ")"),
        side = 3,
        line = 0.5,
        adj = -0.04,
        font = 2,
        cex = 1.1
      )
      
    }
    
    ## ========================================================
    ## ROW 3: BIOMASS
    ## ========================================================
    
    ylims <- range(
      sapply(
        summi.conv,
        function(x) range(x$TSB)
      )
    ) * c(0, 1)
    
    for(j in 1:4){
      
      plotiamse.b(
        dat,
        set,
        resMSE.conv,
        hcrs = hcr_groups[[j]],
        cols = col_groups[[j]],
        labs = buffer_labs,
        ylab = "",
        ylim = ylims,
        yaxt = if(j == 1) "s" else "n",
        plot.legend = FALSE
      )
      
      abline(
        h = dat$ref$Blim[1],
        lty = 3,
        lwd = 1
      )
      
      if(j == 1){
        
        mtext(
          "Biomass",
          side = 2,
          line = 3.5,
          cex = 1.2,
          las = 0
        )
        
      }
      
      mtext(
        paste0(LETTERS[j + 8], ")"),
        side = 3,
        line = 0.5,
        adj = -0.04,
        font = 2,
        cex = 1.1
      )
      
    }
    
    ## ========================================================
    ## ROW 4: SHARED X-AXIS LABEL
    ## ========================================================
    
    par(
      mar = c(0, 0, 0, 0)
    )
    
    plot.new()
    
    text(
      x = 0.5,
      y = 0.5,
      labels = "Time",
      cex = 1.2
    )
    
    ## ========================================================
    ## ROW 5: FOUR LEGEND COLUMNS
    ## ========================================================
    
    par(
      mar = c(0, 0, 0.5, 0),
      las = 0,
      cex = 1
    )
    
    for(j in 1:4){
      
      plot.new()
      
      legend(
        "top",
        title = hcr_titles[j],
        legend = buffer_labs,
        col = col_groups[[j]],
        lwd = 2.5,
        lty = 1,
        ncol = 1,
        cex = 1.15,
        y.intersp = 1.05,
        x.intersp = 0.8,
        seg.len = 2.5,
        bty = "n"
      )
      
    }
    
    ## ========================================================
    ## CLOSE DEVICE
    ## ========================================================
    
    if(save.figs) dev.off()

    tmp <- list(
        mets = mets,
        set = set,
        shade = rebuild.times,
        summi.conv = summi.conv,
        dat = dat,
        ## resMSE.conv = resMSE.conv,  ## makes the object quite large
        spec = spec,
        labi = labi
    )

    labis[speci] <- labi
    save(tmp, file = file.path(res.dir,
                               paste0("res_", spec, labi, ".RData")))

    ## Free everything heavy before the next species is loaded: resMSE and
    ## resMSE.conv share the same replicates, so both have to go.
    rm(tmp, resMSE, resMSE.conv, mets, summi.conv); gc(verbose = FALSE)
}



## Save convergence rate table
colnames(conv.tab) <- species
write.csv(conv.tab, file.path(fig.dir,
                              paste0("conv_", spec, labi, ".csv")))

conv.tab.per <- sapply(1:ncol(conv.tab),
                       function(x) round(conv.tab[,x] / nreps[x] * 100))
write.csv(conv.tab.per, file.path(fig.dir, paste0("conv_per_", spec, labi, ".csv")))





## example how to do a species combi plot

## The per-species objects saved at the end of the loop above. Build the file
## name rather than grepping the directory: a loose grep also matches the
## per-seed resMSE_spec_<spec>_* chunks when they live in the same folder, and
## load() then fails with an unhelpful "invalid 'description' argument".
fig.data.list <- vector("list", nspec)
names(fig.data.list) <- species
for(speci in 1:nspec){
    spec <- species[speci]
    ## labi carries the stock-specific nysim; reuse the one the loop above
    ## actually saved under rather than rebuilding it
    if(is.na(labis[speci]))
        stop("No result was saved for ", spec, " in this session. The ",
             "combined figure needs the per-species loop above to have run ",
             "for every species.")
    f <- file.path(res.dir, paste0("res_", spec, labis[speci], ".RData"))
    if(!file.exists(f))
        stop("Missing ", f, ". Run the per-species loop above for ", spec,
             " first (all species are needed for the combined figure).")
    load(f)
    fig.data.list[[speci]] <- tmp
}


cols0 <- c("grey20",
           rev(colfuncGreen(7)),
           rev(colfuncPurple(7)),
           rev(colfuncOrange(7)),
           rev(colfuncBlue(7)))
cols.conni <- c(cols0[1+3],cols0[8+3],cols0[15+3],cols0[22+3])

if(scen == 11){
  cols <- cols0
  pchs <- c(17, rep(16,7), rep(15,7), rep(17,7), rep(18,7))
  labs <- c("Ref.",
            "ICES-type",
            expression(f^{C}*"=0.30"),
            expression(f^{C}*"=0.25"),
            expression(f^{C}*"=0.20"),
            expression(f^{C}*"=0.15"),
            expression(f^{C}*"=0.10"),
            expression(f^{C}*"=0.05"),
            "Higher-threshold",
            expression(f^{C}*"=0.30"),
            expression(f^{C}*"=0.25"),
            expression(f^{C}*"=0.20"),
            expression(f^{C}*"=0.15"),
            expression(f^{C}*"=0.10"),
            expression(f^{C}*"=0.05"),
            expression("ICES-type (no "*B[L]*")"),
            expression(f^{C}*"=0.30"),
            expression(f^{C}*"=0.25"),
            expression(f^{C}*"=0.20"),
            expression(f^{C}*"=0.15"),
            expression(f^{C}*"=0.10"),
            expression(f^{C}*"=0.05"),
            expression("Higher-threshold (no "*B[L]*")"),
            expression(f^{C}*"=0.30"),
            expression(f^{C}*"=0.25"),
            expression(f^{C}*"=0.20"),
            expression(f^{C}*"=0.15"),
            expression(f^{C}*"=0.10"),
            expression(f^{C}*"=0.05")
  )
    conni <- list(names(set$hcr)[3:9], names(set$hcr)[10:16],names(set$hcr)[17:23], names(set$hcr)[24:30])
}else{
    cols <- cols0[c(1,
                    1+seq(1,7,2),
                    8+seq(1,7,2),
                    15+seq(1,7,2),
                    22+seq(1,7,2))]
    pchs <- c(17, rep(16,4), rep(15,4), rep(17,4), rep(18,4))
    labs <- c("Ref.",
              "ICES",
              expression(f^{C}*"=0.25"),
              expression(f^{C}*"=0.15"),
              expression(f^{C}*"=0.05"),
              expression(B[MSY]),
              expression(B[MSY]*"+"*f^{C}*"=0.25"),
              expression(B[MSY]*"+"*f^{C}*"=0.15"),
              expression(B[MSY]*"+"*f^{C}*"=0.05"),
              "ICES-noBlim",
              expression(f^{C}*"=0.25-noBlim"),
              expression(f^{C}*"=0.15-noBlim"),
              expression(f^{C}*"=0.05-noBlim"),
              expression(B[MSY]*"-noBlim"),
              expression(B[MSY]*"+"*f^{C}*"=0.25-noBlim"),
              expression(B[MSY]*"+"*f^{C}*"=0.15-noBlim"),
              expression(B[MSY]*"+"*f^{C}*"=0.05-noBlim")
              )
    conni <- list(names(set$hcr)[3:6], names(set$hcr)[7:10],
                  names(set$hcr)[11:14], names(set$hcr)[15:18])
}


if(save.figs) png(file.path(fig.dir, paste0("combi_rebuildTime2_", labi,".png")),
                  res = 190, width = 1800, height = 1600)


if(save.figs) png(file.path(fig.dir, paste0("legend_combi_rebuildTime2_", labi,".png")),
                  res = 190, width = 2300, height = 700)
par(mfrow = c(2,2), mar = c(2.5,2.5,3,1), oma = c(3,3,0,1))
par(mfrow = c(1,4), mar = c(2.5,2.5,3,1), oma = c(3,3,0,1), cex.axis=1.2)



with(fig.data.list[[1]],{
     plotiamse.tradeoff(mets, c("CMSYnew","t2bmsy"), cross.hcrs = "refFmsy",
                         hcrs = names(set$hcr)[-1], cols = cols,
                        shade = shade["t2bmsy", ],
                        pchs = pchs, ## xlim = c(0,NA),
                         labs = labs,
                         plot.legend = FALSE,
                        uncert.type = "box",
                         connect = conni,
                         cols.connect = cols.conni,
                         ylab = "", xlab = "")
     mtext(spec, 3, 0.5, font = 2)
     ## mtext("A)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
     })
with(fig.data.list[[2]],{
plotiamse.tradeoff(mets, c("CMSYnew","t2bmsy"), cross.hcrs = "refFmsy",
                    hcrs = names(set$hcr)[-1], cols = cols,
                   shade = shade["t2bmsy", ],
                   pchs = pchs, ## xlim = c(0,NA),
                    labs = labs,
                    plot.legend = FALSE,
                    connect = conni,
                   uncert.type = "box",
                    cols.connect = cols.conni,
                    ylab = "", xlab = "")
mtext(spec, 3, 0.5, font = 2)
## mtext("B)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
})
with(fig.data.list[[3]],{
plotiamse.tradeoff(mets, c("CMSYnew","t2bmsy"), cross.hcrs = "refFmsy",
                    hcrs = names(set$hcr)[-1], cols = cols,
                   shade = shade["t2bmsy", ],
                   pchs = pchs, ## xlim = c(0,NA),
                    labs = labs,
                    plot.legend = FALSE,
                    connect = conni,
                   uncert.type = "box",
                    cols.connect = cols.conni,
                    ylab = "", xlab = "")
mtext(spec, 3, 0.5, font = 2)
## mtext("C)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
})
with(fig.data.list[[4]],{
plotiamse.tradeoff(mets, c("CMSYnew","t2bmsy"), cross.hcrs = "refFmsy",
                    hcrs = names(set$hcr)[-1], cols = cols,
                   shade = shade["t2bmsy", ],
                   pchs = pchs, ## xlim = c(0,NA),
                    labs = labs,
                    plot.legend = FALSE,
                   uncert.type = "box",
                    leg.pos = "bottomright", leg.ncol = 1,
                    leg.cex = 0.7,
                    connect = conni,
                    cols.connect = cols.conni,
                    ylab = "", xlab = "")
mtext(spec, 3, 0.5, font = 2)
## mtext("D)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
})
mtext(expression("C/"*C[Ref]), 2, 1, outer = TRUE)
mtext(expression("Rebuilding time"), side = 1, line = 1, outer = TRUE)
if(save.figs) dev.off()



if(save.figs) png(file.path(fig.dir, paste0("combi_tradeOff_", labi,".png")),
                  res = 190, width = 1800, height = 1600)
par(mfrow = c(2,2), mar = c(2.5,2.5,3,1), oma = c(3,3,0,1))
with(fig.data.list[[1]],{
     plotiamse.tradeoff(mets, c("CMSYnew","PBBlimnew"), cross.hcrs = "refFmsy",
                         hcrs = names(set$hcr)[-1], cols = cols,
                         pchs = pchs, ## xlim = c(0,NA),
                         labs = labs,
                         plot.legend = FALSE,
                         connect = conni,
                         cols.connect = cols.conni,
                         ylab = "", xlab = "")
     mtext(spec, 3, 0.5, font = 2)
     ## mtext("A)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
     })
with(fig.data.list[[2]],{
plotiamse.tradeoff(mets, c("CMSYnew","PBBlimnew"), cross.hcrs = "refFmsy",
                    hcrs = names(set$hcr)[-1], cols = cols,
                    pchs = pchs, ## xlim = c(0,NA),
                    labs = labs,
                    plot.legend = FALSE,
                    connect = conni,
                    cols.connect = cols.conni,
                    ylab = "", xlab = "")
mtext(spec, 3, 0.5, font = 2)
## mtext("B)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
})
with(fig.data.list[[3]],{
plotiamse.tradeoff(mets, c("CMSYnew","PBBlimnew"), cross.hcrs = "refFmsy",
                    hcrs = names(set$hcr)[-1], cols = cols,
                    pchs = pchs, ## xlim = c(0,NA),
                    labs = labs,
                    plot.legend = FALSE,
                    connect = conni,
                    cols.connect = cols.conni,
                    ylab = "", xlab = "")
mtext(spec, 3, 0.5, font = 2)
## mtext("C)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
})
with(fig.data.list[[4]],{
plotiamse.tradeoff(mets, c("CMSYnew","PBBlimnew"), cross.hcrs = "refFmsy",
                    hcrs = names(set$hcr)[-1], cols = cols,
                    pchs = pchs, ## xlim = c(0,NA),
                    labs = labs,
                    plot.legend = TRUE,
                    leg.pos = "bottomright", leg.ncol = 2,
                    leg.cex = 0.7,
                    connect = conni,
                    cols.connect = cols.conni,
                    ylab = "", xlab = "")
mtext(spec, 3, 0.5, font = 2)
## mtext("D)", 3, 0.5, adj = -0.05, font = 2, cex = 1)
})
mtext(expression("C/"*C[Ref]), 2, 1, outer = TRUE)
mtext(expression("Rebuilding time"), side = 1, line = 1, outer = TRUE)
if(save.figs) dev.off()






