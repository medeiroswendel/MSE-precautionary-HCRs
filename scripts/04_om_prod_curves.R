## Production curves of the conditioned operating models
## ---------------------------------------------------------------------------
## Diagnostic: where does ESBmsy/ESB0 (and Bmsy/B0) sit in the age-structured
## operating model, and how does that compare with Bmsy/K of the SPiCT
## assessment it was conditioned on?  A large difference means B/Bmsy is not a
## common currency between the two models, so matching it in
## condition.on.spict() transfers the assessment's perceived status rather than
## its biomass (see target = "shape" in ?condition.on.spict).
##
## Outputs, per scenario:
##   ../figs/prod_curves_esb_scen_<scen>.png
##   ../figs/prod_curves_tsb_scen_<scen>.png
##   ../res/prod_curves_scen_<scen>.RData   curves + summary, for replotting
## and, rebuilt from every per-scenario file present:
##   ../data/prod_curves.csv                one row per scenario x species
##
## Usage:  R CMD BATCH --no-save --args <scen> 04_om_prod_curves.R
##         <scen> may be a single scenario or "all" (every dat_set_scen_*
##         file that exists). Defaults to "all" when run without arguments.
## ---------------------------------------------------------------------------
## tobm@aqua.dtu.dk


## Packages
## ---------------------------
## remotes::install_github("tokami/iamse", ref = "condition_spict")
require(iamse)

source("00_funcs.R")


## Directories
## ---------------------------
dat.dir <- "../data"
fig.dir <- "../figs"
res.dir <- "../res"


## Variables
## -----------------------------
## run on the HPC?
server <- TRUE
## also compute the stochastic production curve? (slow: nf x set$nrep runs)
do.stoch <- FALSE

if(!server){
    ncores <- 4
    ny.prod <- 100     ## years each constant-F run is projected for
    nf <- 2e2          ## number of F levels along the curve
    scen.arg <- "all"
}else{
    ncores <- as.numeric(Sys.getenv('LSB_DJOB_NUMPROC'))
    if(!is.finite(ncores) || ncores < 1) ncores <- 1
    ny.prod <- 100
    nf <- 1e3
    input <- as.character(commandArgs(TRUE))
    scen.arg <- if(length(input) >= 1 && nzchar(input[1])) input[1] else "all"
}
## Highest (absolute) fishing mortality explored. est.productivity() spaces
## the F grid linearly over [0, fmax], so a large fmax spends most of the nf
## runs on low-biomass states; raise nf rather than lowering fmax if the curve
## looks coarse around the peak.
fmax <- 5
print(paste0("scen: ", scen.arg, ", ncores: ", ncores))


## Which scenarios to do
## -----------------------------
avail <- sort(as.integer(sub(".*dat_set_scen_([0-9]+)\\.RData$", "\\1",
                             dir(dat.dir, pattern = "^dat_set_scen_[0-9]+\\.RData$"))))
if(length(avail) == 0)
    stop("No dat_set_scen_*.RData in ", dat.dir, ". Run 03_condition_oms.R first.")
if(identical(tolower(scen.arg), "all")){
    scens <- avail
}else{
    scens <- as.integer(scen.arg)
    if(is.na(scens)) stop("Could not read '", scen.arg, "' as a scenario number.")
    if(!scens %in% avail)
        stop("No dat_set_scen_", scens, ".RData in ", dat.dir,
             ". Available: ", paste(avail, collapse = ", "), ".")
}
print(paste0("scenarios: ", paste(scens, collapse = ", ")))


## Plot one panel per stock
## -----------------------------
plot.prod <- function(curves, summ, bvar = c("ESB","TSB")){

    bvar <- match.arg(bvar)
    rlab <- if(bvar == "ESB")
                bquote(ESB[MSY]*"/"*ESB[0]) else bquote(B[MSY]*"/"*B[0])
    rcol <- if(bvar == "ESB") "esbmsy_esb0" else "bmsy_b0"
    mcol <- if(bvar == "ESB") "ESBmsy" else "Bmsy"

    par(mfrow = grDevices::n2mfrow(length(curves)),
        mar = c(3,3,1,1), oma = c(2,2,0,0))
    for(i in seq_along(curves)){
        d <- curves[[i]]
        d <- d[d$SP > 0, ]
        if(nrow(d) < 2){
            plot.new()
            legend("center", legend = paste0(names(curves)[i], ": no positive SP"),
                   bty = "n")
            next
        }
        b <- d[[bvar]]
        plot(1, 1, ty = "n", xlim = c(0, max(b)), ylim = c(0, max(d$SP)),
             xlab = "", ylab = "")
        lines(b, d$SP, ty = "b", col = i, lwd = 2)
        ## Drop a line onto the x axis at Bmsy. Take Bmsy from dat$ref rather
        ## than from the peak of the sampled curve: the F grid is linear in F,
        ## so it is coarse around the peak, and the reference levels are the
        ## authoritative value. Label relative to the panel, not at a fixed
        ## height, so that it lands correctly whatever the scale of SP.
        bmsy <- summ[[mcol]][i]
        spmsy <- stats::approx(b, d$SP, xout = bmsy, rule = 2)$y
        segments(bmsy, par("usr")[3], bmsy, spmsy, lwd = 1, lty = 3, col = i)
        text(bmsy, 0.05 * max(d$SP),
             bquote(.(rlab)*"="*.(round(summ[[rcol]][i], 2))),
             cex = 0.9, col = i, pos = 4)
        ## the same ratio as the assessment sees it, when available
        if(is.finite(summ$spict_bmsy_k[i]))
            text(bmsy, 0.14 * max(d$SP),
                 bquote("SPiCT "*B[MSY]*"/K="*.(round(summ$spict_bmsy_k[i], 2))),
                 cex = 0.8, col = "grey40", pos = 4)
        legend("topright", legend = names(curves)[i], bty = "n")
    }
    mtext(if(bvar == "ESB") "Exploitable stock biomass" else "Total stock biomass",
          1, 0, outer = TRUE)
    mtext("Surplus production", 2, 0, outer = TRUE)
}


## Loop over scenarios
## -----------------------------
for(scen in scens){

    print(paste0("=== scenario ", scen))
    load(file.path(dat.dir, paste0("dat_set_scen_", scen, ".RData")))

    nspec <- length(dataList)
    curves <- stoch <- vector("list", nspec)
    names(curves) <- names(stoch) <- names(dataList)
    summ <- NULL

    for(i in seq_len(nspec)){

        spec <- names(dataList)[i]
        print(spec)
        dat <- dataList[[i]]$dat
        set <- dataList[[i]]$set
        cond <- dataList[[i]]$cond

        ## deterministic production curve
        t1 <- Sys.time()
        prod <- est.productivity(dat, set, ny = ny.prod, fmax = fmax,
                                 nf = nf, plot = FALSE)
        print(Sys.time() - t1)
        if(length(prod$ests) > 1)
            warning("The operating model of ", spec, " is time-variant; ",
                    "using the first of ", length(prod$ests), " production curves.")
        curves[[i]] <- prod$ests[[1]]

        ## stochastic production curve (optional, slow)
        if(do.stoch){
            set$errs <- list()
            stoch[[i]] <- est.productivity.stochastic(dat, set, fmax = fmax,
                                                      nf = nf,
                                                      prob = c(0.1, 0.9),
                                                      ncores = ncores,
                                                      plot = FALSE)
        }

        ## Bmsy relative to the unfished level, in both models
        r <- dat$ref
        summ <- rbind(summ, data.frame(
            scen = scen,
            species = spec,
            esbmsy_esb0 = r$ESBmsy[1] / r$ESB0[1],
            bmsy_b0     = r$Bmsy[1]   / r$B0[1],
            ## the same quantity as the SPiCT assessment sees it, stored by
            ## condition.on.spict() as cond$bmsy.frac
            spict_bmsy_k = if(!is.null(cond)) cond$bmsy.frac[["spict"]] else NA_real_,
            MSY = r$MSY[1], Fmsy = r$Fmsy[1],
            ESBmsy = r$ESBmsy[1], ESB0 = r$ESB0[1],
            Bmsy = r$Bmsy[1], B0 = r$B0[1],
            ## biomass at which surplus production is half of MSY, one of the
            ## production-curve based Blim definitions
            Blim_halfMSY = prod$blims[1],
            Blim_used = if(!is.null(r$Blim)) r$Blim[1] else NA_real_))
    }
    rownames(summ) <- NULL

    print(summ[, c("scen","species","esbmsy_esb0","bmsy_b0","spict_bmsy_k",
                   "Blim_halfMSY","Blim_used")], digits = 3)

    ## Save the curves so that the figures can be redrawn without recomputing
    save(curves, summ, stoch,
         file = file.path(res.dir, paste0("prod_curves_scen_", scen, ".RData")))

    ## Figures
    png(file.path(fig.dir, paste0("prod_curves_esb_scen_", scen, ".png")),
        res = 150, width = 1200, height = 1000)
    plot.prod(curves, summ, "ESB")
    dev.off()

    png(file.path(fig.dir, paste0("prod_curves_tsb_scen_", scen, ".png")),
        res = 150, width = 1200, height = 1000)
    plot.prod(curves, summ, "TSB")
    dev.off()
}


## Combined summary over every scenario computed so far
## -----------------------------
## Rebuilt from the per-scenario files, so that it fills in as jobs finish.
files <- dir(res.dir, pattern = "^prod_curves_scen_[0-9]+\\.RData$",
             full.names = TRUE)
allsumm <- NULL
for(f in files){
    e <- new.env()
    load(f, envir = e)
    allsumm <- rbind(allsumm, e$summ)
}
if(!is.null(allsumm)){
    allsumm <- allsumm[order(allsumm$scen, allsumm$species), ]
    rownames(allsumm) <- NULL
    write.csv(allsumm, file.path(dat.dir, "prod_curves.csv"), row.names = FALSE)
    print(paste0("Wrote ", file.path(dat.dir, "prod_curves.csv"), " with ",
                 nrow(allsumm), " rows (scenarios ",
                 paste(sort(unique(allsumm$scen)), collapse = ", "), ")."))
}
