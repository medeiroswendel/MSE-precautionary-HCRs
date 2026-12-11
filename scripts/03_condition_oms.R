## Set up and condition the operating models
## ---------------------------------------------------------------------------
## For each species: build the stock list from the life-history table,
## estimate stochastic reference levels, and condition the historic fishing
## mortality on the SPiCT assessment with iamse::condition.on.spict().
##
## Output: ../data/dat_set_scen_<scen>.RData holding, per species,
##   dat   - stock list incl. dat$ref (reference levels)
##   set   - settings incl. set$noise
##   cond  - object of class iamse.cond from condition.on.spict(), holding
##           the conditioned F matrix (cond$FM) and the deviations that go
##           with it (cond$errs).  05_run_mse.R uses these directly instead
##           of re-running the conditioning.
##   leslie - Leslie-matrix growth rate and generation time
##
## Usage:  R CMD BATCH --no-save --args <ny> <ns> <scen> 03_condition_oms.R
## ---------------------------------------------------------------------------
## tobm@aqua.dtu.dk


## Packages
## ---------------------------
## remotes::install_github("tokami/iamse", ref = "condition_spict")
require(iamse)
## remotes::install_github("tokami/spict/spict", ref = "iamse", force = TRUE)
require(spict)
require(RTMB)

source("00_funcs.R")


## Directories
## ---------------------------
dat.dir <- "../data"
fig.dir <- "../figs"
res.dir <- "../res"


## Life history parameters
## -----------------------------
lhp <- read.csv(file.path(dat.dir, "lhp_v7.csv"))

## Generation times of the operating models, written by 02_gen_times.R.
## The projection period is four generation times.
gen.times.file <- file.path(dat.dir, "gen_times.csv")
if(!file.exists(gen.times.file))
    stop("Missing ", gen.times.file, ". Run 02_gen_times.R first.")
gen.times <- read.csv(gen.times.file, stringsAsFactors = FALSE)


## Variables
## -----------------------------
species <- c("SBR","BRF","FOR","RPG")
nspec <- length(species)
## save a pdf with diagnostic graphs per stock
save.pdf <- TRUE
## run on the HPC?
server <- TRUE
## extra (slow) diagnostics: production curves, SPiCT re-fits to simulated data
do.extra <- TRUE
## conditioning: "rw" estimates a full F random walk, "scale" only the level
cond.method <- "rw"
## conditioning target: "bbmsy" or "shape" (see ?condition.on.spict)
cond.target <- "bbmsy"

if(!server){
    ncores <- 5
    ny <- 45          ## historic years
    ns <- 4           ## seasons per year
    scen <- 1
    nrep <- 10
    burnin <- 5e2
    refYearsMSY <- 50
    refYears <- 150
    refN <- 200
    nrep.plus <- 10
    nfprod <- 10
}else{
    ncores <- as.numeric(Sys.getenv('LSB_DJOB_NUMPROC'))
    input <- as.character(commandArgs(TRUE))
    ny <- as.integer(input[1]);   print(ny)
    ns <- as.integer(input[2]);   print(ns)
    scen <- as.integer(input[3]); print(scen)
    nrep <- 50
    burnin <- 1e3
    refYearsMSY <- 100
    refYears <- 5e2
    refN <- 5e2
    nrep.plus <- 5
    nfprod <- 1e3
}

## Seed grid: 04_run_mse.R is submitted once per seed, each job running nrep
## replicates.  Conditioning is done ONCE here for the whole grid, and each MSE
## chunk takes its own slice, so that replicates are independent across chunks.
## This list has to match `seeds` in the Makefile.
seeds.grid <- c(0, 50, 100, 150, 200, 250, 300, 350, 400, 450)

## How many F trajectories to condition; a few extra as a buffer.
nrep.cond <- nrep * length(seeds.grid) + nrep.plus


## Scenarios
## --------------------
##  1 = baseline
##  2 = steepness + 20%
##  3 = steepness - 20%
##  4 = nat mort + 50%
##  5 = nat mort - 50%
##  6 = obs noise + 50%
##  7 = obs noise - 50%
##  8 = alt rec devs
##  9 = baseline + annual advice        (uses the scen 1 data set)
## 10 = baseline + r prior from the OM  (uses the scen 1 data set)
## 11 = baseline + all fractiles        (uses the scen 1 data set)
## 12 = constant M (M_gislason_mean_iamse)
## 13 = longer effort (CPUE) time series
## 14 = scale Gislason M to M_emp_median
## 15 = scale Gislason M to M_emp_mean


if(save.pdf)
    pdf(file.path(fig.dir, paste0("info_plots_scen_",scen,".pdf")),
        width = 13, height = 10)


## SPiCT assessments (stock-specific noise levels and priors)
## -----------------------------
spict.noise <- data.frame(sdb = rep(NA,nspec), sdf = rep(NA,nspec),
                          sdc = rep(NA,nspec), sdi = rep(NA,nspec))
rownames(spict.noise) <- species
fits.spict <- vector("list", nspec)
for(i in 1:nspec){
    spec <- species[i]
    tmp <- load(file.path(dat.dir, "Full Results", spec, "res_SPICT_model7.RData"))
    fit.ori <- get(tmp)
    spict.noise[i,] <- signif(c(
        get.par("logsdb",fit.ori, exp = TRUE)[,2],
        get.par("logsdf",fit.ori, exp = TRUE)[,2],
        get.par("logsdc",fit.ori, exp = TRUE)[,2],
        get.par("logsdi",fit.ori, exp = TRUE)[,2]),2)
    fits.spict[[i]] <- fit.ori
}
print(spict.noise)


## Loop over all species
## -----------------------------
dataList <- vector("list", nspec)
for(speci in 1:nspec){

    spec <- species[speci]
    print(spec)
    ind.spec <- which(colnames(lhp) == spec)
    getlhp <- function(nm) as.numeric(lhp[which(lhp[,1] == nm), ind.spec])

    fit.ori <- fits.spict[[speci]]
    r.prior <- exp(fit.ori$inp$priors$logr[1])
    bkfrac.prior <- exp(fit.ori$inp$priors$logbkfrac[1])


    ## Settings
    ## -----------------------------
    set <- check.set()
    set$nrep <- nrep
    set$nyhist <- ny
    set$burnin <- burnin
    set$refMethod <- "median"
    set$refYearsMSY <- refYearsMSY
    set$refYears <- refYears
    set$refN <- refN
    set$seed <- 1
    ## required by condition.on.spict(): ESB has to be an end-of-year quantity
    set$recordLast <- 1
    ## projection period = 4 generation times of THIS operating model
    indg <- which(gen.times$species == spec & gen.times$scen == om.scen(scen))
    if(length(indg) != 1)
        stop("No generation time for ", spec, " under scenario ",
             om.scen(scen), " in ", gen.times.file, ". Re-run 02_gen_times.R.")
    if(gen.times$ny[indg] != ny || gen.times$ns[indg] != ns)
        stop(gen.times.file, " was written for ny = ", gen.times$ny[indg],
             ", ns = ", gen.times$ns[indg], " but this run uses ny = ", ny,
             ", ns = ", ns, ". Re-run 02_gen_times.R with matching settings.")
    set$nysim <- gen.times$gen_time_4[indg]


    ## Noise
    ## -----------------------------
    ## c(sd, autocorrelation, bias correction)
    base.sd.c <- getlhp("sdc")
    base.sd.e <- getlhp("sde")
    base.sd.i <- getlhp("sdi")
    sd.c <- base.sd.c
    sd.e <- base.sd.e
    sd.i <- base.sd.i
    if(scen == 6){
        sd.i <- 0.3 * 1.5
        sd.c <- base.sd.c * 1.5
        sd.e <- base.sd.e * 1.5
    }
    if(scen == 7){
        sd.i <- 0.3 * 0.5
        sd.c <- base.sd.c * 0.5
        sd.e <- base.sd.e * 0.5
    }

    ## between replicates
    set$noise$rep$H  <- c(0,0,1)
    set$noise$rep$M  <- c(0,0,1)
    set$noise$rep$R0 <- c(0,0,1)

    ## over time
    if(scen == 8){
        sd.r <- getlhp("SigR_2")
        rho.r <- getlhp("Rho_2")
    }else{
        sd.r <- getlhp("SigR_1")
        rho.r <- getlhp("Rho_1")
    }
    set$noise$time$R <- c(sd.r,rho.r,1)
    set$noise$time$I <- c(sd.i,0,1)
    set$noise$time$E <- c(sd.e,0,1)
    set$noise$time$C <- c(sd.c,0,1)
    ## The historic F is conditioned on the assessment below, so no process
    ## noise is added on top of it.
    set$noise$time$F <- c(0,0,1)


    ## Stock list
    ## -----------------------------
    ## build.dat() (00_funcs.R) is the single definition of the operating
    ## model's stock list and applies the scenario-specific steepness,
    ## natural mortality and effort settings. 02_gen_times.R uses the same
    ## function, so the generation times above belong to exactly this stock.
    dat <- build.dat(spec, scen, lhp, ny = ny, ns = ns)
    set$surveyBeforeRec <- FALSE

    plot.new()
    legend("center", legend = dat$stock, pch = NA, bty = "n", cex = 2)

    print(paste0("nyC: ", dat$nyC, ", nyE: ", dat$nyE))

    ## average annual M over all ages
    m.mean <- mean(sum(dat$M[dat$ny,]) * dat$Msel[[1]])
    print(paste0("m_mean: ", round(m.mean,2),
                 ", m_mean (age > 1): ",
                 round(mean(sum(dat$M[dat$ny,]) * dat$Msel[[1]][-(1:2)]),2),
                 ", M in lhp: ", getlhp("M")))

    plot(dat$Msel[[1]], ylim = c(0,3), ylab = "Rel. M at age", xlab = "Age")
    abline(h = mean(dat$Msel[[1]]))


    ## Biology plots
    ## -----------------------------
    par(mfrow = c(1,2), mar = c(5,5,2,2), oma = c(0,0,0,0))
    plot(as.vector(t(dat$ages)), dat$sel[[1]], ty='l', lwd = 2,
         xlab = "Age", ylab = "Rel. pattern")
    lines(as.vector(t(dat$ages)), dat$mat, lwd = 2, col=2)
    plot(as.vector(t(dat$ages)), dat$Msel[[1]], ty='l', lwd = 2, col=4,
         xlab = "Age", ylab = "Nat mort")
    legend("topright", legend = c("Selectivity","Maturity","Nat mort"),
           col = c(1,2,4), lwd = 2, bg = "white")

    par(mfrow = c(1,1), mar = c(5,5,2,2), oma = c(0,0,0,0))
    matplot(dat$mids, t(dat$plba), ty='l',
            xlab = "Length [mm]", ylab = "Density")

    ## age composition without fishing
    dat.tmp <- dat
    dat.tmp$FM <- array(0, dim = dim(dat.tmp$FM))
    plot(initpop(dat.tmp, set)$lastNAA, ty='l',
         xlab = "Age class", ylab = "N (unfished)")


    ## Leslie matrix growth rate and generation time
    ## -----------------------------
    leslie.res <- get.leslie.r(dat)
    print(paste0("leslie r: ", signif(leslie.res$r,3),
                 ", GenTime: ", round(leslie.res$gt),
                 ", 4*GenTime: ", round(4 * leslie.res$gt),
                 ", set$nysim: ", set$nysim))

    while(!par('page')) plot.new()


    ## Reference levels
    ## -----------------------------
    t1 <- Sys.time()
    set$errs <- list()
    dat <- est.ref.levels.stochastic(dat, set, fmax = 10, ncores = ncores,
                                     plot = TRUE, get.final = TRUE)
    print(Sys.time() - t1)
    print(dat$ref[1,])

    ## Blim.  0.2*B0 ignores the shape of the production curve; 05_analyse.R
    ## explores 0.3*Bmsy as an alternative.
    dat$refdist$Blim <- 0.2 * dat$refdist$B0
    dat$ref$Blim <- 0.2 * dat$ref$B0
    hist(dat$refdist$Blim, main = "Blim = 0.2 * B0")

    ## OM vs SPiCT reference levels
    print(paste0("MSY_om = ", round(dat$ref$MSY[1]),
                 " vs MSY_spict = ",
                 round(get.par("logMSY", fit.ori, exp = TRUE)[,2])))
    print(paste0("Fmsy_om = ", round(dat$ref$Fmsy[1],2),
                 " vs Fmsy_spict = ",
                 round(get.par("logFmsy", fit.ori, exp = TRUE)[,2],2)))

    while(!par('page')) plot.new()


    ## Condition the historic F on the SPiCT assessment
    ## -----------------------------
    ## check.spict.dat() verifies everything the conditioning assumes (annual
    ## catches, dat$ny <= assessment years, annual dimensions in dat,
    ## reference levels present, set$recordLast == 1).
    check.spict.dat(dat, set, fit.ori)

    set$errs <- list()
    cond <- condition.on.spict(dat, set, fit.ori,
                               nrep = nrep.cond,
                               method = cond.method,
                               target = cond.target,
                               verbose = TRUE)
    print(cond)

    ## Six-panel diagnostic.  The catch panel is the informative one: catch is
    ## not part of the objective, so it shows how far the age-structured
    ## production is from the assessment's surplus-production curve.  So does
    ## cond$bmsy.frac.
    plotiamse.conditioning(cond)

    if(!all(cond$conv$converged))
        warning("Not all conditioning replicates converged for ", spec, ": ",
                sum(!cond$conv$converged), " of ", nrep.cond)
    if(sum(cond$conv$converged) < nrep * length(seeds.grid))
        stop("Fewer converged F trajectories (", sum(cond$conv$converged),
             ") than the ", nrep * length(seeds.grid),
             " needed for the whole seed grid for ", spec, ".")

    while(!par('page')) plot.new()


    ## Extra diagnostics (not needed downstream)
    ## -----------------------------
    if(do.extra){

        ## Production curve
        prodi <- est.productivity.stochastic(dat, set = set, fmax = 10,
                                             nf = nfprod)
        abline(h = 0, col = "grey60")

        ## Does SPiCT recover the conditioned OM?  Simulate observations from a
        ## few conditioned replicates and re-fit.
        make.inp <- function(pop){
            ny <- length(pop$obs$obsC)
            nyE <- length(pop$obs$obsE)
            inp <- list(obsC = pop$obs$obsC,
                        timeC = pop$obs$timeC,
                        obsI = pop$obs$obsC[(ny - nyE + 1):ny] / pop$obs$obsE,
                        timeI = pop$obs$timeE + 0.5,
                        dteuler = 1/4)
            inp <- spict::check.inp(inp)
            sd <- 0.5
            inp$priors$logalpha  <- c(0,0,0)
            inp$priors$logbeta   <- c(0,0,0)
            inp$priors$logn      <- c(log(2)-sd^2/2, sd, 1)
            inp$priors$logbkfrac <- c(log(bkfrac.prior)-sd^2/2, sd, 1)
            inp$priors$logr      <- c(log(r.prior)-sd^2/2, sd, 1)
            inp$priors$logsdc    <- c(log(0.2)-sd^2/2, sd, 1)
            inp$priors$logsdb    <- c(log(0.1)-sd^2/2, sd, 1)
            inp
        }

        nfit <- min(10, nrep.cond)
        inps <- reps <- vector("list", nfit)
        for(ii in 1:nfit){
            dati <- dat
            dati$FM <- matrix(cond$FM[ii,]/dat$ns, dat$ny, dat$ns)
            seti <- set
            seti$errs <- list(time = cond$errs$time[[ii]],
                              rep  = cond$errs$rep[[ii]])
            pop <- initpop(dati, seti)
            inp <- make.inp(pop)
            inps[[ii]] <- inp
            fit <- try(spict::fit.spict(inp), silent = TRUE)
            if(!inherits(fit, "try-error")){
                ind <- fit$inp$indest
                reps[[ii]] <- list(time = fit$inp$time[ind],
                                   f = get.par("logF", fit, exp = TRUE)[ind,2],
                                   ffmsy = get.par("logFFmsy", fit, exp = TRUE)[ind,2],
                                   b = get.par("logB", fit, exp = TRUE)[ind,2],
                                   bbmsy = get.par("logBBmsy", fit, exp = TRUE)[ind,2])
            }
        }
        reps <- reps[!sapply(reps, is.null)]

        ## simulated observations
        par(mfrow = c(1,2))
        xr <- range(unlist(lapply(inps, function(x) c(x$timeC, x$timeI))))
        plot(1, 1, ty = "n", xlim = xr, xlab = "Year", ylab = "Catch",
             ylim = range(unlist(lapply(inps, function(x) x$obsC))))
        for(ii in seq_along(inps)) points(inps[[ii]]$timeC, inps[[ii]]$obsC,
                                          col = ii, ty = "b")
        plot(1, 1, ty = "n", xlim = xr, xlab = "Year", ylab = "CPUE",
             ylim = range(unlist(lapply(inps, function(x) unlist(x$obsI)))))
        for(ii in seq_along(inps)) points(unlist(inps[[ii]]$timeI),
                                          unlist(inps[[ii]]$obsI),
                                          col = ii, ty = "b")

        ## re-estimated status
        if(length(reps) > 0){
            par(mfrow = c(2,2))
            for(nm in c("f","ffmsy","b","bbmsy")){
                plot(1, 1, ty = "n", ylab = nm, xlab = "Year",
                     xlim = range(unlist(lapply(reps, function(x) x$time))),
                     ylim = range(unlist(lapply(reps, function(x) x[[nm]]))))
                for(ii in seq_along(reps)) points(reps[[ii]]$time, reps[[ii]][[nm]],
                                                  col = ii)
                if(nm == "bbmsy") abline(h = 0.3)
            }
            tmp <- sapply(reps, function(x) mean(tail(x$bbmsy,10) < 0.3))
            tmpi <- prop.test(sum(tmp), n = length(tmp), conf.level = 0.95,
                              correct = FALSE)
            print(round(c(tmpi$conf.int[1], mean(tmp), tmpi$conf.int[2]), 3))
        }

        plot(fit.ori)

        ## Consistency check: simulating at Fmsy should land on Bmsy
        set.seed(123)
        dati <- dat
        dati$FM <- matrix(dat$ref$Fmsy[1]/dat$ns, dat$ny, dat$ns)
        tsbs <- NULL
        for(repi in 1:50) tsbs <- rbind(tsbs, initpop(dati, set)$TSBfinal)

        par(mfrow = c(1,1))
        timi <- seq(1, dat$ny*dat$ns, length = dat$ny)
        plot(seq_len(dat$ny*dat$ns), dat$ref$Bmsy,
             ylim = c(0.6,1.4) * range(dat$ref$Bmsy), type = "n",
             ylab = "Biomass", xlab = "")
        polygon(c(timi,rev(timi)),
                c(apply(tsbs,2,quantile,prob = 0.025),
                  rev(apply(tsbs,2,quantile,prob = 0.975))),
                border = NA, col = adjustcolor("dodgerblue2",0.2))
        lines(timi, apply(tsbs,2,quantile,prob = 0.5), lwd = 3, col = "dodgerblue2")
        lines(seq_len(dat$ny*dat$ns), dat$ref$Bmsy, col = 1, type = "b")
        legend("topright", legend = c("Bmsy", "B_Fmsy"),
               lwd = 2, col = c(1,4), pch = c(1,NA))

        ## Short reference MSE: no fishing vs fishing at the true Fmsy
        seti <- set
        seti$errs <- cond$errs
        seti$nysim <- 200
        seti$nrep <- min(20, nrep.cond)
        seti$seed <- 1234
        ids <- c(def.hcr.ref(set. = seti),
                 def.hcr.ref(consF = "fmsy", set. = seti))
        seti$hcr <- setNames(ids, ids)
        resMSE <- run.mse(dat, seti, cond$FM, ncores = 1, verbose = FALSE)

        par(mfrow = c(3,1))
        plotiamse.f(dat, seti, resMSE)
        plotiamse.b(dat, seti, resMSE)
        plotiamse.cw(dat, seti, resMSE)
    }


    ## Collect
    ## -----------------------------
    dataList[[speci]] <- list(dat = dat,
                              set = set,
                              cond = cond,
                              seeds.grid = seeds.grid,
                              leslie = leslie.res)
}
names(dataList) <- species


if(save.pdf) dev.off()


## Save
## -----------------------------
save(dataList,
     file = file.path(dat.dir, paste0("dat_set_scen_",scen,".RData")))
