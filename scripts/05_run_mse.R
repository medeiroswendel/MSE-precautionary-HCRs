## Run the MSE
## ---------------------------------------------------------------------------
## Loads the conditioned operating models written by 03_condition_oms.R,
## defines the harvest control rules and runs the projections.
##
## The historic fishing mortality and the deviations that go with it come
## straight out of the conditioning (dataList[[spec]]$cond) - the conditioning
## is NOT repeated here.
##
## Usage:  R CMD BATCH --no-save --args <nrep> <scen> <spec> <seed> 05_run_mse.R
##
## Replicates are split over several jobs by <seed>; 06_analyse.R merges the
## chunks with combine.resMSE().
## ---------------------------------------------------------------------------
## tobm@aqua.dtu.dk


## Packages
## ---------------------------
## remotes::install_github("tokami/iamse", ref = "condition_spict")
require(iamse)
## remotes::install_github("tokami/spict/spict", ref = "iamse", force = TRUE)
require(spict)
require(RTMB)
require(future)
require(future.apply)

source("00_funcs.R")


## Directories
## ---------------------------
dat.dir <- "../data"
fig.dir <- "../figs"
res.dir <- "../res"


## Variables
## -----------------------------
dbg <- 0        ## > 0 for debugging (serial, short projection)
server <- TRUE

if(!server){
    nrep <- 5
    scen <- 1
    spec.sel <- 3
    ncores <- 5
    seedi <- 100   ## offset the seed when splitting nrep over several jobs
}else{
    ncores <- as.numeric(Sys.getenv('LSB_DJOB_NUMPROC'))
    ncores <- ifelse(ncores > 2, ncores - 2, ncores)  ## leave room for memory
    input <- as.character(commandArgs(TRUE))
    nrep <- as.integer(input[1]);     print(nrep)
    scen <- as.integer(input[2]);     print(scen)
    spec.sel <- as.integer(input[3]); print(spec.sel)
    seedi <- as.integer(input[4]);    print(seedi)
    res.dir <- "/work3/tobm/wendell"
}

Sys.setenv(OMP_NUM_THREADS = "1")

species <- c("SBR","BRF","FOR","RPG")[spec.sel]
nspec <- length(species)


## Data
## ----------------
## Scenarios that differ only in the advice rule re-use the baseline
## conditioning, see om.scen() in 00_funcs.R.
scen.dat <- om.scen(scen)
load(file.path(dat.dir, paste0("dat_set_scen_",scen.dat,".RData")))


## SPiCT assessments (for the bkfrac prior, and the r prior of scenario 19)
## -----------------------------
fits.spict <- vector("list", nspec)
for(i in 1:nspec){
    tmp <- load(file.path(dat.dir, "Full Results", species[i],
                          "res_SPICT_model7.RData"))
    fits.spict[[i]] <- get(tmp)
}


## Life-history based r priors, written by 01_lh_priors.R
## -----------------------------
spm.priors.file <- file.path(dat.dir, "spm_priors.csv")
if(!file.exists(spm.priors.file))
    stop("Missing ", spm.priors.file, ". Run 01_lh_priors.R first.")
spm.priors <- read.csv(spm.priors.file, stringsAsFactors = FALSE)


for(speci in 1:nspec){

    spec <- species[speci]
    print(spec)
    indi <- which(names(dataList) == spec)
    dat <- dataList[[indi]]$dat
    set <- dataList[[indi]]$set
    cond <- dataList[[indi]]$cond
    if(is.null(cond))
        stop("No conditioning stored for ", spec,
             ". Re-run 03_condition_oms.R for scenario ", scen.dat, ".")


    ## Priors for the SPiCT assessment inside the HCR
    ## -------------------
    if(scen == 10){
        ## r implied by the operating model itself
        r.prior <- round(get.leslie.r(dat)$r, 2)
    }else if(scen == 18){
        ## Thorson et al. 2019, taken from the paper - not derived here
        r.prior <- switch(spec, SBR = 0.46, BRF = 0.15, FOR = 0.21, RPG = 0.46)
    }else if(scen == 19){
        ## SPMpriors with the old life-history parameters (as in paper 2)
        r.prior <- round(exp(fits.spict[[speci]]$inp$priors$logr[1]), 2)
    }else{
        ## SPMpriors with the updated life-history parameters, from
        ## 01_lh_priors.R
        indp <- which(spm.priors$species == spec)
        if(length(indp) != 1)
            stop("No r prior for ", spec, " in ", spm.priors.file,
                 ". Re-run 01_lh_priors.R.")
        r.prior <- spm.priors$r.prior[indp]
    }
    bkfrac.prior <- round(exp(fits.spict[[speci]]$inp$priors$logbkfrac[1]), 2)
    print(paste0("r.prior: ", r.prior, ", bkfrac.prior: ", bkfrac.prior))


    ## MSE settings
    ## -------------------
    set$nrep <- nrep
    set$seed <- seedi
    nysim <- set$nysim
    set$assessmentIntYear <- 1
    set$assessmentInterval <- ifelse(scen == 9, 1, 2)
    set$assessmentTiming <- 1
    print(paste0("nysim: ", nysim, ", assInt: ", set$assessmentInterval))


    ## Conditioned historic fishing mortality
    ## -------------------
    ## 03_condition_oms.R conditioned nrep x length(seeds.grid) trajectories in
    ## one go; this job takes the slice belonging to its seed, so that the
    ## chunks 05_analyse.R merges hold independent historic replicates.
    seeds.grid <- dataList[[indi]]$seeds.grid
    chunk <- match(seedi, seeds.grid)
    if(is.na(chunk))
        stop("seed ", seedi, " is not in the seed grid the conditioning was ",
             "run for (", paste(seeds.grid, collapse = ", "), ").")
    idx <- (chunk - 1) * nrep + seq_len(nrep)
    if(max(idx) > nrow(cond$FM))
        stop("Need conditioned trajectories ", min(idx), "-", max(idx),
             " for ", spec, " but only ", nrow(cond$FM), " are available. ",
             "Re-run 03_condition_oms.R with this nrep and seed grid.")

    ## Already conditioned on the assessment, so no F process noise on top.
    set$noise$time$F <- c(0,0,1)
    fest <- cond$FM[idx, , drop = FALSE]
    set$errs <- list(time = cond$errs$time[idx],
                     rep  = cond$errs$rep[idx])


    ## Reference OM-HCRs
    ## -------------------
    ids.ref <- c(def.hcr.ref(set. = set),                 ## "noF"
                 def.hcr.ref(consF = "fmsy", set. = set)) ## "refFmsy"
    ## constant catch, used when the SPiCT assessment inside an HCR fails.
    ## Has to exist before def.hcr.spict.ices() is called.
    def.hcr.conscat(assessmentInterval = set$assessmentInterval, set. = set)


    ## HCRs under study
    ## -------------------
    ## Full grid: catch fractile x B_trigger x Blim rule.  Scenario 11 runs
    ## every catch fractile, the other scenarios a subset.
    fracs <- if(scen == 11) c(NA, 0.30, 0.25, 0.20, 0.15, 0.10, 0.05)
             else           c(NA, 0.25, 0.15, 0.05)
    grid <- expand.grid(frac.c = fracs, bmsy = c(FALSE, TRUE),
                        noBlim = c(FALSE, TRUE),
                        stringsAsFactors = FALSE)

    sd.prior <- 0.5
    ids.hcr <- character(nrow(grid))
    for(i in seq_len(nrow(grid))){
        g <- grid[i,]
        ## NA = the ICES default catch fractile (0.35)
        id <- paste0("spict-ICES",
                     if(is.na(g$frac.c)) "" else sprintf("-%02d", g$frac.c * 100),
                     if(g$bmsy) "-bmsy" else "",
                     if(g$noBlim) "-noBlim" else "")
        ids.hcr[i] <- def.hcr.spict.ices(
            id = id,
            fractiles = list(catch = if(is.na(g$frac.c)) 0.35 else g$frac.c,
                             ffmsy = 0.5, bbmsy = 0.5),
            breakpointB = c(0, if(g$bmsy) 1 else 0.5),
            evalBlim = !g$noBlim,
            priorlogr      = c(log(r.prior), sd.prior, 1),
            priorlogbkfrac = c(log(bkfrac.prior), sd.prior, 1),
            assessmentInterval = set$assessmentInterval,
            manstartdY = set$assessmentIntYear,
            set. = set,
            dbg = dbg)
    }
    if(anyDuplicated(ids.hcr)) stop("Duplicated HCR ids: check the grid.")

    ## run.mse() takes a character vector: the values name the results, the
    ## names are what gets exported to the parallel workers.
    ids <- c(ids.ref, ids.hcr)
    set$hcr <- setNames(ids, ids)
    print(set$hcr)


    ## MSE
    ## -------------------
    if(dbg > 0){
        set$nysim <- 15
        resMSE <- run.mse(dat, set, fest, ncores = 1, verbose = TRUE)
    }else{
        resMSE <- run.mse(dat, set, fest, ncores = ncores, verbose = TRUE)
    }


    ## Save
    ## -------------------
    save(resMSE, set,
         file = file.path(res.dir,
                          paste0("resMSE_spec_", spec,
                                 "_nrep_", nrep,
                                 "_nysim_", nysim,
                                 "_scen_", scen,
                                 "_seedi_", seedi,
                                 ".RData")))
}
