## Shared helpers
## ---------------------------------------------------------------------------
## build.dat()  - the one definition of the operating model's stock list, used
##                by 02_gen_times.R and 03_condition_oms.R
## colfunc*()   - colour ramps used by the figures
## ---------------------------------------------------------------------------


## Build the stock list for one species under one scenario
## ---------------------------------------------------------------------------
## Returns the `dat` list as check.dat() leaves it, with the effort/CPUE
## settings and the scenario-specific natural mortality applied. It does NOT
## set dat$FM (a placeholder is added, the historic F is conditioned in
## 03_condition_oms.R) and it does not estimate reference levels.
##
## The scenarios that change the operating model:
##   2 / 3    steepness +/- 20%
##   4 / 5    natural mortality +/- 50%
##   8        alternative recruitment deviations (noise only, see 03)
##   12       constant M at age, level from M_gislason_mean_iamse
##   13       longer effort (CPUE) time series
##   14 / 15  Gislason M at age scaled to M_emp_median / M_emp_mean
## Scenarios 6 and 7 change observation noise only, 9-11 and 18-19 the advice
## rule only, so all of those share the baseline operating model.
build.dat <- function(spec, scen, lhp, ny, ns, verbose = TRUE){

    ind.spec <- which(colnames(lhp) == spec)
    if(length(ind.spec) != 1)
        stop("Species '", spec, "' is not a column of the life-history table.")
    getlhp <- function(nm){
        i <- which(lhp[,1] == nm)
        if(length(i) != 1) stop("'", nm, "' is not a row of the life-history table.")
        as.numeric(lhp[i, ind.spec])
    }

    dat <- list()
    dat$stock <- spec
    dat$ny <- ny
    dat$ns <- ns
    dat$amax <- getlhp("Age max")
    dat$age0 <- 0
    dat$SR <- "bevholt"
    dat$h <- getlhp("Steepness_3")
    if(scen == 2) dat$h <- dat$h * 1.2
    if(scen == 3) dat$h <- dat$h * 0.8
    dat$R0 <- getlhp("R0")
    dat$Linf <- getlhp("Linf")
    dat$K <- getlhp("K")
    dat$t0 <- getlhp("T0")
    if(scen == 12){
        dat$M <- getlhp("M_gislason_mean_iamse")
    }else if(scen == 14){
        dat$M <- getlhp("M_emp_median")
    }else if(scen == 15){
        dat$M <- getlhp("M_emp_mean")
    }
    dat$lwa <- getlhp("a") / 1e3  ## in tonnes
    dat$lwb <- getlhp("b")
    dat$Lm50 <- getlhp("Lmat")
    dat$Lm95 <- getlhp("L95")
    dat$fecun <- 1   ## weight-specific fecundity not implemented yet
    dat$q <- 0.05
    dat$Ls50 <- getlhp("SL50")   ## LBSPR
    dat$Ls95 <- getlhp("SL95")

    ## spawning in [0,1] per season, 0 = no spawning
    dat$spawning <- switch(
        as.character(ns),
        "1"  = 1,
        "4"  = switch(spec,
                      SBR = c(1,0,0,0),
                      BRF = c(1,0,0,0),
                      FOR = c(0,0,0,1),
                      RPG = c(0,1,0,0)),
        "12" = switch(spec,
                      SBR = c(rep(1,4),rep(0,8)),
                      BRF = c(rep(1,3),rep(0,8),1),
                      FOR = c(rep(0,10),1,1),
                      RPG = c(0,0,rep(1,4),rep(0,4))),
        stop("No spawning season defined for ns = ", ns))
    if(is.null(dat$spawning))
        stop("No spawning season defined for species '", spec, "'.")

    dat$surveyTimes <- 0.5
    dat$CVlen <- getlhp("cv_len")

    dat <- if(verbose) iamse::check.dat(dat) else
               suppressMessages(iamse::check.dat(dat))

    ## Effort / CPUE
    dat$qE <- 1e3    ## F = qE * E
    dat$nyC <- getlhp("nyC")
    dat$nyE <- if(scen == 13) getlhp("nyE_high") else getlhp("nyE")

    ## Natural mortality
    if(scen == 12){
        ## constant M at age instead of the Gislason default
        dat$Msel <- list(rep(1, dat$asmax))
    }
    if(scen %in% c(14,15)){
        ## scale Gislason's length-based M so that its mean over ages equals
        ## the species-specific empirical M
        dat$M <- dat$M / mean(dat$Msel[[1]])
    }
    if(scen == 4) dat$M <- dat$M * 1.5
    if(scen == 5) dat$M <- dat$M * 0.5

    ## placeholder historic F, overwritten by the conditioning in 03
    m.mean <- mean(sum(dat$M[dat$ny,]) * dat$Msel[[1]])
    dat$FM <- matrix(seq(0.01, 1.5 * m.mean, length.out = dat$ny)/dat$ns,
                     dat$ny, dat$ns)

    return(dat)
}


## Which operating model does a scenario use?
## ---------------------------------------------------------------------------
## Scenarios that change only the advice rule re-use the baseline conditioning.
om.scen <- function(scen) if(scen %in% c(9, 10, 11, 18, 19)) 1L else as.integer(scen)


## Colour ramps
## ---------------------------------------------------------------------------
colfuncBlue <- colorRampPalette(c("#7BAFF3", "#2C65AF"))
colfuncOrange <- colorRampPalette(c("#E8DC3D", "#DFB529"))
colfuncGreen <- colorRampPalette(c("#78D51A", "#529A0A"))
colfuncPurple <- colorRampPalette(c("#E991F6", "#810794"))  ## old light: D559E8  ## old dark: 9E09B5
colfuncGrey <- colorRampPalette(c("#BAB4B4","#504D4D"))
colfuncRed <- colorRampPalette(c("#FC6666", "#9F1212"))
colfuncRed <- colorRampPalette(c("#EF9631", "#D07309"))
colfuncTurquoise <- colorRampPalette(c("#4BE3EE","#0E8F98"))

## Range over finite values only
## ---------------------------------------------------------------------------
## Performance metrics can have undefined confidence intervals (e.g. AAV with
## very few replicates, or a rebuilding time that is never reached), in which
## case range() returns -Inf/Inf and any axis limit built from it is unusable.
frange <- function(x, mult = c(1, 1)){
    x <- as.numeric(unlist(x))
    x <- x[is.finite(x)]
    if(length(x) == 0) return(NULL)   ## NULL = let the plot choose its own
    mult * range(x)
}
