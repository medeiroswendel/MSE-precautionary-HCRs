## Life-history based priors for the surplus-production model
## ---------------------------------------------------------------------------
## Derives the intrinsic growth rate r, steepness h, recruitment variability
## sigR/rho and the generation time G per species with SPMpriors, from the
## growth and maturity parameters in the life-history table.
##
## Output: ../data/spm_priors.csv, read by 05_run_mse.R, which uses the r
## column as the prior mean of logr in the SPiCT assessment inside the HCR.
## Re-run this whenever lhp_v7.csv changes.
##
## Note that the SPiCT assessments in ../data/Full Results/ were fitted with
## priors derived from an OLDER life-history table; those are used as they are
## (scenario 19 in 05_run_mse.R) and are not recomputed here.
## ---------------------------------------------------------------------------
## tobm@aqua.dtu.dk

## remotes::install_github("Henning-Winker/SPMpriors")
require(SPMpriors)

set.seed(123)


## Directories
## ---------------------------
dat.dir <- "../data"


## Life history parameters
## ---------------------------
lhp <- read.csv(file.path(dat.dir, "lhp_v7.csv"))

species <- c("SBR","BRF","FOR","RPG")

## FishBase names, the one input that is not in the life-history table
sciname <- list(SBR = c("Pagellus",    "bogaraveo"),
                BRF = c("Helicolenus", "dactylopterus"),
                FOR = c("Phycis",      "phycis"),
                RPG = c("Pagrus",      "pagrus"))

## CV assumed for the growth and maturity parameters, and the steepness prior
## SPMpriors is asked to start from
cv.traits <- 0.1
h.prior <- c(0.5, 0.7)


## Derive the priors
## ---------------------------
res <- vector("list", length(species))
names(res) <- species
for(spec in species){

    ind.spec <- which(colnames(lhp) == spec)
    getlhp <- function(nm) as.numeric(lhp[which(lhp[,1] == nm), ind.spec])

    stk <- flmvn_traits(Genus = sciname[[spec]][1],
                        Species = sciname[[spec]][2],
                        Loo = c(getlhp("Linf"), cv.traits),
                        K   = c(getlhp("K"),    cv.traits),
                        Lm  = c(getlhp("Lmat"), cv.traits),
                        h   = h.prior,
                        Plot = TRUE)

    mvn <- stk$mvnstk
    cv <- function(x) stats::sd(x) / mean(x)

    res[[spec]] <- data.frame(
        species = spec,
        genus   = sciname[[spec]][1],
        sciname = paste(sciname[[spec]], collapse = " "),
        r       = mean(mvn$r),
        r.cv    = cv(mvn$r),
        h       = mean(mvn$h),
        h.cv    = cv(mvn$h),
        sigR    = mean(mvn$sigR),
        rho     = mean(mvn$rho),
        G       = mean(mvn$G),
        ## projection horizons, for comparison with gen_time* in lhp_v7.csv
        G3      = 3 * mean(mvn$G),
        G4      = 4 * mean(mvn$G),
        Linf    = getlhp("Linf"),
        K       = getlhp("K"),
        Lmat    = getlhp("Lmat"))
}
priors <- do.call(rbind, res)
rownames(priors) <- NULL

## r as used by 05_run_mse.R (rounded to two digits)
priors$r.prior <- round(priors$r, 2)

print(priors, digits = 3)


## Save
## ---------------------------
write.csv(priors, file.path(dat.dir, "spm_priors.csv"), row.names = FALSE)
