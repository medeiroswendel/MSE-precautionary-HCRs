## Generation times of the operating models
## ---------------------------------------------------------------------------
## Computes the generation time of every species under every scenario that has
## its own operating model, and writes them to ../data/gen_times.csv.
##
## Output: ../data/gen_times.csv, read by 03_condition_oms.R (projection
## length, set$nysim = 4 generation times) and 06_analyse.R (rebuilding times).
##
## Usage:  Rscript 02_gen_times.R      (cheap, no fitting involved)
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


## Variables
## -----------------------------
lhp <- read.csv(file.path(dat.dir, "lhp_v7.csv"))

species <- c("SBR","BRF","FOR","RPG")

## historic years and seasons per year: has to match 03_condition_oms.R.
## Neither affects the generation time much, but ns changes the age grid.
ny <- 45
ns <- 4

## Every scenario that 03_condition_oms.R is run for, i.e. every scenario that
## gets its own dat_set_scen_*.RData - this list has to match `scens` in the
## Makefile. Scenarios 6 and 7 change observation noise only, so their
## generation time equals the baseline; they are included so that the lookup in
## 03_condition_oms.R finds a row for them.
## Scenarios 9-11 and 18-19 re-use the baseline conditioning, see om.scen().
scens <- c(1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 15)


## Compute
## -----------------------------
res <- NULL
for(scen in scens){
    for(spec in species){

        dat <- build.dat(spec, scen, lhp, ny = ny, ns = ns, verbose = FALSE)
        le <- get.leslie.r(dat)

        res <- rbind(res, data.frame(
            scen      = scen,
            species   = spec,
            gen_time  = round(le$gt),
            gen_time_2 = round(2 * le$gt),
            gen_time_3 = round(3 * le$gt),
            gen_time_4 = round(4 * le$gt),
            gt_exact  = le$gt,
            leslie_r  = le$r,
            ## context, so that a surprising generation time can be traced
            M_mean    = mean(sum(dat$M[dat$ny,]) * dat$Msel[[1]]),
            amax      = dat$amax,
            amat      = log(1 - dat$Lm50/dat$Linf) / -dat$K +
                        ifelse(is.na(dat$t0), 0, dat$t0),
            h         = dat$h,
            ny        = ny,
            ns        = ns))
    }
}
res <- res[order(res$scen, match(res$species, species)), ]
rownames(res) <- NULL

print(res[, c("scen","species","gen_time","gen_time_4","gt_exact",
              "leslie_r","M_mean","amat")], digits = 3)

## sanity check: the generation time has to exceed the age at maturity
bad <- res$gt_exact <= res$amat
if(any(bad))
    warning("Generation time at or below the age at 50% maturity for: ",
            paste0(res$species[bad], " (scen ", res$scen[bad], ")",
                   collapse = ", "))


## Comparison with the (now unused) rows of the life-history table
## -----------------------------
old <- sapply(species, function(s)
    as.numeric(lhp[which(lhp[,1] == "gen_time"), which(colnames(lhp) == s)]))
new <- res$gen_time[res$scen == 1]
cmp <- data.frame(species = species, lhp_v7 = old, recomputed = new,
                  diff = new - old)
cat("\nBaseline generation times, lhp_v7.csv vs recomputed here:\n")
print(cmp, row.names = FALSE)


## Save
## -----------------------------
write.csv(res, file.path(dat.dir, "gen_times.csv"), row.names = FALSE)
