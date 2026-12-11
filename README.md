## MSE-precautionary-HCRs
R code and reproducible workflows for evaluating precautionary harvest control rules for low-productivity fish stocks using management strategy evaluation (MSE).

##Precautionary harvest control rules for low-productivity fish stocks: Integrating rebuilding time, thresholds and buffers

Scripts are numbered in the order they are run. Everything is run from this folder; paths are relative (`../data`, `../figs`, `../res`).

| Script | What it does | Reads | Writes |
|-----------------------|--------------------------------------------------------------------------------------------------------|-----------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------|
| `00_funcs.R` | `build.dat()` — the one definition of the stock list — plus the colour ramps | – | – |
| `01_lh_priors.R` | SPMpriors `r` prior per species | `../data/lhp_v7.csv` | `../data/spm_priors.csv` |
| `02_gen_times.R` | generation time of every operating model | `../data/lhp_v7.csv` | `../data/gen_times.csv` |
| `03_condition_oms.R` | builds the stock lists, estimates reference levels, conditions the historic F on the SPiCT assessments | `lhp_v7.csv`, `gen_times.csv`, `Full Results/<spec>/res_SPICT_model7.RData` | `../data/dat_set_scen_<scen>.RData`, `../figs/info_plots_scen_<scen>.pdf` |
| `04_om_prod_curves.R` | production curves of the conditioned OMs (diagnostic) | `dat_set_scen_<scen>.RData` | `../figs/prod_curves_{esb,tsb}_scen_<scen>.png`, `../res/prod_curves_scen_<scen>.RData`, `../data/prod_curves.csv` |
| `05_run_mse.R` | runs the projections for one (scenario, species, seed) chunk | `dat_set_scen_<scen>.RData`, `spm_priors.csv` | `../res/resMSE_spec_*.RData` |
| `06_analyse.R` | merges the chunks, computes metrics, trade-off and time-series plots | `../res/scen_<scen>/*.RData`, `gen_times.csv` | `../figs/scen_<scen>/…` |
| `07_make_figures.R` | manuscript figures (HCR sketches, conditioning figure) | `dat_set_scen_1.RData` | `../figs/*.png` |


Steps 01 and 02 are cheap and are run locally; they only have to be re-run when `lhp_v7.csv` changes. `Makefile` and the three `jobScript_*` files submit steps 03, 04 and 05 to the LSF queue. See the header of the `Makefile`.

`04_om_prod_curves.R` takes a scenario as its only argument, or `all` (the default) for every `dat_set_scen_*.RData` that exists. Each run rebuilds `../data/prod_curves.csv` from the per-scenario files in `../res`, so the table fills in as jobs finish. Besides `ESBmsy/ESB0` and `Bmsy/B0` it carries the assessment's `Bmsy/K` alongside them (from `cond$bmsy.frac`), which is the comparison the conditioning turns on, and `Blim_halfMSY`, the biomass at which surplus production is half of MSY — one of the production-curve based `Blim` definitions listed under Open points.

Every derived quantity is written to a table under `../data/`, so a result can be traced back to `lhp_v7.csv` without anything being retyped by hand.

## Dependencies

```r
remotes::install_github("tokami/iamse", ref = "condition_spict")
## The iamse branch of spict is strongly recommended: it is the only one that
## can run a management scenario on a fast reportmode = 1 fit (~1.8x faster
## advice, identical TACs), and its catch-fractile solver retries on the
## natural scale when the log-scale solve fails. The released spict also works
## - def.hcr.spict.ices() detects it and drops to reportmode = 0 - but is
## slower and falls back to constant catch more often at low catch fractiles.
remotes::install_github("tokami/spict/spict", ref = "iamse")
install.packages(c("RTMB", "future", "future.apply"))
## 01_lh_priors.R only:
remotes::install_github("Henning-Winker/SPMpriors")
```

## Conditioning

The historic fishing mortality is conditioned on the stock's SPiCT assessment with `iamse::condition.on.spict()`: it finds the F trajectory that makes the operating model's exploitable biomass track the assessment's `B/Bmsy`, one trajectory per replicate, conditional on that replicate's recruitment deviations. Selectivity is taken as given.

Read `plotiamse.conditioning(cond)` from the bottom up:

* the **catch panel** is not part of the objective, so it shows how far the age-structured production is from the assessment's surplus-production curve;
* `cond$bmsy.frac` compares `ESBmsy/ESB0` in the operating model with `Bmsy/K` in the assessment. When those differ a lot, `B/Bmsy` is not a common currency and `target = "shape"` (matching only the shape of the biomass trajectory) is the more defensible choice.

If the free random-walk fit is unstable for a stock, `method = "scale"` keeps the assessment's F pattern and estimates only its level.

## Where the r prior comes from

The SPiCT assessment inside the HCR needs a prior on `r`. Which one is used depends on the scenario:

| Scenario | `r` prior | Source |
|----------|---------------------------|----------------------------------------------------------------------------------------------|
| default | 0.20 / 0.13 / 0.28 / 0.22 | `spm_priors.csv`, written by `01_lh_priors.R` from `lhp_v7.csv` |
| 10 | `get.leslie.r(dat)$r` | the operating model itself, so the assessment is given the "right" answer |
| 18 | 0.46 / 0.15 / 0.21 / 0.46 | Thorson et al. 2019, typed in from the paper |
| 19 | `fit$inp$priors$logr` | the SPiCT assessments in `Full Results/`, which were fitted with an older life-history table |

The prior sd is 0.5 in every case (`sd.prior` in `04_run_mse.R`). `spm_priors.csv` also carries `r.cv`, the CV SPMpriors itself puts on `r` (0.21-0.32), if a data-driven sd is ever wanted instead.

## Generation time

`gen_times.csv` (from `02_gen_times.R`) holds the generation time of every operating model: `get.leslie.r(dat)$gt`, the spawning-biomass-weighted mean age of the unfished equilibrium population, built from that operating model's own M-at-age, maturity, weight, seasonal structure and plus group. It sets the projection length in `03_condition_oms.R` (`set$nysim` = 4 generation times) and the rebuilding-time window in `06_analyse.R`.

It replaces the `gen_time*` rows of `lhp_v7.csv`, which were computed the same way but by hand. Three of the four agreed; **BRF was stale at 20 years against 24 recomputed**, so its projection period goes from 78 to 96 years. Nothing reads those rows any more.

The generation time is scenario-specific, which the old fixed value was not:

| | base | M +50% (4) | M −50% (5) | const. M (12) |
|---|---|---|---|---|
| SBR | 12 | 10 | 14 | 9 |
| BRF | 24 | 20 | 28 | 18 |
| FOR | 13 | 10 | 16 | 9 |
| RPG | 11 | 8 | 14 | 7 |

Steepness does not enter it, as it should not — `gt` is an unfished-equilibrium quantity, so scenarios 2 and 3 share the baseline value.

**Do not use the generation time SPMpriors reports** alongside the `r` prior in `01_lh_priors.R` (9.8 / 15.3 / 6.0 / 9.6). Constraining `Loo`, `K` and `Lm` in `flmvn_traits()` moves `r` a great deal but barely moves `G`, because `G` also depends on `M`, `tm` and `tmax`, which are not passed in — so it stays FishLife's taxonomic prior. For FOR that prior is a different fish (`K` 0.25 against the operating model's 0.09, `tmax` 6.5 against `amax` 18) and its `G` = 6.0 years falls *below* the operating model's own age at 50% maturity (5.8), which would mean no repeat spawning at all. `02_gen_times.R` warns if any generation time it computes drops to or below age at maturity.

## Scenarios

| # | Operating model |
|---------|----------------------------------------------------|
| 1 | baseline |
| 2 / 3 | steepness ± 20% |
| 4 / 5 | natural mortality ± 50% |
| 6 / 7 | observation noise ± 50% |
| 8 | alternative recruitment deviations |
| 12 | constant M at age (`M_gislason_mean_iamse`) |
| 13 | longer effort (CPUE) time series |
| 14 / 15 | Gislason M scaled to `M_emp_median` / `M_emp_mean` |

| # | Advice rule (re-uses the scenario 1 operating model) |
|----|-----------------------------------------------------------------|
| 9 | annual advice instead of biennial |
| 10 | r prior taken from the operating model's Leslie matrix |
| 11 | all catch fractiles |
| 18 | r prior from Thorson et al. 2019 |
| 19 | r prior from the SPiCT assessment (old life-history parameters) |

## The advice rule

The ICES rule is now `iamse::def.hcr.spict.ices()`; the local `make.hcr()` it grew out of has been removed. It gives bit-for-bit identical TACs, and fixes two things that were silently wrong:

* the SPiCT `reportmode` is detected rather than hard-coded. The rule derives the advice with `spict::add.man.scenario()`, which in the **released** spict refuses a `reportmode = 1` fit outright (it validates with `check.man()` at that function's default `reportmode0 = TRUE`). The old `make.hcr()` fixed `reportmode <- 1`, so with a released spict **every SPiCT HCR silently fell back to constant catch**. `def.hcr.spict.ices()` now asks `iamse::spict.reportmode1.ok()` which spict is installed and uses the fast path only where it works. Check `unique(tacs$id)` in a result if in doubt.
* all `spict` calls are namespace-qualified, so they are found on the parallel workers, where `spict` is not attached.

`run.mse(ncores > 1)` was also broken in `iamse` and has been fixed there; without that fix every HPC job failed with `object 'noF' not found`.

## Open points

* Estimate `sdF` during the conditioning and fit to b and c as well.
* Better F fit for BRF and some other stocks.
* Fit selectivity for SBR and re-use it for the others (`L50 = 30`, `L95 = 40`); dome-shaped selectivity may be more realistic for some.
* Weight-specific fecundity is not implemented in `iamse` yet; `dat$fecun` currently has to be in [0, 1].
* No information on `Ls95`; currently assumed to be 10% above `Ls50`.
* Survey timing and uncertainty need revising if a survey index is used.
* Length-dependent natural mortality would be a realistic extra scenario.
* Alternative `Blim` definitions: `02_condition_oms.R` uses `0.2*B0`, `05_analyse.R` explores `0.3*Bmsy`, neither accounts for the shape of the production curve.
* For one species the SPiCT assessment used is `model6`, not `model7` — check `../data/Full Results/`.

## Downloading the repository

The SPiCT assessment objects are stored using Git Large File Storage
(Git LFS) due to their file sizes. To ensure that all input files are
downloaded correctly, install [Git LFS](https://git-lfs.com/) before
cloning the repository.

Once Git LFS is installed, run the following commands:

```bash
git lfs install
git clone https://github.com/medeiroswendel/MSE-precautionary-HCRs.git
cd MSE-precautionary-HCRs
git lfs pull
```

The four SPiCT assessment objects require approximately 821 MB of disk
space and are stored in the `data/SPiCT/` directory.

These files are required for conditioning the operating models.
The original directory structure should be preserved to ensure that
the R scripts can access the input files correctly.

