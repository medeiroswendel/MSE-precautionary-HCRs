# 07_assessment_bias_scen11.R
# RQ1: SPiCT estimation error vs age-structured OM, scenario 11.
# Requires existing resMSE_spec_*_scen_11_seedi_*.RData files. No simulations.
# Base R only. Optional ggplot2 for figures.

res.dir <- "/Users/wendellmedeirosleal/Library/CloudStorage/GoogleDrive-wendellmedeiros45@gmail.com/.shortcut-targets-by-id/1mG3EX67C0UxIxtJWVxaaQSKkgaoUBxTn/sims_new_v7/res/scen_11"
out.dir <- file.path(res.dir, "assessment_bias_RQ1")
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
species <- c("SBR", "BRF", "FOR", "RPG")
assessment.interval <- 2L
nyhist <- 45L

# Critical: the OM reference Bmsy may refer to TOTAL biomass while SPiCT
# estimates EXPLOITABLE biomass. Both candidate OM ratios are retained.
# Do not interpret either as a definitive B/Bmsy bias until reference-point
# definitions are verified. The code never silently substitutes one for another.

safe <- function(x) suppressWarnings(as.numeric(as.character(x)))
colnum <- function(d, name) if (name %in% names(d)) safe(d[[name]]) else rep(NA_real_, nrow(d))
val <- function(x, i) if (is.null(x) || i < 1L || i > length(x)) NA_real_ else safe(x[i])
relerr <- function(est, truth) ifelse(is.finite(est) & is.finite(truth) & truth > 0, est / truth - 1, NA_real_)
parse_hcr <- function(id) {
  mm <- regmatches(id, regexec("^spict-ICES-([0-9]{2})(-|$)", id))[[1]]
  frac <- if (length(mm) > 1L) as.numeric(mm[2]) / 100 else 0.35
  c(fractile = frac, trigger = if (grepl("-bmsy", id, fixed = TRUE)) 1 else 0.5,
    blim = !grepl("-noBlim", id, fixed = TRUE))
}

files <- list.files(res.dir, pattern = "^resMSE_spec_.*\\.RData$", full.names = TRUE)
files <- files[grepl("_scen_11_seedi_[0-9]+\\.RData$", basename(files))]
files <- files[grepl("^resMSE_spec_(SBR|BRF|FOR|RPG)_", basename(files))]
if (!length(files)) stop("No scenario 11 files in ", res.dir)
cat("Files:", length(files), "\n")

extract_one <- function(file) {
  nm <- basename(file)
  sp <- sub("^resMSE_spec_([^_]+)_.*$", "\\1", nm)
  seed <- sub("^.*_seedi_([0-9]+)\\.RData$", "\\1", nm)
  e <- new.env(parent = emptyenv()); load(file, envir = e)
  if (!exists("resMSE", envir = e, inherits = FALSE)) stop("No resMSE: ", nm)
  x <- e$resMSE
  ids <- grep("^spict-ICES($|-)", names(x), value = TRUE)
  if (length(ids) != 28L) warning("Expected 28 HCRs, found ", length(ids), " in ", nm)
  rows <- vector("list", length(ids) * 50L); k <- 0L
  for (id in ids) {
    meta <- parse_hcr(id)
    for (j in seq_along(x[[id]])) {
      r <- x[[id]][[j]]
      t <- r$tacs
      if (is.null(t) || !nrow(t)) next
      if (is.null(r$refs) || !all(c("Bmsy", "Fmsy") %in% names(r$refs)))
        stop("OM reference points missing: ", nm, " ", id, " rep ", j)
      # OM reference points are constant/replicate-specific; use first entry.
      bt <- safe(r$refs$Bmsy[1]); ft <- safe(r$refs$Fmsy[1])
      # The first projected assessment is year 1, then 3, 5, ...
      # Assessment occurs before fishing at season 1 (advancepop).
      a <- seq_len(nrow(t)); py <- 1L + (a - 1L) * assessment.interval
      y <- nyhist + py
      if (any(y > nrow(r$ESB))) stop("Assessment indices exceed OM time series: ", nm)
      # With recordLast=1, ESBfinal[y-1] is end of previous year.
      # ESB[y,1] is beginning of first season before mortality.
      # Both retained for explicit alignment diagnostic.
      esb_start <- vapply(y, function(i) val(r$ESB[,1], i), numeric(1))
      tsb_start <- vapply(y, function(i) val(r$TSB[,1], i), numeric(1))
      esb_previous <- vapply(y, function(i) val(r$ESBfinal, i-1L), numeric(1))
      # Prior-year fishing mortality: annual F in iamse is sum of quarterly F.
      f_previous <- vapply(y, function(i) if (i > 1L && i-1L <= nrow(r$FM))
        sum(safe(r$FM[i-1L, ])) else NA_real_, numeric(1))
      z <- data.frame(species = sp, seed = seed, replicate = j,
        replicate_id = paste(sp, seed, j, sep = "_"), hcr = id,
        fractile = as.numeric(meta["fractile"]), Btrigger = as.numeric(meta["trigger"]),
        Blim = as.logical(meta["blim"]), assessment = a, projection_year = py,
        absolute_year_index = y, n_projection_years = nrow(r$ESB) - nyhist,
        converged = if ("conv" %in% names(t)) as.logical(t$conv) else NA,
        Bmsy_OM = bt, Fmsy_OM = ft,
        Bmsy_EM = colnum(t, "bmsy.est"), Fmsy_EM = colnum(t, "fmsy.est"),
        BmBmsy_EM = colnum(t, "bmbmsy.est"),
        BpBmsy_EM = colnum(t, "bpbmsy.est"),
        FmFmsy_EM = colnum(t, "fmfmsy.est"),
        ESB_start = esb_start, ESB_previous_final = esb_previous,
        TSB_start = tsb_start, F_previous_annual = f_previous)
      z$Bmsy_error <- relerr(z$Bmsy_EM, z$Bmsy_OM)
      z$Fmsy_error <- relerr(z$Fmsy_EM, z$Fmsy_OM)
      z$BmBmsy_OM_ESB_candidate <- z$ESB_start / z$Bmsy_OM
      z$BmBmsy_OM_TSB_candidate <- z$TSB_start / z$Bmsy_OM
      z$Bm_error_ESB_candidate <- relerr(z$BmBmsy_EM, z$BmBmsy_OM_ESB_candidate)
      z$Bm_error_TSB_candidate <- relerr(z$BmBmsy_EM, z$BmBmsy_OM_TSB_candidate)
      z$FmFmsy_OM_previous_candidate <- z$F_previous_annual / z$Fmsy_OM
      z$Fm_error_previous_candidate <- relerr(z$FmFmsy_EM, z$FmFmsy_OM_previous_candidate)
      z$ESB_start_vs_previous <- relerr(z$ESB_start, z$ESB_previous_final)
      z$period_0_2GT <- z$projection_year <= z$n_projection_years / 2
      z$period_2_4GT <- z$projection_year > z$n_projection_years / 2
      k <- k + 1L; rows[[k]] <- z
    }
  }
  if (!k) return(NULL)
  do.call(rbind, rows[seq_len(k)])
}

all <- do.call(rbind, lapply(files, extract_one))
if (is.null(all)) stop("No assessments extracted")
rownames(all) <- NULL
key <- paste(all$replicate_id, all$hcr, all$assessment, sep = "|")
if (anyDuplicated(key)) stop("Duplicate replicate/HCR/assessment keys")
write.csv(all, file.path(out.dir, "01_assessment_level_all.csv"), row.names = FALSE)

# QC: inspect before interpreting status or F ratios.
qc <- do.call(rbind, lapply(split(all, all$species), function(d) data.frame(
  species = d$species[1], n_files_replicates = length(unique(d$replicate_id)),
  n_hcr = length(unique(d$hcr)), n_assessments = nrow(d),
  valid_Bmsy = sum(is.finite(d$Bmsy_error)), valid_Fmsy = sum(is.finite(d$Fmsy_error)),
  valid_Bm = sum(is.finite(d$BmBmsy_EM)), valid_Fm = sum(is.finite(d$FmFmsy_EM)),
  median_ESB_start_vs_previous = median(d$ESB_start_vs_previous, na.rm = TRUE))))
write.csv(qc, file.path(out.dir, "02_QC.csv"), row.names = FALSE)

# First assessment: same historic data should produce the same EM results
# for all HCRs within each replicate, except failed fits.
first <- all[all$assessment == 1, ]
first_qc <- do.call(rbind, lapply(split(first, first$replicate_id), function(d) {
  nuniq <- function(x) length(unique(x[is.finite(x)]))
  data.frame(species = d$species[1], replicate_id = d$replicate_id[1],
    n_hcr = nrow(d), n_Bmsy = nuniq(d$Bmsy_EM),
    n_Fmsy = nuniq(d$Fmsy_EM), n_Bm = nuniq(d$BmBmsy_EM))
}))
write.csv(first_qc, file.path(out.dir, "03_first_assessment_QC.csv"), row.names = FALSE)

# Avoid pseudoreplication: within each HCR and period, aggregate assessments
# within replicate FIRST, then summarize across the independent replicates.
metrics <- c("Bmsy_error", "Fmsy_error", "Bm_error_ESB_candidate",
             "Bm_error_TSB_candidate", "Fm_error_previous_candidate")
periods <- list(`0-2GT` = function(d) d$period_0_2GT,
                `2-4GT` = function(d) d$period_2_4GT,
                `0-4GT` = function(d) rep(TRUE, nrow(d)))
rep_rows <- list(); k <- 0L
for (period in names(periods)) {
  d <- all[periods[[period]](all), , drop = FALSE]
  groups <- split(seq_len(nrow(d)), interaction(d$species, d$hcr, d$replicate_id, drop = TRUE))
  for (ii in groups) {
    dd <- d[ii, , drop = FALSE]
    rr <- dd[1, c("species", "hcr", "fractile", "Btrigger", "Blim", "replicate_id")]
    rr$period <- period
    rr$n_assessments <- nrow(dd)
    for (m in metrics) {
      v <- dd[[m]]; v <- v[is.finite(v)]
      rr[[paste0(m, "_median")]] <- if (length(v)) median(v) else NA_real_
      rr[[paste0(m, "_MARE")]] <- if (length(v)) median(abs(v)) else NA_real_
      rr[[paste0(m, "_nvalid")]] <- length(v)
    }
    k <- k + 1L; rep_rows[[k]] <- rr
  }
}
per_rep <- do.call(rbind, rep_rows); rownames(per_rep) <- NULL
write.csv(per_rep, file.path(out.dir, "04_per_replicate_period.csv"), row.names = FALSE)

sum_rows <- list(); k <- 0L
ss <- split(seq_len(nrow(per_rep)), interaction(per_rep$species, per_rep$hcr,
                                                 per_rep$period, drop = TRUE))
for (ii in ss) {
  d <- per_rep[ii, , drop = FALSE]
  rr <- d[1, c("species", "hcr", "fractile", "Btrigger", "Blim", "period")]
  rr$n_replicates <- nrow(d)
  for (m in metrics) {
    v <- d[[paste0(m, "_median")]]; v <- v[is.finite(v)]
    rr[[paste0(m, "_nrep_valid")]] <- length(v)
    rr[[paste0(m, "_median")]] <- if (length(v)) median(v) else NA_real_
    rr[[paste0(m, "_q025")]] <- if (length(v)) unname(quantile(v, .025)) else NA_real_
    rr[[paste0(m, "_q975")]] <- if (length(v)) unname(quantile(v, .975)) else NA_real_
    rr[[paste0(m, "_MARE")]] <- if (length(v)) median(abs(v)) else NA_real_
  }
  k <- k + 1L; sum_rows[[k]] <- rr
}
summary <- do.call(rbind, sum_rows); rownames(summary) <- NULL
write.csv(summary, file.path(out.dir, "05_summary_by_HCR_period.csv"), row.names = FALSE)

# A transparent baseline: default ICES HCR, catch fractile 0.35.
baseline <- summary[summary$hcr == "spict-ICES", ]
write.csv(baseline, file.path(out.dir, "06_baseline_ICES_period.csv"), row.names = FALSE)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  d <- per_rep[per_rep$hcr == "spict-ICES" & per_rep$period == "0-4GT", ]
  for (m in c("Bmsy_error", "Fmsy_error")) {
    nm <- paste0(m, "_median")
    p <- ggplot(d, aes(x = species, y = .data[[nm]])) +
      geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
      geom_boxplot(outlier.alpha = 0.2) +
      labs(x = "Stock", y = "Within-replicate median relative error",
           title = paste(m, "— default ICES HCR, 0–4 GT")) + theme_bw()
    ggsave(file.path(out.dir, paste0("fig_", m, ".png")), p,
           width = 7, height = 4.5, dpi = 200)
  }
}
cat("Done. Outputs: ", out.dir, "\n", sep = "")
print(qc)
print(baseline[, c("species", "period", "Bmsy_error_median", "Fmsy_error_median")])
cat("IMPORTANT: Bm and Fm candidate comparisons require definition/timing QC before publication.\n")
