# Bias and phase probabilities for the methods phase_angle and phase_gam (R/03; notes,
# "Bias and phase probabilities"). For the base of multiqt_settings() and its pooled locations, at
# every issuance cutoff, from what is known then (the functions are in R/03, section "PHASE AND
# BIAS PROBABILITIES"):
#   bias    p_t, the probability that the report of the target week falls below the base median:
#           one binomial GAM per disease (G0: standardized base growth, horizon and holidays with a
#           ridge penalty, smooths of the year fraction and of the newest hospital growth g1, a
#           state random intercept), refitted at every cutoff on the rows issued before it whose
#           label has arrived; label = the report as of target-week end + 11 days (COVID) or + 4
#           days (flu); else the smoothed label frequency;
#   phases  P_t^k, the probabilities of rise, overshoot (weeks 1-4 after a peak) and tail, from the
#           hospital reports known at the cutoff (3 December 2026; they replace the hidden semi-
#           Markov model of 23 November): two logistic GAMs (rise; overshoot given after a peak) of
#           five numbers of the reports known then, fitted at every cutoff on the weeks of the
#           admitted peak pairs of the pooled states and, for flu, of NREVSS
#           (pp_settings$gam$flu_history).
# Inputs: R/01's prepared data (base, horizons, cutoffs); NHSN report versions
# (nhsn_vintages_epidata.parquet; for windowed_seasonal also the HHS versions,
# hhs_vintages_epidata.parquet, before NHSN's first one), reviewed exclusions masked (R/03); for
# flu the WHO/NREVSS laboratory files (Delphi's flu auxiliary data,
# external/delphi/aux_data/flusion_data, extracted by R/00; a snapshot).
# Run from the project root after R/01: [MULTIQT_BASE_MODEL=windowed_seasonal] [MULTIQT_CORES=n]
# Rscript R/05_phase_probabilities.R (a few minutes). Writes <output_dir>/data/
# phase_probabilities.rds (the tables bias and phases read by phase_inputs() in R/03, and their
# details and records) and <output_dir>/data/phase_probability_models.rds (the fitted models at
# the season ends).
source("R/03_functions.R")
settings <- multiqt_settings()
prepared <- read_prepared(settings)
states <- settings$pooled_locations
cores <- as.integer(Sys.getenv("MULTIQT_CORES", 10L))
nhsn_file <- "nhsn_vintages_epidata.parquet"
hhs_file <- "hhs_vintages_epidata.parquet"
nrevss_dir <- "external/delphi/aux_data/flusion_data"

# 1. DATA AS USED -------------------------------------------------------------------------------
# Hospital report versions of the pooled states; before NHSN's first version (19 November 2024)
# the HHS report versions for windowed_seasonal (R/00, as R/01 does for this base). Reviewed
# exclusions masked (value NA, the version kept: never replaced by an older one).
vint <- as.data.frame(arrow::read_parquet(nhsn_file))
with_hhs <- settings$base_model == "windowed_seasonal"
if (with_hhs) vint <- rbind(as.data.frame(arrow::read_parquet(hhs_file))[names(vint)], vint)
vint <- filter_reports(vint[vint$location %in% states, ])
vint <- vint[valid_report(vint$value) | vint$report_excluded, ]
vint <- vint[order(vint$disease, vint$location, vint$target_end_date, vint$version), ]
pp <- list(states = states, incomplete = as.Date(c("2024-05-04", "2024-11-02")),
  reports = split(vint[c("target_end_date", "version", "value")], paste(vint$disease,
    vint$location)),
  nrevss = pp_nrevss_series(nrevss_dir, states))
input_files <- c(prepared = file.path(settings$output_dir, "data", "peak_aligned.rds"),
  nhsn = nhsn_file, hhs = if (with_hhs) hhs_file,
  nrevss_old = file.path(nrevss_dir, "WHO_NREVSS_Combined_prior_to_2015_16_State.csv"),
  nrevss_new = file.path(nrevss_dir, "WHO_NREVSS_Clinical_Labs_State.csv"))
sources <- data.frame(input = names(input_files), file = unname(input_files),
  md5 = unname(tools::md5sum(input_files)), bytes = file.size(input_files),
  modified = file.mtime(input_files))
coverage <- data.frame(
  input = c("nhsn", "nrevss"),
  first_week = c(min(vint$target_end_date),
    min(do.call(c, lapply(pp$nrevss, function(x) min(x$target_end_date))))),
  last_week = c(max(vint$target_end_date),
    max(do.call(c, lapply(pp$nrevss, function(x) max(x$target_end_date))))),
  last_version = c(max(vint$version), NA),
  series = c(length(pp$reports), length(pp$nrevss)))
season_end <- function(d) as.Date(paste0(as.integer(format(d, "%Y")) -
  (format(d, "%m") < "08") + 1, "-08-01"))

# 2. BIAS PROBABILITY -----------------------------------------------------------------------------
rows <- pp_bias_rows(pp, prepared, settings$horizons, cores = cores)$rows
jobs <- unique(rows[c("disease", "cutoff")])
jobs <- jobs[order(jobs$disease, jobs$cutoff), ]
jobs$keep <- FALSE
for (d in unique(jobs$disease)) {
  k <- jobs$disease == d
  jobs$keep[k] <- as.numeric(jobs$cutoff[k]) %in% tapply(as.numeric(jobs$cutoff[k]),
    season_end(jobs$cutoff[k]), max)
}
fits <- parallel::mclapply(seq_len(nrow(jobs)), function(i) pp_bias_fit_at(rows,
  jobs$disease[i], jobs$cutoff[i], states, keep = jobs$keep[i]), mc.cores = cores,
  mc.preschedule = FALSE)
failed <- vapply(fits, inherits, logical(1), "try-error")
if (any(failed)) stop(fits[[which(failed)[1]]])
rows$p_raw <- NA_real_; rows$p_bias <- NA_real_
rows$source <- NA_character_; rows$fallback_reason <- NA_character_
for (f in fits) {
  rows$p_raw[f$rows] <- f$p_raw; rows$p_bias[f$rows] <- f$p
  rows$source[f$rows] <- f$source; rows$fallback_reason[f$rows] <- f$reason
}
stopifnot(all(is.finite(rows$p_bias)))
bias_records <- do.call(rbind, lapply(fits, `[[`, "record"))
cat("Bias:", nrow(rows), "rows,", nrow(jobs), "fits;", sum(bias_records$fitted), "GAMs, sources",
  paste(names(table(rows$source)), table(rows$source), collapse = ", "), "\n")

# 3. PHASE PROBABILITIES ----------------------------------------------------------------------------
# The phase GAM at every cutoff; the fitted GAMs kept at the season ends.
hid <- parallel::mclapply(seq_len(nrow(jobs)), function(i) pp_phases_at(pp, jobs$disease[i],
  jobs$cutoff[i], keep = jobs$keep[i]), mc.cores = cores, mc.preschedule = FALSE)
failed <- vapply(hid, inherits, logical(1), "try-error")
if (any(failed)) stop(hid[[which(failed)[1]]])
phases <- do.call(rbind, lapply(hid, `[[`, "phases"))
stopifnot(max(abs(rowSums(phases[pp_classes]) - 1)) < 1e-9)
phase_records <- do.call(rbind, lapply(hid, `[[`, "record"))
cat("Phases:", nrow(phases), "probabilities; phase GAM fitted at", sum(phase_records$fitted), "of",
  nrow(phase_records), "cutoffs\n")

# 4. SAVE ---------------------------------------------------------------------------------------------
# bias: p_bias (operational, clipped) per case row; phases: per disease, location, cutoff and model
# (gam) the probabilities of the weeks up to 80 weeks back and of the 6 weeks after the
# newest hospital report. get_case() (R/03) attaches them to the cases of the pooled locations;
# phase_inputs() floors each component at .005 without renormalizing.
out <- list(base_model = settings$base_model, created = Sys.time(), sources = sources,
  coverage = coverage, settings = pp_settings,
  bias = rows[c("disease", "location", "horizon", "row", "cutoff", "p_bias")],
  bias_details = rows[c("disease", "location", "horizon", "row", "reference_date", "target_date",
    "cutoff", "period", "label_date", "label_report", "base_median", "bias", "bias_mature",
    "base_growth", "g1", "year_phase", "hol_break", "hol_post", "hol_thanks", "p_raw", "p_bias",
    "source", "fallback_reason")],
  bias_records = bias_records,
  phases = phases[c("disease", "location", "cutoff", "week", "kind", "model", pp_classes)],
  phase_records = phase_records)
file <- file.path(settings$output_dir, "data", "phase_probabilities.rds")
saveRDS(out, file)
models <- c(lapply(which(jobs$keep), function(i) list(kind = "bias", disease = jobs$disease[i],
  cutoff = jobs$cutoff[i], object = fits[[i]]$object)),
  lapply(which(jobs$keep), function(i) list(kind = "phase_gam", disease = jobs$disease[i],
    cutoff = jobs$cutoff[i], object = hid[[i]]$fit)))
saveRDS(models, file.path(settings$output_dir, "data", "phase_probability_models.rds"))
cat("Wrote", file, ":", nrow(out$bias), "bias rows,", nrow(out$phases), "phase probabilities\n")
