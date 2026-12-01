# Purpose: understand the two data files and how reported outcomes are revised,
# and prepare the data for scripts 02 and 04.
# Run from the project root after R/00_base_forecasts.R: Rscript R/01_data_overview.R
# install.packages(c("nanoparquet", "pak", "epidatr", "epidatasets"))
# pak::pkg_install("cmu-delphi/epiprocess@main")
.libPaths(c("agent/tmp/multiqt-lib", .libPaths()))  # Same local package folder as script 02.
library(epiprocess)
library(dplyr)  # glimpse() used in this overview.
source("R/03_functions.R")  # feedback_schedule(): the delayed-feedback protocol (section 5).

# 0. THE DATA FILES ------------------------------------------------------------
# R/00_base_forecasts.R downloads both tables once and stores them as Parquet in
# the project root; this script only reads them.
forecasts_path <- "cmu_timeseries_hub_forecasts.parquet"
vintages_path <- "nhsn_vintages_epidata.parquet"
if (!all(file.exists(c(forecasts_path, vintages_path))))
  stop("Run Rscript R/00_base_forecasts.R first: it downloads the data files.")

# 1. FORECAST TABLE: WHAT WAS PREDICTED? ---------------------------------------
# Each row contains ONE quantile of a submitted forecast. For a fixed disease,
# place, reference date and horizon, the 23 rows describe 23 quantile thresholds
# for the SAME weekly outcome. They are not 23 different observed counts.
#
# Column            Meaning and examples
# ---------------------------------------------------------------------------
# disease           Which illness is being predicted: "covid" or "flu".
#
# reference_date    Saturday ending the forecast's reference week. This is the
#                   date from which horizon is measured. It labels the forecast
#                   week.
#
# target            The quantity being predicted:
#                     "wk inc covid hosp" = weekly new COVID hospital admissions;
#                     "wk inc flu hosp"   = weekly new flu hospital admissions.
#
# horizon           How far the TARGET WEEK is from the REFERENCE WEEK:
#                     -1 = the previous week;
#                      0 = the reference week itself;
#                      1 = the following week (and similarly for 2 and 3).
#                   The relationship is:
#                     target_end_date = reference_date + 7 * horizon days.
#
#                   A negative horizon is useful because last week's admissions
#                   may still be unreported or only provisionally reported.
#                   Predicting the eventual count for that already-ended week
#                   is a nowcast: a past event can still have an uncertain total.
#
# target_end_date   Saturday ending the week whose admissions are predicted.
#                   The weekly count covers Sunday through that Saturday.
#
# location          Geographic identifier, stored as text:
#                     "01" = Alabama; "06" = California; "11" = Washington DC;
#                     "72" = Puerto Rico; "US" = the national total.
#                   The two-digit codes are state/territory FIPS-style codes.
#                   Retain leading zeros: converting "01" to 1 can break joins
#                   to another table that still identifies Alabama as "01".
#
# quantile_level    Which percentile of the forecast distribution this row gives.
#
# value             The predicted hospitalization threshold at this quantile level.
#
# truth_finalized   The latest stored report of the target week (section 2),
#                   added at download for evaluation. It is the SAME outcome
#                   across the 23 quantile rows for the same disease, location
#                   and target week, and missing while the week is unreported.
#
forecasts <- nanoparquet::read_parquet(forecasts_path)
glimpse(forecasts)
forecast_unique <- lapply(forecasts, unique)
for (column in names(forecast_unique)) {
  cat(
    "\nColumn:", column, "| Unique values:",
    length(forecast_unique[[column]]), "\n"
  )
  print(forecast_unique[[column]], max = 100)
}

# 2. REPORT TABLE: WHAT WAS REPORTED, AND WHEN? --------------------------------
# A "vintage" ("=" Jahrgang/ Kohorte) is a stored version of an observation. Each row contains ONE
# reported count for ONE disease/place/target week, as recorded in ONE version.
# Multiple rows for that week describe the history of reporting and revisions.
#
# Column            Meaning and examples
# ---------------------------------------------------------------------------
# disease           "covid" or "flu", with the same meaning as in forecasts.
#
# geo_value         Lowercase geographic abbreviation used by this report table:
#                   "al" = Alabama, "ca" = California, "pr" = Puerto Rico,
#                   "us" = national total. 
#
# location          The matching forecast-table code: "al" corresponds to "01",
#                   "ca" to "06", "pr" to "72", and "us" to "US".
#                   geo_value and location are two ways of identifying a place.
#                   Some territories have geo_value but a missing location in this
#                   file; in the forecast data these territories are not included.
#
# target_end_date   End of the week whose admissions are being counted. It has
#                   the same meaning as target_end_date in the forecast table.
#
# version           Date assigned to this archived report. This tells us which
#                   reporting version a row represents. Two rows with the same
#                   target week but different version dates are different reports
#                   of that week's count, not observations from different weeks.
#
# value             Hospital admissions reported in THIS version for THIS week.
#                   It can be revised up or down in a later version. 
#
# Why horizon -1 can still require a prediction: Alabama COVID admissions for
# the week ending 2024-11-16 were reported as 80 on 2024-11-20, 81 on 2024-11-22,
# 83 on 2024-12-06, and 82 on 2025-11-26. A forecast with reference_date
# 2024-11-23 and horizon -1 concerns that already-ended week, but its eventual
# count was still subject to revision. These dates describe the archive; without
# a submission timestamp we cannot say which reports the model had actually seen.

# The report archive (downloaded by R/00_base_forecasts.R) covers target weeks from Aug 2020
# on. It begins on Nov 19, 2024 with a bulk load of older target weeks; it does
# not show when those older counts were originally published.

vintages <- nanoparquet::read_parquet(vintages_path)
glimpse(vintages)
vintage_unique <- lapply(vintages, unique)
for (column in names(vintage_unique)) {
  cat(
    "\nColumn:", column, "| Unique values:",
    length(vintage_unique[[column]]), "\n"
  )
  print(vintage_unique[[column]], max = 100)
}

# 3. Put the reports in an epiprocess archive so we can ask "what was known when?"
# epiprocess calls the observation's target date time_value; rename it here.
# It already recognizes geo_value and version. other_keys keeps the diseases
# separate, so COVID and flu reports for the same place/week are distinct series.
# In the printed archive, time_value therefore means exactly the same week as
# target_end_date did above. Creating the archive does not change any counts.
archive <- as_epi_archive(
  vintages,
  time_value = "target_end_date",
  other_keys = "disease"
)
print(archive)

# 4. Compare two snapshots. Each has at most one row per disease/place/target week.
# "Latest" selects the last stored version of each count across the whole archive.
# These are the latest values in this file, not a promise that revisions are over.
# Snapshot rows use time_value (the renamed target_end_date) and omit version
# after choosing a report. The printed as_of date is the snapshot cutoff, not
# the individual release date of every observation in that snapshot.
# archive$versions_end is the last version date stored in this archive; using it
# as the cutoff lets every recorded revision participate in choosing the latest.
latest <- epix_as_of(archive, archive$versions_end)
print(latest)


# For a historical snapshot, choose the last version ON OR BEFORE the cutoff.
# The cutoff applies to version (report date), not to the target week's date.
# Later revisions are excluded; counts with no report by then are absent.
# Change this date to inspect another point within the stored version history.
# For the horizon -1 example above (target week ending 2024-11-16), this cutoff
# selects 83 from the 2024-12-06 report. The latest snapshot selects 82 instead,
# because it can also see the later revision dated 2025-11-26.
cutoff <- as.Date("2025-01-11")
available_then <- epix_as_of(archive, cutoff)
print(available_then)

# 5. PREPARE THE DATA FOR SCRIPTS 02 AND 04 ------------------------------------
# Keep every location's full forecast chronology in raw count units, from start_date on.
# base_model chooses the base forecasts of both diseases, and explicit dates the periods
# of the target weeks: "tuning", the target weeks through tuning_through, the first months
# of forecasts (R/05 chooses the methods' settings there, and every method warms up
# there); "evaluation", the later target weeks through evaluation_through, scored by 02
# and 04 overall and in the windows around the peaks; or "other". base_model is set in
# multiqt_settings() (R/03_functions.R), which also gives each base its output folder and
# its evaluated horizons (windowed_seasonal: 0 to 3). The dates per base:
#   "cmu_submission": the CMU-TimeSeries hub submissions from 2024-11-23 (real horizon -1
#     nowcasts, NHSN report versions throughout); tuning through 2025-05-31 (the first
#     six months), evaluation June 2025 to September 2026.
#   "windowed_seasonal": a longer history, our windowed_seasonal forecasts (R/00) from
#     2023-10-14, made from the HHS reports in 2023/24 and the NHSN reports after; tuning
#     through 2024-04-27 (the first forecasts, October 2023 to April 2024, up to the pause
#     in mandatory reporting), evaluation November 2024 to September 2026. Nothing is
#     forecast from May to November 2024, so the methods carry their state across that gap.
# Peaks only label weeks in hindsight; they do not affect online feedback. A peak is a
# local maximum of the scoring truth, the latest-reported weekly counts (with HHS reports:
# the last HHS report for the weeks that have one; find_peaks() in R/03): the largest
# value within peak_halfwidth weeks on either side, whose counts fall by at least
# peak_drop of its height on both sides before any higher week, by at least
# peak_min_prominence of the location's largest forecast-week count, on the centred
# peak_smooth-week mean (small locations are noisy). Peaks between the first and the
# last forecast target week are kept, in any period. Each target week belongs to its
# nearest peak.
#
# The output contains:
#   settings : the settings below, the feedback protocol (feedback_protocol() in
#              R/03_functions.R) and truth_version, the report version scored against;
#   peaks    : one row per disease, location and peak (find_peaks());
#   cases    : named disease_location_horizon lists, e.g. covid_18_0.
# Each case contains its raw forecast matrix, quantiles, the issue cutoff of each row
# (as_of, cutoff_source), every stored report of each row's target week (report_versions,
# for the feedback and the re-run design), the online feedback per delay with its audit
# (feedback_by_delay; all cases in one table: feedback_audit() in R/03_functions.R),
# latest-vintage truth for scoring, dates and periods, peak-relative week labels,
# the population (counts per 100k residents) and the historical counts for other
# scalings. Scripts 02/04 choose the scaling without reopening the data files.
# US remains a separate case and must not be counted as an additional state.
#
# base: the base forecasts per disease (base_model for both). "windowed_seasonal":
#   R/00_base_forecasts.R, Delphi's forecaster, made on Wednesdays (the generation date)
#   from the reports as of that day (HHS reports before 2024-11-19, see hhs_reports
#   below). "cmu_submission": the CMU-TimeSeries submissions to the hubs (covid from
#   2024-11-23 only).
# Issue cutoff of a round (notes/notes.tex, Section 2): what is known just before its
#   forecasts are issued, the as-of date of its reports and of its feedback. The base's
#   actual generation date where known (windowed_seasonal: its generation_date; CMU hub:
#   hub_generation_dates), otherwise the hubs' Wednesday submission deadline, the
#   reference date - 3, also for a round without any submitted forecast (filled). The
#   archive dates reports but has no times: a report dated on the cutoff day counts as
#   known then (same-day convention). So the first report of a week, mostly published on
#   the Wednesday after it, is known at the issue of its horizon -1 nowcast.
# hub_generation_dates: the CMU hub rounds that Delphi's production pipeline generated
#   after the Wednesday deadline (flu's first round, the holidays), from the production
#   schedule in pipelines/<disease>_hosp_prod.R of the Delphi code pinned in
#   R/00_base_forecasts.R (the same dates as the windowed_seasonal generation dates).
# Reports: NHSN's report versions begin on 2024-11-19 with a bulk load of all older
#   weeks (source "archive_start", without their original publication dates); later
#   versions have source "archive". hhs_reports (TRUE for windowed_seasonal): before
#   that, the weekly HHS reports of hhs_vintages_epidata.parquet (source "hhs"), rebuilt
#   by R/00_base_forecasts.R from the daily HHS issues with Delphi's
#   scripts/one_offs/hhs_2023_24_archive.R: every issue at its actual date, a week
#   reported once all its days are, the same reports the windowed_seasonal forecasts
#   were trained on. So in 2023/24 MultiQT learns, and the re-run re-learns, from the
#   HHS reports and their revisions, and from 2024-11-19 on from NHSN's. Weeks with an HHS
#   report are scored against their last HHS report (HHS counts are 2-6 % below NHSN's in
#   2023/24, up to about 20 % in some states), the others against NHSN's latest report. A
#   week without an HHS report has no report before NHSN's first version: it is learned
#   from that.
# final_data_through (only without hhs_reports): target weeks ending by this date get a
#   synthetic first report with their latest value on the Wednesday after the week
#   (target_end_date + 4), source "synthetic_final". No row of cmu_submission learns
#   from them: its first target week is later.
# incomplete_weeks: mandatory hospital reporting paused from 2024-05-01 to 2024-10-31,
#   so the counts of these target weeks are incomplete (Texas covid: 643, 274, 8, 2 in
#   the weeks ending 2024-04-27 to 2024-05-18). Forecasts of them are dropped: never
#   learned from, never scored.
# invalid_submissions: CMU hub submissions broken by pipeline bugs or bad data, as
#   excluded in Delphi's calibration reports (location or horizon NA: all of them).
#   Covid 2024-11-23: made from a bad NHSN release corrected the next day (US median
#   21,614 at horizon 0, final count 8,104); covid 2026-04-25 horizon -1: a stale data
#   fetch (US 892, final 1,711); flu US 2024-12-14, 2024-12-21 and 2025-01-04: about half
#   the sum of the states. They are dropped and filled like missing rounds, as are
#   forecasts that are 0 at every quantile and location of a round and horizon.
# feedback_delays: the delays d prepared for the online feedback (feedback_schedule() in
#   R/03_functions.R): a forecast is learned once, at the first later round whose cutoff
#   is at least d calendar weeks after its first valid report and whose current report is
#   valid, from that report (missing rounds and invalid reports delay the update; later
#   revisions are ignored). feedback_delay in R/03_functions.R chooses one of them, and
#   feedback_revisions the re-run design, which re-learns the same rows in the same rounds
#   from their reports current at each later cutoff.
# fill_gaps_up_to: fill gaps of at most this many missing rounds (0: no filling),
#   see fill_missing_rounds() below; the gap from May to November 2024 stays.
shared <- multiqt_settings()                  # base_model and output_dir (R/03_functions.R).
base_model <- shared$base_model               # "cmu_submission" or "windowed_seasonal".
# First forecast round and end of tuning of each base (both drawn in section 7's plot).
base_start_dates <- as.Date(c(cmu_submission = "2024-11-23", windowed_seasonal = "2023-10-14"))
base_tuning_through <- as.Date(c(cmu_submission = "2025-05-31", windowed_seasonal = "2024-04-27"))
prepare_settings <- list(base_model = base_model,
                         base = c(covid = base_model, flu = base_model),
                         hhs_reports = base_model == "windowed_seasonal",
                         start_date = base_start_dates[[base_model]],
                         tuning_through = base_tuning_through[[base_model]],
                         evaluation_through = as.Date("2026-09-30"),
                         peak_halfwidth = 8L, peak_drop = .3, peak_min_prominence = .1,
                         peak_smooth = 3L,
                         final_data_through = as.Date("2024-04-27"),
                         incomplete_weeks = as.Date(c("2024-05-04", "2024-11-02")),
                         invalid_submissions = data.frame(
                           disease = c("covid", "covid", "flu", "flu", "flu"),
                           reference_date = as.Date(c("2024-11-23", "2026-04-25",
                             "2024-12-14", "2024-12-21", "2025-01-04")),
                           location = c(NA, NA, "US", "US", "US"),
                           horizon = c(NA, -1L, NA, NA, NA)),
                         hub_generation_dates = data.frame(
                           disease = c("flu", rep(c("covid", "flu"), 3)),
                           reference_date = as.Date(c("2024-11-23", "2024-12-28",
                             "2024-12-28", "2025-01-04", "2025-01-04", "2025-12-27",
                             "2025-12-27")),
                           generation_date = as.Date(c("2024-11-21", "2024-12-26",
                             "2024-12-26", "2025-01-02", "2025-01-02", "2025-12-29",
                             "2025-12-29"))),
                         horizons = -1:3, feedback_delays = 0:4, fill_gaps_up_to = 6L)

# find_peaks(): R/03 (section "PHASE AND BIAS PROBABILITIES"; also used by the phase model).
# A missing horizon-h forecast of round r is filled with the latest earlier forecast
# of the same target week: the horizon-(h + k) forecast issued k weeks earlier, with
# the smallest k. It uses no information after r. Only gaps of at most max_gap
# consecutive missing rounds are filled (not the flu off-season), and the longest
# horizon has no earlier forecast to fill from. filled_from is the source round
# (NA for issued forecasts).
fill_missing_rounds <- function(forecasts, max_gap) {
  forecasts$filled_from <- as.Date(NA)
  if (max_gap < 1L) return(forecasts)
  key <- paste(forecasts$disease, forecasts$location)
  filled <- list()
  for (k in unique(key)) {
    f <- forecasts[key == k, , drop = FALSE]
    for (h in sort(unique(f$horizon))) {
      rounds <- sort(unique(f$reference_date[f$horizon == h]))
      weeks <- seq(min(rounds), max(rounds), by = 7)
      missing <- weeks[!weeks %in% rounds]
      if (!length(missing)) next
      gap <- cumsum(c(1L, diff(as.numeric(missing)) != 7))
      missing <- missing[ave(seq_along(missing), gap, FUN = length) <= max_gap]
      for (i in seq_along(missing)) for (later in seq_len(max(f$horizon) - h)) {
        source <- f[f$reference_date == missing[i] - 7 * later & f$horizon == h + later, , drop = FALSE]
        if (!nrow(source)) next
        stopifnot(all(source$target_end_date == missing[i] + 7 * h))
        source$filled_from <- source$reference_date
        source$reference_date <- missing[i]
        source$horizon <- h
        filled[[length(filled) + 1L]] <- source
        break
      }
    }
  }
  rbind(forecasts, do.call(rbind, filled))
}

prepare_data <- function(forecasts, vintages, settings, hhs_vintages = NULL) {
  forecast_columns <- c("disease", "location", "horizon", "reference_date",
                        "target_end_date", "quantile_level", "value", "truth_finalized")
  selected <- as.data.frame(forecasts[forecasts$horizon %in% settings$horizons &
    forecasts$reference_date >= settings$start_date, forecast_columns])
  # Rounds with a submitted base forecast, broken or not (the others are filled).
  submitted <- unique(paste(selected$disease, selected$reference_date))
  # Broken CMU hub submissions (settings$invalid_submissions) are dropped and filled
  # like a missing round; a dropped first round stays missing.
  bad <- settings$invalid_submissions
  broken <- Reduce(`|`, lapply(seq_len(nrow(bad)), function(i)
    settings$base[selected$disease] == "cmu_submission" & selected$disease == bad$disease[i] &
      selected$reference_date == bad$reference_date[i] &
      (is.na(bad$location[i]) | selected$location == bad$location[i]) &
      (is.na(bad$horizon[i]) | selected$horizon == bad$horizon[i])), FALSE)
  if (any(broken)) message("Broken submissions dropped and filled: ",
    paste(unique(paste(selected$disease, selected$reference_date)[broken]), collapse = "; "))
  selected <- selected[!broken, , drop = FALSE]
  # Invalid submissions: a round and horizon whose forecasts are 0 at every quantile
  # and location are dropped and filled like a missing round. CMU's flu submission of
  # 2025-11-22 has such zeros at horizon -1 (its horizons 0-3 are fine).
  block <- paste(selected$disease, selected$reference_date, selected$horizon)
  all_zero <- tapply(selected$value == 0, block, all)
  invalid <- names(all_zero)[all_zero]
  if (length(invalid)) message("All-zero forecasts dropped and filled (disease, round, ",
    "horizon): ", paste(invalid, collapse = "; "))
  selected <- selected[!block %in% invalid, , drop = FALSE]
  selected <- fill_missing_rounds(selected, settings$fill_gaps_up_to)
  selected <- selected[selected$target_end_date < settings$incomplete_weeks[1] |
    selected$target_end_date > settings$incomplete_weeks[2], , drop = FALSE]
  # Issue cutoff of each round (see the settings above), with its source: "generation_date"
  # (windowed_seasonal), "delphi_production_schedule" (hub_generation_dates),
  # "wednesday_deadline" (the hubs' deadline) or "wednesday_no_submission" (filled round).
  generation <- unique(as.data.frame(forecasts[!is.na(forecasts$generation_date),
    c("disease", "reference_date", "generation_date")]))
  generation$source <- rep("generation_date", nrow(generation))
  hub <- settings$hub_generation_dates
  hub <- hub[settings$base[hub$disease] == "cmu_submission", , drop = FALSE]
  generation <- rbind(generation, data.frame(hub,
    source = rep("delphi_production_schedule", nrow(hub))))
  stopifnot(!anyDuplicated(generation[c("disease", "reference_date")]),
    all(abs(as.numeric(generation$generation_date - (generation$reference_date - 3))) <= 7))
  round_cutoff <- function(disease, reference_date) {
    key <- paste(disease, reference_date)
    known <- match(key, paste(generation$disease, generation$reference_date))
    known[!key %in% submitted] <- NA
    date <- reference_date - 3
    date[!is.na(known)] <- generation$generation_date[known[!is.na(known)]]
    source <- ifelse(!is.na(known), generation$source[known], ifelse(key %in% submitted,
      "wednesday_deadline", "wednesday_no_submission"))
    data.frame(date, source)
  }
  # Keep excluded versions as missing rows: removing them would silently substitute
  # older reports at historical cutoffs. Raw shared inputs remain unchanged.
  reports <- filter_reports(as.data.frame(vintages[!is.na(vintages$location),
    c("disease", "location", "geo_value", "target_end_date", "version", "value")]))
  settings$report_exclusions <- reviewed_report_exclusions()
  reports$source <- ifelse(reports$version == min(reports$version), "archive_start", "archive")
  reports <- reports[order(reports$disease, reports$location, reports$target_end_date,
    reports$version), , drop = FALSE]
  # HHS reports (settings$hhs_reports): every weekly HHS version, all of them before
  # NHSN's first version, which supersedes them.
  hhs <- reports[0, , drop = FALSE]
  if (isTRUE(settings$hhs_reports)) {
    hhs <- filter_reports(as.data.frame(hhs_vintages[!is.na(hhs_vintages$location),
      c("disease", "location", "geo_value", "target_end_date", "version", "value")]))
    hhs$source <- rep("hhs", nrow(hhs))
    stopifnot(nrow(hhs) > 0, all(hhs$version < min(reports$version)))
  }
  # Without HHS reports, final counts before the report versions: a synthetic first report
  # of the latest value on the Wednesday after the week, before every stored version.
  # With HHS reports there are none: a week without an HHS report stays unreported (no
  # feedback) until NHSN's first version.
  final <- reports[!duplicated(reports[c("disease", "location", "target_end_date")],
    fromLast = TRUE) & reports$target_end_date <= settings$final_data_through &
    !isTRUE(settings$hhs_reports), , drop = FALSE]
  final$version <- final$target_end_date + 4
  final$source <- rep("synthetic_final", nrow(final))
  stopifnot(all(final$version < min(reports$version)))
  reports <- rbind(final, hhs, reports)
  # Scoring truth: the latest report of each week, the archive's last version; with HHS
  # reports, the last HHS report for the weeks that have one.
  settings$truth_version <- max(reports$version)
  settings$truth <- if (isTRUE(settings$hhs_reports))
    "last HHS report where there is one, else the latest NHSN report" else "latest NHSN report"
  settings$feedback_protocol <- feedback_protocol()
  group_key <- function(x) paste(x$disease, x$location, sep = "_")
  forecast_groups <- split(seq_len(nrow(selected)), group_key(selected))
  report_groups <- split(seq_len(nrow(reports)), group_key(reports))
  # Period of a target week (see the dates above).
  period_of <- function(date) ifelse(date <= settings$tuning_through, "tuning",
    ifelse(date <= settings$evaluation_through, "evaluation", "other"))
  cases <- peaks <- list()
  for (key in names(forecast_groups)) {
    f <- selected[forecast_groups[[key]], , drop = FALSE]
    report_rows <- report_groups[[key]]
    if (!length(report_rows)) stop("No reports for ", key)
    r <- reports[report_rows, , drop = FALSE]
    r <- r[order(r$target_end_date, r$version), , drop = FALSE]
    stopifnot(!anyDuplicated(r[c("target_end_date", "version")]),
              length(unique(r$geo_value)) == 1L)
    disease <- r$disease[1]
    location_name <- state.name[match(toupper(r$geo_value[1]), state.abb)]
    if (r$location[1] == "11") location_name <- "District of Columbia"
    if (r$location[1] == "72") location_name <- "Puerto Rico"
    if (r$location[1] == "US") location_name <- "United States"
    stopifnot(!is.na(location_name))
    # 2019 census population (FIPS "00" is the US), for counts per 100k residents.
    census <- epidatasets::state_census
    population <- census$pop[match(if (r$location[1] == "US") "00" else r$location[1], census$fips)]
    stopifnot(is.finite(population), population > 0)
    # Choose latest vintages first; missing newest values never fall back to an
    # older finite vintage. This ordering also applies to scaling and feedback.
    latest <- r[!duplicated(r$target_end_date, fromLast = TRUE), , drop = FALSE]
    # With HHS reports, a week with an HHS report is scored against its last HHS report:
    # the series the base forecasts were trained on and the methods learn from in 2023/24,
    # not NHSN's later bulk-loaded value.
    if (isTRUE(settings$hhs_reports)) {
      last_hhs <- r[r$source == "hhs", , drop = FALSE]
      last_hhs <- last_hhs[!duplicated(last_hhs$target_end_date, fromLast = TRUE), , drop = FALSE]
      latest[match(last_hhs$target_end_date, latest$target_end_date), ] <- last_hhs
    }
    latest$value[!valid_report(latest$value)] <- NA_real_

    # Peaks: local maxima of the latest reports of all weeks (find_peaks()), without the
    # incomplete weeks; kept between the first and the last forecast target week.
    series <- latest[valid_report(latest$value) &
      (latest$target_end_date < settings$incomplete_weeks[1] |
        latest$target_end_date > settings$incomplete_weeks[2]), , drop = FALSE]
    target_values <- series$value[series$target_end_date %in% f$target_end_date]
    found <- if (nrow(series) && length(target_values))
      find_peaks(series$value, settings$peak_halfwidth, settings$peak_drop,
        settings$peak_min_prominence, settings$peak_smooth, scale = max(target_values)) else
      data.frame(row = integer(), relative_prominence = numeric())
    found <- found[series$target_end_date[found$row] >= min(f$target_end_date) &
      series$target_end_date[found$row] <= max(f$target_end_date), , drop = FALSE]
    peak_date <- series$target_end_date[found$row]
    location_peaks <- if (nrow(found)) data.frame(disease, location = r$location[1],
      geo_value = r$geo_value[1], location_name, period = period_of(peak_date), peak_date,
      peak_value = series$value[found$row], relative_prominence = found$relative_prominence,
      forecast_week = peak_date %in% f$target_end_date)
    if (is.null(location_peaks)) {
      warning("No forecast peak for ", key, ": no before/after windows.", call. = FALSE)
    } else {
      location_peaks <- location_peaks[order(location_peaks$peak_date), , drop = FALSE]
      rownames(location_peaks) <- NULL
      peaks[[key]] <- location_peaks
    }

    # Preserve the forecast timeline even when latest truth is missing or excluded.
    # Such targets are unscored for every method, but their forecasts still exist.
    medians <- f[f$quantile_level == .5, , drop = FALSE]
    for (horizon in sort(unique(f$horizon))) {
      fh <- f[f$horizon == horizon, , drop = FALSE]
      z <- medians[medians$horizon == horizon, , drop = FALSE]
      z <- z[order(z$reference_date), , drop = FALSE]
      if (!nrow(z)) stop("No median forecasts for ", key, " horizon ", horizon)
      stopifnot(!anyDuplicated(z$reference_date), !anyDuplicated(z$target_end_date))
      reference_date <- as.Date(as.numeric(z$reference_date), origin = "1970-01-01")
      target_date <- as.Date(as.numeric(z$target_end_date), origin = "1970-01-01")
      alpha <- sort(unique(fh$quantile_level))
      row <- match(fh$reference_date, reference_date)
      column <- match(fh$quantile_level, alpha)
      stopifnot(!anyNA(row), !anyNA(column),
                !anyDuplicated(data.frame(row, column)),
                nrow(fh) == nrow(z) * length(alpha),
                all(fh$target_end_date == target_date[row]))
      base <- matrix(NA_real_, nrow(z), length(alpha), dimnames = list(NULL, as.character(alpha)))
      base[cbind(row, column)] <- fh$value
      stopifnot(all(is.finite(base)))

      # The issue cutoff of each row's round, and every stored report of its target week
      # (including invalid ones) for the feedback schedules and the re-run design.
      cutoff <- round_cutoff(disease, reference_date)
      versions <- r[r$target_end_date %in% target_date, , drop = FALSE]
      versions <- data.frame(row = match(versions$target_end_date, target_date),
        version = versions$version, value = versions$value, source = versions$source,
        raw_value = versions$raw_value, report_excluded = versions$report_excluded)
      versions <- versions[order(versions$row, versions$version), , drop = FALSE]
      rownames(versions) <- NULL
      # Each earlier forecast is learned once, at the first later round at least d weeks
      # after its first valid report whose current report is valid, from that report
      # (feedback_schedule() in R/03_functions.R, with its audit).
      feedback_by_delay <- lapply(setNames(settings$feedback_delays, settings$feedback_delays),
        function(delay) feedback_schedule(versions, cutoff$date, delay, reference_date))

      nearest <- if (is.null(location_peaks)) rep(NA_integer_, length(target_date)) else
        apply(abs(outer(as.numeric(target_date), as.numeric(location_peaks$peak_date), "-")),
          1, which.min)
      nearest_date <- if (is.null(location_peaks)) rep(as.Date(NA), length(target_date)) else
        location_peaks$peak_date[nearest]
      relative_week <- as.numeric(target_date - nearest_date) / 7

      # Save the exact pre-first-forecast history (reports by the first round's cutoff),
      # before filtering finalized truth. Scripts 02/03 can use its median, maximum, or no
      # scaling.
      scale_as_of <- round_cutoff(disease, min(fh$reference_date))$date
      history <- r[r$version <= scale_as_of, , drop = FALSE]
      history <- history[!duplicated(history$target_end_date, fromLast = TRUE), , drop = FALSE]
      history <- history[history$target_end_date <= scale_as_of & valid_report(history$value), , drop = FALSE]
      case_id <- paste(key, horizon, sep = "_")
      cases[[case_id]] <- list(disease = z$disease[1], location = z$location[1],
        geo_value = r$geo_value[1], location_name = location_name, population = population,
        horizon = as.integer(horizon),
        alpha = alpha, base = base, reference_date = reference_date, target_date = target_date,
        truth_finalized = latest$value[match(target_date, latest$target_end_date)],
        # Filled rounds: the source round of the earlier forecast (see fill_missing_rounds()).
        filled = !is.na(z$filled_from), filled_from = z$filled_from,
        # Latest stored report of each target week: scoring target only, never feedback.
        truth_latest = latest$value[match(target_date, latest$target_end_date)],
        # Online feedback per delay (get_case() in R/03_functions.R selects one) and
        # every stored report of each row's target week (row, version, value, source).
        feedback_by_delay = feedback_by_delay, report_versions = versions,
        # The base, and the issue cutoff of each round (the as-of date of its reports and
        # feedback) with its source.
        base_name = settings$base[[disease]], as_of = cutoff$date, cutoff_source = cutoff$source,
        # Period of the target week: "tuning", "evaluation" or "other".
        period = period_of(target_date),
        # This location's peaks, and per week the nearest one (hindsight labels only).
        peaks = location_peaks, peak_index = nearest,
        peak_date = nearest_date, relative_week = relative_week,
        scale_history = history$value, scale_as_of = scale_as_of,
        scale_reference_start = if (nrow(history)) min(history$target_end_date) else as.Date(NA),
        scale_reference_end = if (nrow(history)) max(history$target_end_date) else as.Date(NA))
    }
  }
  peaks <- do.call(rbind, peaks)
  rownames(peaks) <- NULL
  list(settings = settings, peaks = peaks, cases = cases)
}

# Base forecasts per disease (prepare_settings$base); windowed_seasonal_forecasts.parquet
# and hhs_vintages_epidata.parquet are written by R/00_base_forecasts.R. Both forecast
# tables have the same columns. Own forecasts must come from the same report filter and
# the same HHS reports (hhs_reports_id) as the feedback.
hhs_vintages_path <- "hhs_vintages_epidata.parquet"
hhs_vintages <- if (prepare_settings$hhs_reports) {
  if (!file.exists(hhs_vintages_path)) stop("No HHS reports: run Rscript R/00_base_forecasts.R.")
  nanoparquet::read_parquet(hhs_vintages_path)
}
base_forecasts <- bind_rows(lapply(names(prepare_settings$base), function(disease) {
  name <- prepare_settings$base[[disease]]
  table <- if (name == "cmu_submission") forecasts else
    nanoparquet::read_parquet("windowed_seasonal_forecasts.parquet")
  table <- table[table$disease == disease, ]
  if (!nrow(table)) stop("No ", name, " forecasts for ", disease, ". See R/00_base_forecasts.R.")
  if (name == "windowed_seasonal" &&
      (is.null(table$report_filter_id) || anyNA(table$report_filter_id) ||
        any(table$report_filter_id != report_filter_id())))
    stop("Own forecasts use another report filter. Rerun Rscript R/00_base_forecasts.R.")
  if (name == "windowed_seasonal" && prepare_settings$hhs_reports &&
      (is.null(table$hhs_reports_id) || !all(table$hhs_reports_id %in%
        paste0("hhs-", unname(tools::md5sum(hhs_vintages_path))))))
    stop("Own forecasts were not made from hhs_vintages_epidata.parquet. ",
      "Rerun Rscript R/00_base_forecasts.R.")
  if (name == "windowed_seasonal" && (is.null(table$forecast_id) ||
      is.null(table$missing_rounds) || any(table$missing_rounds != 0)))
    stop("Own ", disease, " forecasts are incomplete or without their identity (",
      max(c(0, table$missing_rounds)), " missing rounds). Rerun Rscript R/00_base_forecasts.R: ",
      "it forecasts the missing rounds again.")
  if (!"generation_date" %in% names(table)) table$generation_date <- as.Date(NA)
  table
}))
peak_aligned <- prepare_data(base_forecasts, vintages, prepare_settings, hhs_vintages)
# Labels of the periods for the plots of 02, 04 and 05: the months of their first and last
# target week (e.g. "Jun 2025 to Sep 2026").
period_label <- function(period) {
  dates <- do.call(c, lapply(peak_aligned$cases, function(case)
    case$target_date[case$period == period]))
  paste(format(min(dates), "%b %Y"), "to", format(max(dates), "%b %Y"))
}
peak_aligned$settings$tuning_label <- period_label("tuning")
peak_aligned$settings$evaluation_label <- period_label("evaluation")
data_dir <- file.path(shared$output_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(peak_aligned, prepared_path(shared))
write.csv(peak_aligned$settings$report_exclusions,
  file.path(data_dir, "reviewed_report_exclusions.csv"), row.names = FALSE)
# Large revisions (revision_review_flags() in R/03_functions.R) only flag reports for
# review; a report is excluded only after review, as a row of reviewed_report_exclusions().
revision_flags <- revision_review_flags(filter_reports(as.data.frame(vintages[
  !is.na(vintages$location), c("disease", "location", "target_end_date", "version", "value")])))
write.csv(revision_flags, file.path(data_dir, "report_revision_flags.csv"), row.names = FALSE)
cat("\nREVIEWED REPORT EXCLUSIONS (masked as missing reports; raw values kept)\n")
print(peak_aligned$settings$report_exclusions[c("disease", "location", "target_end_date",
  "version", "value", "correction_value", "reason", "cleaning")], row.names = FALSE)
cat("\nLARGE REVISIONS (factor > 2 and >= 10 admissions between successive versions):",
  "flags for review, not exclusions.", file.path(data_dir, "report_revision_flags.csv"), "\n")
print(table(revision_flags$disease, revision_flags$status))
# The feedback schedules, all locations and horizons: rows with a valid report, consumed
# rows, rows learned from an HHS report or a synthetic final report, horizon -1 style
# rows whose first report is known at their own issue (learned at the next round at the
# earliest), consumed rows learned from a revision instead of their first report,
# consumed rows that waited at a round after the delay because their current report was
# invalid, rows consumed a week or more after the delay and their own issue (missing
# rounds, invalid reports, the off-season), and rows with a valid report never consumed
# (the last rounds; reports invalid ever since).
feedback_rows <- feedback_audit(peak_aligned)
cat("\nFEEDBACK SCHEDULES (", feedback_protocol()$id, ")\n", feedback_protocol()$cutoff, "\n",
  feedback_protocol()$vintage, "\n", sep = "")
print(do.call(rbind, lapply(split(feedback_rows, list(feedback_rows$delay,
  feedback_rows$disease), drop = TRUE), function(a) {
  consumed <- !is.na(a$consumed_row)
  data.frame(disease = a$disease[1], delay = a$delay[1], rows = nrow(a),
    with_valid_report = sum(!is.na(a$first_report)), consumed = sum(consumed),
    hhs = sum(consumed & a$selected_source %in% "hhs"),
    synthetic_final = sum(consumed & a$selected_source %in% "synthetic_final"),
    known_at_issue = sum(a$first_report <= a$issue_cutoff, na.rm = TRUE),
    learned_revision = sum(consumed & a$selected_version != a$first_report),
    waited_invalid = sum(consumed & a$invalid_cutoffs > 0),
    consumed_a_week_late = sum(consumed &
      a$consumed_cutoff - pmax(a$maturity, a$issue_cutoff + 1) >= 7),
    never_consumed = sum(!is.na(a$first_report) & !consumed))
})), row.names = FALSE)
cat("Issue cutoffs by source (rows of all cases):\n")
print(table(unlist(lapply(peak_aligned$cases, `[[`, "cutoff_source"))))


# 6. MISSING DATA: ALL DATES ----------------------------------------------------
# In every table: n_missing = n_absent + n_na; n_locations counts DISTINCT
# affected locations, and n_weeks counts DISTINCT affected weeks.
# Detail tables show only weeks with missing data; summaries include zeros.

# A. FORECASTS: count individual quantile values, separately for every horizon.
# Expect every observed location and horizon on every reference week between
# that disease's first and last forecasts, with all quantiles seen at that horizon.
# This describes coverage, including seasonal breaks or changes in horizons;
# an absent row does not establish that a forecast should have been submitted.
forecast_weeks <- forecasts %>%
  group_by(disease) %>%
  reframe(reference_date = seq(min(reference_date), max(reference_date), by = "week"))
forecast_expected <- forecasts %>%
  distinct(disease, location) %>%
  inner_join(
    forecasts %>% group_by(disease, horizon) %>%
      summarise(n_expected = n_distinct(quantile_level), .groups = "drop"),
    by = "disease", relationship = "many-to-many"
  )
forecast_missing_by_location <- forecast_weeks %>%
  inner_join(forecast_expected, by = "disease", relationship = "many-to-many") %>%
  left_join(
    forecasts %>% group_by(disease, horizon, reference_date, location) %>%
      summarise(
        n_present = n_distinct(quantile_level),
        n_na = sum(is.na(value)), .groups = "drop"
      ),
    by = c("disease", "horizon", "reference_date", "location")
  ) %>%
  mutate(
    n_absent = n_expected - coalesce(n_present, 0L),
    n_na = coalesce(n_na, 0L), n_missing = n_absent + n_na,
    is_missing = n_missing > 0, target_end_date = reference_date + 7 * horizon
  )
forecast_missing_summary <- forecast_missing_by_location %>%
  group_by(disease, horizon) %>%
  summarise(
    n_missing = sum(n_missing), n_absent = sum(n_absent), n_na = sum(n_na),
    n_locations = n_distinct(location[is_missing]),
    n_weeks = n_distinct(reference_date[is_missing]),
    .groups = "drop"
  )
forecast_missing_weeks <- forecast_missing_by_location %>%
  filter(n_missing > 0) %>%
  group_by(disease, horizon, reference_date, target_end_date) %>%
  summarise(
    n_missing = sum(n_missing), n_absent = sum(n_absent), n_na = sum(n_na),
    n_locations = n_distinct(location), .groups = "drop"
  )
cat("\nFORECASTS: missing quantile values by disease and horizon\n",
  "n_absent = absent quantile rows; n_na = stored NA values.\n",
  "For example, one completely absent 23-quantile forecast contributes 23 missing values.\n",
  sep = ""
)
print(forecast_missing_summary, n = Inf, width = 140)
cat("\nFORECASTS: affected reference weeks and corresponding target weeks\n")
print(forecast_missing_weeks, n = Inf, width = 140)

# B. REPORTS AND FINALIZED TRUTHS: weeks below are TARGET weeks, not issue dates.
# All reports: count NA rows across stored versions; one location/week may
# contribute several missing values. Do not invent expected revision records.
# Latest reports: one value per location/target week, including absent rows on
# the full weekly grid. Use geo_value so all 57 locations, including territories,
# are included. Finalized truths: count each forecast location/target week once,
# without multiplying by quantiles/horizons or inventing truths for absent forecasts.
latest_report_grid <- vintages %>%
  group_by(disease) %>%
  reframe(target_end_date = seq(min(target_end_date), max(target_end_date), by = "week")) %>%
  inner_join(vintages %>% distinct(disease, geo_value),
    by = "disease", relationship = "many-to-many"
  ) %>%
  left_join(
    as.data.frame(latest) %>%
      transmute(disease, geo_value,
        target_end_date = time_value,
        value, present = TRUE
      ),
    by = c("disease", "geo_value", "target_end_date")
  )
report_values <- bind_rows(
  vintages %>% transmute(
    source = "all_reports", disease, target_end_date,
    place = geo_value, n_absent = 0L, n_na = as.integer(is.na(value))
  ),
  latest_report_grid %>%
    transmute(
      source = "latest_reports", disease, target_end_date, place = geo_value,
      n_absent = as.integer(is.na(present)),
      n_na = as.integer(!is.na(present) & is.na(value))
    ),
  forecasts %>% distinct(disease, location, target_end_date, truth_finalized) %>%
    transmute(
      source = "truth_finalized", disease, target_end_date, place = location,
      n_absent = 0L, n_na = as.integer(is.na(truth_finalized))
    )
) %>% mutate(n_missing = n_absent + n_na, is_missing = n_missing > 0)
report_missing_summary <- report_values %>%
  group_by(source, disease) %>%
  summarise(
    n_missing = sum(n_missing), n_absent = sum(n_absent), n_na = sum(n_na),
    n_locations = n_distinct(place[is_missing]),
    n_weeks = n_distinct(target_end_date[is_missing]),
    .groups = "drop"
  )
report_missing_weeks <- report_values %>%
  filter(n_missing > 0) %>%
  group_by(source, disease, target_end_date) %>%
  summarise(
    n_missing = sum(n_missing), n_absent = sum(n_absent), n_na = sum(n_na),
    n_locations = n_distinct(place), .groups = "drop"
  )
cat("\nREPORTS AND FINALIZED TRUTHS: missing values by source and disease\n",
  "All reports count stored versions; latest reports and finalized truths count outcomes.\n",
  "Absence is checked only for latest reports; other sources count existing NA values.\n",
  sep = ""
)
print(report_missing_summary, n = Inf, width = 140)
cat("\nREPORTS AND FINALIZED TRUTHS: affected target weeks\n")
print(report_missing_weeks, n = Inf, width = 140)


# 7. LATEST REPORTS OF THE POOLED STATES -----------------------------------------
# One page, <output_dir>/pdf/latest_reports_pooled_states.pdf: the latest report of every
# target week (NHSN's newest version, `latest` of section 4) per 100k residents (2019
# census), COVID above and flu below, for the pooled locations of multiqt_settings() (the
# 10 largest states without Florida). The five largest states are solid lines, the next
# five dashed in the same five colours. Top: the tuning and evaluation periods of both
# bases (target weeks); grey: the weeks of incomplete reporting (incomplete_weeks), not
# forecast.
census <- epidatasets::state_census
pooled_latest <- as.data.frame(latest) %>%
  filter(!is.na(location), location %in% shared$pooled_locations) %>%
  transmute(disease, location, state = toupper(geo_value), target_end_date = time_value,
    per_100k = value / census$pop[match(location, census$fips)] * 1e5)
stopifnot(setequal(unique(pooled_latest$location), shared$pooled_locations),
  !anyDuplicated(pooled_latest[c("disease", "location", "target_end_date")]))
weeks <- seq(min(pooled_latest$target_end_date), max(pooled_latest$target_end_date), by = 7)
state_order <- toupper(census$abbr[match(shared$pooled_locations, census$fips)])
state_colours <- setNames(rep(c("#2a78d6", "#e5482f", "#1baf7a", "#eda100", "#b5179e"), 2),
  state_order)
state_lty <- setNames(rep(c(1, 2), each = 5), state_order)
state_names <- setNames(census$name[match(shared$pooled_locations, census$fips)], state_order)
incomplete <- prepare_settings$incomplete_weeks
x_range <- c(min(weeks) - 7, max(weeks) + 7)
ticks <- seq(as.Date(format(min(weeks), "%Y-01-01")), max(weeks), by = "6 months")
period_bars <- do.call(rbind, lapply(names(base_start_dates), function(base) {
  tuning_end <- base_tuning_through[[base]]
  evaluation_start <- if (tuning_end < incomplete[2]) incomplete[2] + 7 else tuning_end + 7
  data.frame(base, period = c("tuning", "evaluation"),
    from = c(base_start_dates[[base]], evaluation_start),
    to = c(tuning_end, prepare_settings$evaluation_through))
}))
grey_weeks <- function() {
  usr <- par("usr")
  rect(incomplete[1] - 3.5, usr[3], incomplete[2] + 3.5, usr[4], col = "gray90", border = NA)
}

figure_dir <- file.path(shared$output_dir, "pdf")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
cairo_pdf(file.path(figure_dir, "latest_reports_pooled_states.pdf"), width = 16, height = 11.5,
  family = "DejaVu Sans")
layout(matrix(1:3), heights = c(1.4, 4, 4))
par(oma = c(1, 0, 2.2, 0))
# Periods of the two bases, each label above its bar.
par(mar = c(.4, 12.5, .2, 1.5))
plot(NA, xlim = x_range, ylim = c(.5, 2.9), xaxs = "i", axes = FALSE, xlab = "", ylab = "")
grey_weeks()
for (i in seq_len(nrow(period_bars))) {
  b <- period_bars[i, ]
  y <- match(b$base, rev(names(base_start_dates)))
  rect(b$from - 3.5, y - .17, b$to + 3.5, y + .17, border = NA,
    col = if (b$period == "tuning") "gray70" else "gray40")
  text(b$from + (b$to - b$from) / 2, y + .2, adj = c(.5, 0), cex = .9,
    paste0(b$period, ", ", format(b$from, "%b %Y"), " to ", format(b$to, "%b %Y")))
}
axis(2, at = 1:2, labels = paste(rev(names(base_start_dates)), "base"), las = 1, tick = FALSE,
  cex.axis = .95)
mtext(paste0("Weekly hospital admissions per 100k residents, latest report (NHSN, version of ",
  format(max(vintages$version), "%d %B %Y"), "), the 10 pooled states"),
  side = 3, outer = TRUE, line = .6, cex = 1.15, font = 2)
for (disease in c("covid", "flu")) {
  d <- pooled_latest[pooled_latest$disease == disease, , drop = FALSE]
  y_max <- max(d$per_100k, na.rm = TRUE) * 1.04
  par(mar = c(if (disease == "flu") 3 else 1.2, 12.5, 2.2, 1.5))
  plot(NA, xlim = x_range, ylim = c(0, y_max), xaxs = "i", yaxs = "i", axes = FALSE,
    xlab = "", ylab = "")
  grey_weeks()
  abline(h = pretty(c(0, y_max)), col = "gray88", lwd = .6)
  abline(v = c(base_start_dates, base_tuning_through, prepare_settings$evaluation_through),
    col = "gray45", lty = 3, lwd = .8)
  for (s in state_order) {
    x <- d[d$state == s, , drop = FALSE]
    lines(weeks, x$per_100k[match(weeks, x$target_end_date)],  # NA breaks the line.
      col = state_colours[[s]], lty = state_lty[[s]], lwd = 1.5)
  }
  axis(2, las = 1, cex.axis = .9, col = "gray45")
  axis.Date(1, at = ticks, format = "%b %Y", cex.axis = .9, col = "gray45",
    labels = disease == "flu")
  box(col = "gray45")
  mtext(c(covid = "COVID-19", flu = "Influenza")[[disease]], side = 3, adj = 0, line = .5,
    font = 2, cex = 1.05)
  mtext("per 100k residents", side = 2, line = 3, cex = .9)
  if (disease == "covid") {
    text(incomplete[1] + (incomplete[2] - incomplete[1]) / 2, .97 * y_max, adj = c(.5, 1),
      "incomplete\nreporting", cex = .8, col = "gray35")
    legend("topright", inset = .01, legend = state_names, col = state_colours, lty = state_lty,
      lwd = 1.8, ncol = 2, cex = .9, bg = "white", box.col = "gray75")
  }
}
invisible(dev.off())
cat("\nLATEST REPORTS OF THE POOLED STATES:", file.path(figure_dir,
  "latest_reports_pooled_states.pdf"), "\n")
print(do.call(rbind, lapply(split(pooled_latest, pooled_latest$disease), function(d)
  data.frame(disease = d$disease[1], first_week = min(d$target_end_date),
    last_week = max(d$target_end_date), weeks = length(unique(d$target_end_date))))),
  row.names = FALSE)


# 8. COVID AND FLU AROUND THEIR PEAKS --------------------------------------------
# One page, <output_dir>/pdf/flu_covid_peaks.pdf, and its tables in
# <output_dir>/results/flu_covid_peaks/ (notes, "COVID and flu around their peaks"), for the
# pooled locations of multiqt_settings(). Everything as in the evaluation: the peaks of
# section 5 (find_peaks()), the latest reports as the scoring truth, and the base forecasts
# of the evaluated horizons (multiqt_settings()$horizons; filled rounds as score_filled says)
# in the tuning and evaluation target weeks.
#   Left: the wave shape, the latest report at weeks -8 to 8 around each peak divided by the
#     peak's count (the scoring truth; in the few weeks without any forecast, before the
#     first round or with every forecast dropped, the latest report of section 7, the same
#     counts); thin: the mean of one wave (the winter,
#     October to March, or the summer, April to September, of the peak); thick: the mean of
#     all peaks.
#   Middle, right: the base's bias and dispersion (as summarize_scores() in R/03) by week
#     relative to the nearest peak, pooled over states, horizons and rows: per row the mean
#     over the levels of 1{y <= q} - alpha (positive: too high) and that mean over the levels
#     above the median minus that over the levels below (positive: too wide).
# Tables: the shape; the bias up to the peak (the weeks_before_peak weeks of the evaluation)
# and in weeks 1-4 and 5-8 after it, per wave; by week. Without peaks, from the latest
# reports of section 7 (all weeks since August 2020, without the incomplete weeks; the same
# counts as the scoring truth in every forecast target week): the height of every wave, the
# largest week of the summed states per 100k in each winter and summer, and the MMWR week of
# every state's largest flu week per season (August to July) since 2022/23 (almost no flu in
# 2020/21 and 2021/22).
stopifnot(shared$score_target == "latest")
around_weeks <- -8:8
peak_colours <- c(covid = "#0072B2", flu = "#D55E00")
peak_names <- c(covid = "COVID-19", flu = "Influenza")
wave_of <- function(date) {
  month <- as.integer(format(date, "%m"))
  year <- as.integer(format(date, "%Y"))
  ifelse(month >= 10, paste0("winter ", year, "/", substr(year + 1, 3, 4)),
    ifelse(month <= 3, paste0("winter ", year - 1, "/", substr(year, 3, 4)),
      paste0("summer ", year)))
}
pooled_cases <- Filter(function(case) case$location %in% shared$pooled_locations &&
  case$horizon %in% shared$horizons, peak_aligned$cases)
pooled_peaks <- pooled_rows(peak_aligned$peaks, shared)
pooled_peaks <- pooled_peaks[order(pooled_peaks$peak_date), , drop = FALSE]
pooled_peaks$wave <- wave_of(pooled_peaks$peak_date)
wave_order <- unique(pooled_peaks$wave)
stopifnot(length(pooled_cases) == 2 * length(shared$pooled_locations) * length(shared$horizons),
  setequal(pooled_peaks$location, shared$pooled_locations))

# Scoring truth of every forecast target week (the same at every horizon), and the latest
# reports of section 7, checked to be the same counts in every forecast target week after
# the incomplete weeks.
scoring_truth <- unique(do.call(rbind, lapply(pooled_cases, function(case)
  data.frame(disease = case$disease, location = case$location,
    target_end_date = case$target_date, value = case$truth_latest))))
stopifnot(!anyDuplicated(scoring_truth[c("disease", "location", "target_end_date")]))
pooled_reports <- as.data.frame(latest) %>%
  filter(location %in% shared$pooled_locations, valid_report(value),
    time_value < incomplete[1] | time_value > incomplete[2]) %>%
  transmute(disease, location, target_end_date = time_value, value,
    population = census$pop[match(location, census$fips)])
truth_check <- merge(scoring_truth[scoring_truth$target_end_date > incomplete[2], ],
  pooled_reports, by = c("disease", "location", "target_end_date"), all.x = TRUE)
stopifnot(identical(is.na(truth_check$value.x), is.na(truth_check$value.y)),
  all(truth_check$value.x == truth_check$value.y, na.rm = TRUE))
week_key <- function(x) paste(x$disease, x$location, x$target_end_date)
shape_reports <- rbind(scoring_truth, pooled_reports[!week_key(pooled_reports) %in%
  week_key(scoring_truth), names(scoring_truth)])
shape <- do.call(rbind, lapply(seq_len(nrow(pooled_peaks)), function(i) {
  p <- pooled_peaks[i, ]
  value <- shape_reports$value[match(paste(p$disease, p$location,
    p$peak_date + 7 * around_weeks), week_key(shape_reports))]
  data.frame(disease = p$disease, location = p$location, peak = p$peak_date, wave = p$wave,
    week = around_weeks, value = value / p$peak_value)
}))
stopifnot(all(shape$value[shape$week == 0] == 1))
shape <- shape[is.finite(shape$value), , drop = FALSE]

# The base against the scoring truth, every scored row of the tuning and evaluation weeks.
scored <- do.call(rbind, lapply(pooled_cases, function(case) {
  truth <- score_truth(case, shared$score_target, shared$score_filled)
  keep <- is.finite(truth) & case$period %in% c("tuning", "evaluation")
  gap <- score_quantiles(case$base[keep, , drop = FALSE], truth[keep], case$alpha)$covered -
    rep(case$alpha, each = sum(keep))
  data.frame(disease = case$disease, location = case$location, horizon = case$horizon,
    target_date = case$target_date[keep], period = case$period[keep],
    week = case$relative_week[keep], wave = wave_of(case$peak_date[keep]),
    bias = rowMeans(gap), dispersion = rowMeans(gap[, case$alpha > .5, drop = FALSE]) -
      rowMeans(gap[, case$alpha < .5, drop = FALSE]))
}))
around <- scored[scored$week %in% around_weeks, , drop = FALSE]

# Means by week: of all peaks (by_week) and of each wave (thin lines).
week_means <- function(x, column) as.vector(tapply(x[[column]],
  factor(x$week, around_weeks), mean))
by_week <- do.call(rbind, lapply(names(peak_colours), function(d) {
  s <- shape[shape$disease == d, , drop = FALSE]
  b <- around[around$disease == d, , drop = FALSE]
  data.frame(disease = d, week = around_weeks, peaks = tabulate(match(s$week, around_weeks),
    length(around_weeks)), share_of_peak = week_means(s, "value"),
    rows = tabulate(match(b$week, around_weeks), length(around_weeks)),
    bias = week_means(b, "bias"), dispersion = week_means(b, "dispersion"))
}))
wave_means <- function(x, column) do.call(rbind, lapply(split(x, list(x$disease, x$wave),
  drop = TRUE), function(w) data.frame(disease = w$disease[1], wave = w$wave[1],
    week = around_weeks, value = week_means(w, column))))
shape_table <- do.call(rbind, lapply(names(peak_colours), function(d) {
  share <- setNames(by_week$share_of_peak[by_week$disease == d], around_weeks)
  above <- share >= .5
  data.frame(disease = d, peaks = sum(pooled_peaks$disease == d),
    waves = length(unique(pooled_peaks$wave[pooled_peaks$disease == d])),
    share_minus_8 = share[["-8"]], share_plus_8 = share[["8"]],
    # Mean weekly growth over the last 4 weeks before the peak, and in its last week.
    growth_4_weeks = (1 / share[["-4"]])^(1 / 4) - 1, growth_last_week = 1 / share[["-1"]] - 1,
    decline_4_weeks = 1 - share[["4"]]^(1 / 4),
    # Weeks above half the peak: the run of such weeks around it in the mean.
    weeks_above_half = sum(cumprod(rev(above[as.character(-8:0)]))) +
      sum(cumprod(above[as.character(1:8)])))
}))
before_weeks <- (1L - shared$weeks_before_peak):0L
window_bias <- function(x) data.frame(rows = nrow(x),
  bias_before = mean(x$bias[x$week %in% before_weeks]),
  bias_after_1_4 = mean(x$bias[x$week %in% 1:4]),
  bias_after_5_8 = mean(x$bias[x$week %in% 5:8]),
  dispersion_before = mean(x$dispersion[x$week %in% before_weeks]),
  dispersion_after = mean(x$dispersion[x$week %in% seq_len(shared$weeks_after_peak)]))
bias_table <- do.call(rbind, c(lapply(names(peak_colours), function(d) {
  x <- scored[scored$disease == d, , drop = FALSE]
  data.frame(disease = d, wave = "all", window_bias(x[x$week %in% around_weeks, ]),
    bias_all_weeks = mean(x$bias), bias_evaluation = mean(x$bias[x$period == "evaluation"]))
}), lapply(split(around, list(factor(around$wave, wave_order), around$disease), drop = TRUE),
  function(x) data.frame(disease = x$disease[1], wave = x$wave[1], window_bias(x),
    bias_all_weeks = NA_real_, bias_evaluation = NA_real_))))

# Heights and timing from the latest reports of section 7.
wave_heights <- pooled_reports %>%
  group_by(disease, target_end_date) %>%
  filter(n() == length(shared$pooled_locations)) %>%
  summarise(per_100k = sum(value) / sum(population) * 1e5, .groups = "drop") %>%
  mutate(wave = wave_of(target_end_date)) %>%
  group_by(disease, wave) %>%
  summarise(weeks = n(), peak_week = target_end_date[which.max(per_100k)],
    per_100k = max(per_100k), .groups = "drop") %>%
  arrange(disease, peak_week) %>%
  as.data.frame()
# The largest flu week of every state and complete season; holiday week: the week of
# Christmas (ending December 25 to 31) or of New Year (ending January 1 to 7).
flu_peak_weeks <- pooled_reports %>%
  filter(disease == "flu") %>%
  mutate(season = as.integer(format(target_end_date, "%Y")) -
    (as.integer(format(target_end_date, "%m")) < 8)) %>%
  filter(season >= 2022, as.Date(paste0(season + 1, "-07-25")) <= max(target_end_date)) %>%
  arrange(location, target_end_date) %>%
  group_by(location, season) %>%
  slice_max(value, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(season = paste0(season, "/", substr(season + 1, 3, 4)), location,
    state = toupper(census$abbr[match(location, census$fips)]), peak_week = target_end_date,
    mmwr_week = lubridate::epiweek(target_end_date),
    holiday_week = (format(target_end_date, "%m") == "12" &
      as.integer(format(target_end_date, "%d")) >= 25) |
      (format(target_end_date, "%m") == "01" & as.integer(format(target_end_date, "%d")) <= 7)) %>%
  arrange(season, peak_week, state) %>%
  as.data.frame()
flu_peak_timing <- flu_peak_weeks %>%
  group_by(season) %>%
  summarise(states = n(), first_peak = min(peak_week), first_mmwr = mmwr_week[which.min(peak_week)],
    last_peak = max(peak_week), last_mmwr = mmwr_week[which.max(peak_week)],
    weeks_48_to_6 = sum(mmwr_week >= 48 | mmwr_week <= 6), holiday_week = sum(holiday_week),
    .groups = "drop") %>%
  as.data.frame()

peak_results <- file.path(shared$output_dir, "results", "flu_covid_peaks")
dir.create(peak_results, recursive = TRUE, showWarnings = FALSE)
write.csv(by_week, file.path(peak_results, "by_week.csv"), row.names = FALSE)
write.csv(shape_table, file.path(peak_results, "shape.csv"), row.names = FALSE)
write.csv(bias_table, file.path(peak_results, "base_bias.csv"), row.names = FALSE)
write.csv(wave_heights, file.path(peak_results, "wave_heights.csv"), row.names = FALSE)
write.csv(flu_peak_weeks, file.path(peak_results, "flu_peak_weeks.csv"), row.names = FALSE)
write.csv(flu_peak_timing, file.path(peak_results, "flu_peak_timing.csv"), row.names = FALSE)

target_weeks <- range(scored$target_date)
levels_m <- length(pooled_cases[[1]]$alpha)
cairo_pdf(file.path(figure_dir, "flu_covid_peaks.pdf"), width = 13, height = 5,
  family = "DejaVu Sans")
par(mfrow = c(1, 3), mar = c(4.5, 5.6, 3, 1), oma = c(4.2, 0, 2, 0))
peak_panel <- function(x, column, by_week_column, title, ylab, ylim = NULL) {
  thin <- wave_means(x, column)
  key <- paste(thin$disease, thin$wave)
  thin <- thin[key %in% names(which(tapply(is.finite(thin$value), key, sum) > 3)), ]
  if (is.null(ylim)) ylim <- c(-1, 1) * 1.05 * max(abs(c(thin$value,
    by_week[[by_week_column]])), na.rm = TRUE)
  plot(NA, xlim = range(around_weeks), ylim = ylim, xlab = "Week relative to the peak",
    ylab = "", main = title)
  title(ylab = ylab, line = 3.1, cex.lab = 1.2)
  if (ylim[1] < 0) abline(h = 0, col = "gray40")
  abline(v = 0, col = "gray75", lty = 3)
  for (d in names(peak_colours)) {
    for (w in unique(thin$wave[thin$disease == d])) {
      m <- thin[thin$disease == d & thin$wave == w, ]
      lines(m$week, m$value, col = adjustcolor(peak_colours[[d]], .35))
    }
    m <- by_week[by_week$disease == d, ]
    lines(m$week, m[[by_week_column]], col = peak_colours[[d]], lwd = 3, type = "o", pch = 16,
      cex = .7)
  }
}
peak_panel(shape, "value", "share_of_peak", "Wave shape (latest reports)",
  expression(y[t] / y[peak]), ylim = c(0, 1.05))
legend("bottom", c(paste0(peak_names, ": mean of ", shape_table$peaks, " peaks"),
  "thin: one winter or summer"), col = c(peak_colours, "gray50"), lwd = c(3, 3, 1),
  bty = "n", cex = .9)
# Bias and dispersion as in the notes (Bias(W) and Disp(W)), with e^alpha of the base.
peak_panel(around, "bias", "bias", "Bias of the base",
  expression(Bias == frac(1, m) ~ sum(e^alpha, alpha %in% A)))
text(-8, par("usr")[3] * .9, "too low", adj = 0, col = "gray40", cex = .9)
text(-8, par("usr")[4] * .9, "too high", adj = 0, col = "gray40", cex = .9)
peak_panel(around, "dispersion", "dispersion", "Dispersion of the base",
  expression(Disp == frac(1, "|" * A["+"] * "|") ~ sum(e^alpha, alpha %in% A["+"]) -
    frac(1, "|" * A["\u2212"] * "|") ~ sum(e^alpha, alpha %in% A["\u2212"])))
text(-8, par("usr")[3] * .9, "too narrow", adj = 0, col = "gray40", cex = .9)
text(-8, par("usr")[4] * .9, "too wide", adj = 0, col = "gray40", cex = .9)
mtext(paste("COVID and flu around their peaks, the", pooled_label(
  length(shared$pooled_locations), shared)), outer = TRUE, font = 2, cex = 1.1)
mtext(c(paste0("Peaks: find_peaks() of script 01, as in every evaluation (", shape_table$peaks[1],
  " COVID, ", shape_table$peaks[2], " flu); thin: one winter (October to March) or summer ",
  "(April to September)."),
  paste0("Middle, right: ", base_model, " base, horizons ", min(shared$horizons), " to ",
    max(shared$horizons), ", all tuning and evaluation weeks (", format(target_weeks[1], "%b %Y"),
    " to ", format(target_weeks[2], "%b %Y"), "), against the latest reports, each week at its ",
    "nearest peak.")),
  side = 1, outer = TRUE, line = c(.8, 1.9), cex = .75)
mtext(bquote(e^alpha * ":" ~ "share of the rows with" ~ y[t] <= b[t]^alpha * "," ~ "minus" ~
  alpha * ";" ~ A * ":" ~ "the" ~ m == .(levels_m) ~ "levels;" ~ A["+"] * "," ~ A["\u2212"] * ":" ~
  "the levels above and below the median."), side = 1, outer = TRUE, line = 3.3, cex = .75)
invisible(dev.off())

options(width = 140)
cat("\nCOVID AND FLU AROUND THEIR PEAKS:", file.path(figure_dir, "flu_covid_peaks.pdf"),
  "and", peak_results, "\n")
cat("Wave shape (latest reports / peak count; growth and decline per week):\n")
print(shape_table, row.names = FALSE, digits = 2)
cat("\nBias and dispersion of the base (positive: too high, too wide), weeks", min(before_weeks),
  "to 0, 1 to 4 and 5 to 8 of the peaks, and over all scored weeks:\n")
print(bias_table, row.names = FALSE, digits = 2)
cat("\nBy week relative to the peak:\n")
print(by_week, row.names = FALSE, digits = 2)
cat("\nWave heights (summed states per 100k, largest week of each winter and summer):\n")
print(wave_heights, row.names = FALSE, digits = 3)
cat("\nLargest flu week of every state and season (MMWR week):\n")
print(flu_peak_timing, row.names = FALSE)
