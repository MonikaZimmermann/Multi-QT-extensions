# Apply the recalibration methods of R/03_functions.R to each location and plot them.
# Run R/01_data_overview.R once to prepare <output_dir>/data/peak_aligned.rds (multiqt_settings()).
# Run from the project root: Rscript R/04_methods.R
# Offsets and ensemble weights are fitted independently for each location. The forecast
# and weight plots go through every disease, horizon and feedback design (one
# PDF per combination in a folder per plot), their pages through the locations of
# multiqt_settings(); every location, horizon and feedback design of both diseases is scored
# for the trade-off pages and R/06_evaluation_tree.R (about 1.5 hours on 18 cores).
# Every location's run is saved (cached() in R/03_functions.R): a restarted run, after a
# crash or a change, recomputes only the runs whose settings, data or code changed; changes
# to the plots recompute nothing.
source("R/03_functions.R")

# 1. SETTINGS AND PREPARED DATA -------------------------------------
# The combination whose runs are saved in issued_forecasts.rds (every one is plotted).
disease_name <- "covid"                    # "covid" or "flu"
horizon_id <- 2                            # -1, 0, 1, 2 or 3
settings <- multiqt_settings()             # Locations, tracker, experts and windows (R/03_functions.R).
transform <- settings$transform
# Feedback designs of the plots and trade-off pages (settings$feedback_designs): the delay in
# weeks after the first report, the weekly re-run on the reports known then, and the same
# three with corrected labels (get_case() in R/03_functions.R).
tradeoff_feedback <- settings$feedback_designs
# Diseases plotted and scored for every location, horizon and feedback design.
score_diseases <- c("covid", "flu")
# MULTIQT_CORES caps the cores, e.g. on a shared server; default all but two.
cores <- as.integer(Sys.getenv("MULTIQT_CORES", max(1L, parallel::detectCores() - 2L)))
plot_levels <- (1:9) / 10
phases <- c("overall", "before", "after")
prepared <- read_prepared(settings)           # The base model's prepared data and output folder.
# The methods' settings: method_parameters() in R/03_functions.R, the same for every
# disease and feedback design (no tuning: every tracker learns at the adaptive rate).
run_params <- method_parameters()
result_dir <- file.path(settings$output_dir, "results", "peak_reasoning")
figure_dir <- file.path(settings$output_dir, "pdf")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
write_result <- function(rows, filename)
  write.csv(rows, file.path(result_dir, filename), row.names = FALSE)

# 2. RUN EACH LOCATION INDEPENDENTLY --------------------------------
# apply_methods() (R/03_functions.R) issues every method's forecasts from the online
# feedback only. Peaks are local maxima of the latest-reported counts (R/01);
# only the target oracle uses that hindsight date to choose forecasts. Alignment
# changes evaluation coordinates, never when feedback becomes available. Every
# location starts fresh: offsets, expert weights, lambda and loss history.
# run_params: method_parameters(); issue_weeks: the weeks a
# re-run case re-runs (apply_methods(); default all).
run_methods <- function(case, run_params, issue_weeks = NULL) {
  run <- apply_methods(case, settings, run_params, weeks = issue_weeks)
  predictions <- run$predictions

  # SCORE AGAINST THE CHOSEN TARGET -------------------------------------
  # The online updates saw only the feedback released so far: each forecast's report
  # current at the first later round feedback_delay weeks after its first valid report
  # (re-run: the same rows, each as known at the issue week). Scores use score_truth():
  # the latest vintage by default, the same truth for every feedback design.
  # Counts are already scaled: do not divide quantile loss a second time. The log-scale
  # loss (score_quantiles(score_scale = "log")) needs counts. Windows lie in the evaluation
  # period, scored as a whole.
  count_scale <- run$scaling$scale
  truth <- score_truth(case, settings$score_target, settings$score_filled) / count_scale
  weekly <- lapply(predictions, score_quantiles, truth = truth, alpha = case$alpha)
  weekly_log <- lapply(predictions, function(q) score_quantiles(q * count_scale,
    truth * count_scale, case$alpha, score_scale = "log"))
  # A method whose issued forecasts equal an earlier method's is that method's duplicate
  # here, e.g. the first restart copy equals Fixed MultiQT when the warmup is replayed
  # and restart_multiplier = fixed_multiplier.
  methods <- names(predictions)
  duplicate_of <- character()
  for (i in seq_along(methods)[-1]) {
    twin <- Find(function(j) identical(unname(predictions[[methods[i]]]),
      unname(predictions[[methods[j]]])), seq_len(i - 1L))
    if (!is.null(twin)) duplicate_of[methods[i]] <- methods[twin]
  }
  scores <- scores_by_level <- list()
  for (phase in phases) {
    weeks <- which(is.finite(truth) & phase_weeks(case, phase, settings$weeks_before_peak,
      settings$weeks_after_peak))
    for (method in methods) {
      s <- summarize_scores(weekly[[method]], case$alpha, weeks)
      key <- paste(method, phase)
      scores[[key]] <- data.frame(method, phase, n_weeks = s$n_weeks,
        quantile_loss = s$quantile_loss,
        log_quantile_loss = summarize_scores(weekly_log[[method]], case$alpha, weeks)$quantile_loss,
        coverage_error = s$coverage_error, bias = s$bias, dispersion = s$dispersion,
        duplicate_of = unname(duplicate_of[method]))
      scores_by_level[[key]] <- data.frame(method, phase, n_weeks = s$n_weeks, s$by_level)
    }
  }
  id <- data.frame(disease = case$disease, location = case$location,
    location_name = case$location_name, horizon = case$horizon,
    feedback_delay = case$feedback_delay, feedback_revisions = case$feedback_revised,
    feedback_corrected = isTRUE(case$feedback_corrected),
    feedback_protocol = case$feedback_protocol)
  c(run, list(truth = truth, weekly = weekly, duplicate_of = duplicate_of,
    scores = data.frame(id, do.call(rbind, scores), row.names = NULL),
    scores_by_level = data.frame(id, do.call(rbind, scores_by_level), row.names = NULL)))
}
locations_of <- function(disease) unique(unlist(lapply(prepared$cases, function(case)
  if (case$disease == disease) case$location)))
# The settings of each disease and feedback design (rows of tradeoff_feedback): the same.
tradeoff_params <- lapply(setNames(score_diseases, score_diseases), function(disease)
  rep(list(run_params), nrow(tradeoff_feedback)))
# Short names for the panel headings: "delay d" or "re-run", ", corrected" for the
# corrected designs.
feedback_names <- with(tradeoff_feedback, feedback_label(delay, revisions, corrected))
feedback_files <- gsub("[ ,-]", "", feedback_names)    # "delay0", "rerun", "delay0corrected".

# 3. PLOT SETTINGS ---------------------------------------------------
# Labels show the settings that tell methods apart: the leak, H of the learned mixtures, the
# multipliers of the rolling scale (rate grid, weekly starts). Every tracker learns at the
# adaptive rate, adaptive_multiplier times the rolling 90% quantile of its absolute scores
# ("adaptive rate" below). Outer variants show H of the mixture they correct
# (parameter_source in R/03).
method_labels <- function(p) {
  par_of <- function(method, name) method_parameter(p, method, name)
  residual_label <- paste("RMS of", p$median_window)
  base_width <- paste0(round(100 * diff(p$median_base_levels)), "%")
  outer <- function(method) paste0("outer m=", par_of(method, "outer_multiplier"))
  H_of <- function(method) paste0("H=", par_of(method, "H"))
  leak <- paste("leak", p$leak)
  c(original = "Base",
    fixed = "Fixed MultiQT (adaptive rate)",
    leaky = paste0("Leaky MultiQT (adaptive rate, ", leak, ")"),
    polar = paste0("Polar MultiQT (adaptive rate, shared angle at ", p$polar_angle_rate, ")"),
    fixed_log = "Fixed MultiQT, log1p tracker (adaptive rate)",
    leaky_log = paste0("Leaky MultiQT, log1p tracker (adaptive rate, ", leak, ")"),
    ref_op = paste0("Delphi REF-op (sqrt, eta=", par_of("ref_op", "ref_op_multiplier"), "*Q90 of ",
      par_of("ref_op", "ref_op_window"), ", slow ", par_of("ref_op", "ref_op_slow_multiplier"),
      ", leak ", par_of("ref_op", "ref_op_fast_decay"), ")"),
    sqrt_constant = paste0("Delphi flu prod (sqrt per 100k, eta=",
      par_of("sqrt_constant", "sqrt_constant_rate"), ")"),
    oracle_target = "Target oracle (hindsight)",
    sqrt_adaptive = "Sqrt tracker (adaptive rate; REF-op without slow term and leak)",
    leaky_select = paste0("Leaky MultiQT, leak chosen on the last ", p$leak_window,
      " rows (leaks ", paste(p$leak_grid, collapse = ", "), ")"),
    leaky_weighted = paste0("Leaky MultiQT, leak bank: learned common weights + sharing (",
      H_of("leaky_weighted"), ")"),
    uniform = "Rate grid: equal",
    weighted = paste0("Rate grid: learned, no sharing (", H_of("weighted"), ")"),
    weighted_common = paste0("Rate grid: learned, no sharing, common weights (",
      H_of("weighted_common"), ")"),
    shared = paste0("Rate grid: learned + sharing (", H_of("shared"), ")"),
    shared_common = paste0("Rate grid: learned + sharing, common weights (", H_of("shared_common"),
      ")"),
    shared_outer = paste0("Rate grid: sharing + outer (", H_of("shared_outer"), ", ",
      outer("shared_outer"), ")"),
    shared_common_outer = paste0("Rate grid: sharing, common weights + outer (",
      H_of("shared_common_outer"), ", ", outer("shared_common_outer"), ")"),
    restart_persistent = paste0("First start only (m=", p$restart_multiplier, ")"),
    restart_uniform = paste0("Weekly starts: equal (m=", p$restart_multiplier, ")"),
    restart_weighted = paste0("Weekly starts: learned + sharing (m=", p$restart_multiplier, ", ",
      H_of("restart_weighted"), ")"),
    restart_uniform_outer = paste0("Starts equal + outer (", outer("restart_uniform_outer"), ")"),
    restart_weighted_outer = paste0("Starts learned + sharing + outer (",
      H_of("restart_weighted_outer"), ", ", outer("restart_weighted_outer"), ")"),
    restart_recent = paste0("Weekly starts: most recent ", p$restart_recent_k,
      ", learned + sharing (m=", p$restart_multiplier, ", ", H_of("restart_recent"), ")"),
    restart_recent_dual = paste0("Weekly starts: most recent ", p$restart_recent_k,
      ", slow + fast, learned + sharing (m=", paste(par_of("restart_recent_dual",
        "restart_dual_multipliers"), collapse = " + "), ", ", H_of("restart_recent_dual"), ")"),
    score_equal = "Score experts: equal weights",
    score_learned = paste0("Score experts: learned weights per level (", H_of("score_learned"),
      ")"),
    studentized = paste0("Studentized median (", residual_label, ", ", p$median_start,
      " start, adaptive rate)"),
    studentized_base = paste0("Studentized median (base ", base_width,
      " width, normal start, adaptive rate)"),
    studentized_full = paste0("Studentized full base (base ", base_width, " width, adaptive rate)"),
    studentized_level_rms = paste0("Studentized full base (level RMS of ", p$median_window,
      ", adaptive rate)"),
    studentized_power = paste0("Studentized full base ((1 + median)^", p$power_p,
      ", adaptive rate)"),
    studentized_spread = paste0("Studentized full base (spread per level, lambda=",
      p$spread_lambda, ", adaptive rate)"),
    studentized_pit = "Studentized full base (PIT, adaptive rate)",
    median_constant = paste0("Median, constant sigma (", residual_label, ", ", p$median_start,
      " start, adaptive rate)"),
    studentized_zero = paste0("Studentized median (", residual_label,
      ", median start, adaptive rate)"),
    median_constant_zero = paste0("Median, constant sigma (", residual_label,
      ", median start, adaptive rate)"),
    power_flip = paste0("Sign-flip experts: base, power-scale tracker, mirror (",
      H_of("power_flip"), ")"),
    level_flip = paste0("Sign-flip experts: base, level-RMS tracker, mirror (",
      H_of("level_flip"), ")"),
    width_flip = paste0("Sign-flip experts: base, half-IQR tracker, mirror (",
      H_of("width_flip"), ")"),
    phase_power = paste0("Two-phase power scale (decline probability from the last ",
      p$phase_rows, " errors)"),
    phase_oracle = "Two-phase power scale (phase in hindsight)",
    hidden_oracle = "Three free phases, the true phase in hindsight (rise / overshoot 1-4 / tail)",
    phase_angle = paste0("Angle + slow offset (", p$phase_slow, "), probability that the base is ",
      "too high (R/05)"),
    phase_gam = "Three free phases, probabilities from two logistic GAMs (R/05)",
    # The controls of phase_angle (angle_controls in R/03): same power scale, adaptive rate and
    # warmup; each learns from its own issued forecasts.
    setNames(paste0("Power MultiQT (", p$angle_control_rates, "\u00d7 rate",
      ifelse(names(p$angle_control_rates) == "angle_slow_only", "; slow only = p fixed at 1/2",
        ""), ")"), names(p$angle_control_rates)),
    angle_abs = paste0("Angle magnitude + slow offset (", p$phase_slow,
      "; |1 - 2p| in forecast and update: no reversals)"),
    angle_rate_only = paste0("Power MultiQT (probability-dependent rate only: {", p$phase_slow,
      " + (1 - 2p_t)\u00b2} \u00d7 rate at learning, no multiplier at issuance)"),
    # The control of phase_gam (hidden_controls in R/03).
    hidden_uniform = paste("Three phases, equal probabilities 1/3 at issuance and learning",
      "(= one tracker at rate/3)"),
    # The expert banks of the scaled trackers (scaled_methods in R/03), rates in multiples of
    # the rolling scale of their scores: the rate grid and the most recent weekly starts.
    unlist(lapply(names(scale_titles), function(scale) setNames(paste0(scale_titles[[scale]], ": ",
      c("rate grid, equal", paste0("rate grid, learned, common weights (", H_of(paste0(scale,
        "_weighted_common")), ")"), paste0("most recent ", p$restart_recent_k, " starts, equal (m=",
        p$restart_multiplier, ")"), paste0("most recent ", p$restart_recent_k,
        " starts, learned + sharing (m=", p$restart_multiplier, ", ", H_of(paste0(scale,
        "_restart_recent")), ")"))), paste0(scale, c("_uniform", "_weighted_common",
      "_restart_equal", "_restart_recent"))))))
}
# Colours as in the trade-off plots and 06's tree (tradeoff_colours in R/03); the original
# in gray, as the scoring target is drawn in black.
colours <- replace(tradeoff_colours, "original", "gray40")
# The diagnostic pages (diagnostic_groups in R/03): the controls of phase_angle in their own
# colours and line types (not on the trade-off pages or in 06's tree).
colours <- c(colours, diagnostic_colours[setdiff(names(diagnostic_colours), names(colours))])
# Lines as the symbols of the trade-off plots: common weights across quantile levels dashed
# (triangles), + outer MultiQT dotted (squares), common weights + outer dot-dashed (diamonds).
common <- setNames(grepl("_common", names(method_short_labels)), names(method_short_labels))
common[c("score_equal", "leaky_weighted", paste0(names(scale_titles), "_restart_equal"))] <- TRUE
with_outer <- setNames(grepl("_outer$", names(method_short_labels)), names(method_short_labels))
line_types <- ifelse(with_outer, ifelse(common, 4, 3), ifelse(common, 2, 1))
point_shapes <- ifelse(common, 17, 16)
# The method families of the plots: method_groups in R/03_functions.R (shared with 06).
score_units <- count_scale_label(settings$scale_method)
loss_axis_label <- paste0("Quantile loss (", score_units, ")")
mean_loss_axis_label <- paste("Mean", tolower(loss_axis_label))
evaluation_label <- prepared$settings$evaluation_label
window_titles <- c(overall = paste0(toupper(substr(evaluation_label, 1, 1)),
  substring(evaluation_label, 2)),
  before = paste0("Up to peak (weeks -", settings$weeks_before_peak - 1, " to 0)"),
  after = paste0("After peak (weeks 1 to ", settings$weeks_after_peak, ")"))
plot_title <- function(run) paste(run$case$disease, "| horizon", run$case$horizon, "|",
  run$case$location_name, paste0("(", run$case$location, ")"), "| evaluation:",
  evaluation_label, "|",
  if (transform == "log1p") "log1p(counts) updates" else "raw-count updates",
  "| feedback", feedback_label(run$case$feedback_delay, run$case$feedback_revised,
    isTRUE(run$case$feedback_corrected)))
# Plots leave out a method without forecasts here (phase_angle and phase_gam outside the
# pooled locations; two such methods count as twins) and a method whose identical twin is
# drawn in the same plot.
has_forecasts <- function(run, method) any(is.finite(run$predictions[[method]]))
shown_methods <- function(run, methods) {
  methods <- Filter(function(method) has_forecasts(run, method), methods)
  twins <- run$duplicate_of[names(run$duplicate_of) %in% methods]
  setdiff(methods, names(twins)[twins %in% methods])
}
date_ticks <- function(dates) pretty(as.Date(range(dates), origin = "1970-01-01"), n = 6)
# Background of the time plots: the first season (not scored) shaded, dotted lines at the peaks.
mark_time <- function(case, col = "gray60") {
  tuning <- case$target_date[case$period == "tuning"]
  usr <- par("usr")
  if (length(tuning)) rect(min(tuning) - 3.5, usr[3], max(tuning) + 3.5, usr[4], col = "gray93",
    border = NA)
  abline(v = as.numeric(case$peaks$peak_date), col = col, lty = 3)
}

# 4. FORECASTS, WEEKLY QUANTILE LOSS AND HIDDEN OFFSET PER LEVEL ---------
# Each level panel shows the scoring target (score_truth()) and every method's issued
# alpha-quantile; the panels below show that level's weekly quantile loss and every method's
# hidden offset (run$hidden, apply_methods() in R/03): its forecast before the ordering
# projection minus the base, in the units of the forecasts (studentized trackers: sigma_t
# times their offset; mixtures: their experts' unprojected forecasts averaged with the issued
# weights). One page per run and method group; labels: method_labels() of the runs' settings.
blocks <- matrix(0L, 9, 3)
for (b in seq_along(plot_levels)) {
  r <- (b - 1L) %/% 3L
  blocks[3L * r + 1:3, (b - 1L) %% 3L + 1L] <- 3L * b - 2:0
}
# The diagnostic groups (diagnostic_groups in R/03: phase_angle and its controls) follow the
# method groups; their methods keep their identity when forecasts coincide: a method identical
# to another (duplicate_of) is drawn and its legend entry names both.
page_groups <- c(method_groups, diagnostic_groups)
draw_forecast_pages <- function(runs, labels) for (run in runs) for (group_name in
  names(page_groups)) {
  truth_label <- score_truth_label(settings$score_target, run$case$feedback_delay)
  truth_legend <- paste0(toupper(substr(truth_label, 1, 1)), substring(truth_label, 2))
  diagnostic <- group_name %in% names(diagnostic_groups)
  method_names <- if (diagnostic) Filter(function(method) has_forecasts(run, method),
    page_groups[[group_name]]) else shown_methods(run, page_groups[[group_name]])
  # No page for a group whose own methods have no forecasts here (phase_angle and phase_gam at
  # the US and other locations outside the pooled ones).
  own <- if (diagnostic) setdiff(page_groups[[group_name]], "original") else
    names(home_group)[home_group == group_name]
  if (!any(vapply(own, has_forecasts, logical(1), run = run))) next
  lty_of <- if (diagnostic) replace(line_types, names(diagnostic_line_types),
    diagnostic_line_types) else line_types
  legend_labels <- labels[method_names]
  if (diagnostic) for (method in intersect(names(run$duplicate_of), method_names))
    legend_labels[method] <- paste0(legend_labels[method], " (identical to ",
      method_short_labels[[run$duplicate_of[[method]]]], ")")
  layout(rbind(blocks, 3L * length(plot_levels) + 1L), heights = c(rep(c(2, 1, 1), 3), .45))
  par(oma = c(1.5, 0, 4, 0), mgp = c(2.4, .6, 0), cex = .85)
  dates <- run$case$target_date
  ticks <- date_ticks(dates)
  for (level in plot_levels) {
    j <- match(level, run$case$alpha)
    values <- vapply(method_names, function(method) run$predictions[[method]][, j], numeric(length(dates)))
    losses <- vapply(method_names, function(method) run$weekly[[method]]$loss[, j], numeric(length(dates)))
    hidden <- vapply(method_names, function(method) run$hidden[[method]][, j], numeric(length(dates)))
    broken <- break_gaps(dates, values, run$truth, losses, hidden)   # Lines break at the summer 2024 gap.
    par(mar = c(1, 4.6, 2, 1))
    plot(dates, run$truth, type = "n", ylim = range(0, run$truth, values, na.rm = TRUE),
      xaxt = "n", xlab = "", ylab = paste0("Hospitalizations\n(", score_units, ")"),
      main = paste("alpha =", level))
    mark_time(run$case)
    for (method in method_names) lines(broken$dates, broken[[2]][, method], col = colours[method],
      lty = lty_of[method], lwd = 1.3)
    lines(broken$dates, broken[[3]], col = "black", lwd = .7)
    points(dates, run$truth, pch = 16, cex = .45)
    par(mar = c(.4, 4.6, .7, 1))
    plot(dates, losses[, 1], type = "n", ylim = c(0, max(1e-8, losses, na.rm = TRUE)),
      xaxt = "n", xlab = "", ylab = "Quantile\nloss")
    mark_time(run$case)
    for (method in method_names) lines(broken$dates, broken[[4]][, method], col = colours[method],
      lty = lty_of[method], lwd = 1.1)
    # The base's hidden offset is 0: its gray line is the zero line.
    par(mar = c(2.6, 4.6, .4, 1))
    plot(dates, hidden[, 1], type = "n", ylim = range(0, hidden, na.rm = TRUE), xaxt = "n",
      xlab = "", ylab = "Hidden\noffset")
    axis.Date(1, at = ticks, format = "%b %Y", cex.axis = .85)
    mark_time(run$case)
    for (method in method_names) lines(broken$dates, broken[[5]][, method], col = colours[method],
      lty = lty_of[method], lwd = 1.1)
  }
  par(mar = c(0, 0, 0, 0))
  plot.new()
  # Column-wise widths, so long labels fit; trailing spaces keep a gap between columns.
  legend("center", paste0(c(truth_legend, legend_labels), "    "),
    col = c("black", colours[method_names]), lty = c(NA, lty_of[method_names]),
    pch = c(16, rep(NA, length(method_names))), lwd = 2, ncol = if (diagnostic) 3 else 4,
    bty = "n", text.width = NA)
  mtext(paste(plot_title(run), "|", group_name), side = 3, outer = TRUE, line = 2, font = 2, cex = 1.15)
  mtext(paste("Issued alpha-quantile forecasts, their weekly quantile loss against the",
    truth_label, "and hidden offset in", score_units,
    "| Vertical dotted lines: peaks | Gray: first season (not scored)"),
    side = 3, outer = TRUE, line = .5)
  mtext(paste("Hidden offset: the forecast before the ordering projection minus the base",
    "(mixtures: their experts' averaged with the issued weights)"), side = 1, outer = TRUE,
    line = .3, cex = .9)
}

# 5. ISSUED WEIGHTS OVER TIME ---------------------------------------
# One page per location and expert bank, one column per mixture. Rows alpha = 0.1-0.9: one
# weight vector per quantile level; below alpha = 0.2, 0.5 and 0.8, that level's forecasts:
# the latest reported counts (black), every expert in its weight colour in the weeks the
# mixture weighs it (the most recent weekly starts: only the copies in use) and the issued
# mixture (a thin dashed line in its colour of the other plots, so that it hides none of
# them). Last two rows 'All levels': the column's
# mixture with one weight vector for all levels (the mixture itself, or its common-weight
# variant): its weights and its forecasts at alpha = 0.5. The weights mix the forecasts
# before crossing repair or an outer correction; the outer methods keep their underlying
# ensemble's weights. Expert colours: the base gray, the rate grid by multiplier, the weekly
# starts in one palette per multiplier from dark (first start) to light (last start), the
# score experts in one qualitative palette. A mixture with one weight vector for all levels
# (the equal weights of the score experts) shows it in every level row and in the rows 'All
# levels'.
weight_forecast_levels <- c(.2, .5, .8)
common_forecast_level <- .5
weight_pages <- list(
  "Frozen rate-grid weights" = data.frame(method = c("uniform", "weighted", "shared"),
    common_method = c("uniform", "weighted_common", "shared_common"),
    title = c("Equal weights", "Learned, no sharing", "Learned + sharing")),
  "Score-based expert weights" = data.frame(
    method = c("score_equal", "score_learned"), common_method = NA,
    title = c("Equal weights", "Learned weights")),
  "Weekly-start weights" = data.frame(
    method = c("restart_uniform", "restart_weighted", "restart_recent"),
    common_method = NA, title = c("Equal weights", "Learned + sharing",
      "Most recent starts: learned + sharing")),
  "Weekly-start weights: slow + fast copies" = data.frame(method = "restart_recent_dual",
    common_method = NA, title = "Most recent starts, slow + fast: learned + sharing"),
  "Leak bank weights" = data.frame(method = "leaky_weighted", common_method = NA,
    title = "Leak bank: learned common weights + sharing"),
  "Sign-flip expert weights" = data.frame(method = flip_methods, common_method = NA,
    title = c("Power scale", "Level RMS", "Base width")))
# The expert banks of the scaled trackers (scaled_methods in R/03): per scale a rate-grid
# page and a weekly-start page (its name starts with "Weekly-start weights").
weight_pages <- c(weight_pages, unlist(lapply(names(scale_titles), function(scale) setNames(list(
  data.frame(method = paste0(scale, c("_uniform", "_weighted_common")), common_method = NA,
    title = c("Equal weights", "Learned, common weights")),
  data.frame(method = paste0(scale, c("_restart_equal", "_restart_recent")), common_method = NA,
    title = c("Most recent starts: equal", "Most recent starts: learned + sharing"))),
  c(paste0(scale_titles[[scale]], ": rate-grid weights"),
    paste0("Weekly-start weights: ", sub("^(Power|Spread)", "\\L\\1", scale_titles[[scale]],
      perl = TRUE))))), recursive = FALSE))
# Experts named by their methods where they are methods (the score experts).
expert_names <- function(experts) ifelse(experts %in% names(method_short_labels),
  method_short_labels[experts], experts)
restart_palettes <- c("Purples 3", "Blues 3", "Reds 3", "Oranges", "Greens 3")  # By multiplier.
weekly_start_page <- function(page) startsWith(page, "Weekly-start weights")
# The weekly-start copies a mixture weighs, from their names ("start=<date>;m=<multiplier>").
start_copies <- function(run, method) {
  experts <- dimnames(run$expert_forecasts[[method]])[[2]]
  data.frame(expert = experts, start_date = as.Date(sub("^start=([^;]+);.*$", "\\1", experts)),
    multiplier = as.numeric(sub("^.*;m=", "", experts)))
}
# The colour of every expert of a page (its experts: those of its first mixture `method`),
# named by expert, in stacking order (bottom first).
expert_fills <- function(run, page, method) {
  if (!weekly_start_page(page)) {
    experts <- dimnames(run$expert_forecasts[[method]])[[2]]
    return(setNames(c("gray45", hcl.colors(length(experts) - 1L,
      if (page == "Score-based expert weights") "Dark 3" else "Viridis")), experts))
  }
  experts <- start_copies(run, method)
  experts <- experts[order(experts$multiplier, experts$start_date), ]
  multipliers <- unique(experts$multiplier)
  stopifnot(length(multipliers) <= length(restart_palettes))
  # Sequential palettes run dark to light; drop the lightest quarter.
  setNames(unlist(lapply(seq_along(multipliers), function(i) {
    n <- sum(experts$multiplier == multipliers[i])
    hcl.colors(ceiling(4 / 3 * n), restart_palettes[i])[seq_len(n)]
  })), experts$expert)
}
plot_weight_distribution <- function(run, weights, fills, title, row_label, first_column, last_row,
                                     dates = run$case$target_date) {
  times <- as.numeric(dates)
  par(mar = c(if (last_row) 2.4 else .3, if (first_column) first_margin else 2.2, 1.5, .6))
  plot(NA, xlim = range(times) + c(-.5, .5) * 7, ylim = c(0, 1),
    xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n", xlab = "",
    ylab = if (first_column) row_label else "", main = title)
  # Full-week bars, widened by 2% so neighbours overlap and no seam shows between them.
  # Filled rounds are drawn lighter.
  if (ncol(weights) <= 40L) {
    bottom <- numeric(length(times))
    for (j in seq_len(ncol(weights))) {
      top <- bottom + weights[, j]
      rect(times - .52 * 7, bottom, times + .52 * 7, top,
        col = ifelse(run$case$filled, adjustcolor(fills[j], .45), fills[j]), border = NA)
      bottom <- top
    }
  } else {
    # Many experts (weekly starts): one image with a column of 500 pixels per target week
    # (blank without a forecast) instead of a rectangle per expert and week; an expert below
    # 1/500 of the weight drops out.
    pixels <- (500:1 - .5) / 500                         # Top pixel first.
    week <- round((times - min(times)) / 7) + 1
    stopifnot(all(abs(times - min(times) - 7 * (week - 1)) < 1e-6))   # Weekly targets.
    image <- matrix("transparent", length(pixels), max(week))
    for (t in which(rowSums(is.na(weights)) == 0)) {
      shades <- if (run$case$filled[t]) adjustcolor(fills, .45) else fills
      column <- shades[findInterval(pixels, c(0, cumsum(weights[t, ])), left.open = TRUE)]
      column[is.na(column)] <- "transparent"             # Above the total weight.
      image[, week[t]] <- column
    }
    rasterImage(as.raster(image), min(times) - .5 * 7, 0, max(times) + .5 * 7, 1,
      interpolate = FALSE)
  }
  abline(h = .5, col = adjustcolor("white", .6), lty = 3)
  abline(v = as.numeric(run$case$peaks$peak_date), col = "gray30", lty = 3)
  axis(2, at = c(0, .5, 1), las = 1, cex.axis = .75)
  if (last_row) axis.Date(1, at = date_ticks(dates), format = "%b %Y", cex.axis = .8)
  box(col = "gray70")
}
# One level's forecasts of a mixture: every expert in its weight colour, drawn only in the
# weeks the mixture weighs it (a copy of the most recent weekly starts leaves with its
# weight), the issued mixture (a thin dashed line in its colour, so that it hides none of the
# experts) and the latest reported counts. key: name the mixture in the panel; title: the
# column title (first row of a page).
mixture_lwd <- 1.2
mixture_lty <- "22"
# The experts' forecasts of a mixture at level index a (weeks x experts), missing in the
# weeks without weight (before a copy's admission, after its retirement): only what the
# mixture uses is drawn and sets the axes.
weighted_experts <- function(run, method, a) {
  experts <- run$expert_forecasts[[method]]
  experts <- matrix(experts[, , a], nrow(experts), dimnames = dimnames(experts)[1:2])
  weights <- run$weights[[method]]
  weights <- matrix(weights[, , if (per_level(run, method)) a else 1], nrow(weights),
    dimnames = dimnames(weights)[1:2])[, colnames(experts), drop = FALSE]
  stopifnot(identical(dim(weights), dim(experts)))
  experts[which(weights == 0)] <- NA
  experts
}
plot_mixture_forecasts <- function(run, method, level, fills, ylim, row_label, first_column,
                                   key, title = "") {
  dates <- run$case$target_date
  times <- as.numeric(dates)
  a <- match(level, run$case$alpha)
  experts <- weighted_experts(run, method, a)
  truth <- run$case$truth_latest / run$scaling$scale
  par(mar = c(2.2, if (first_column) first_margin else 2.2, if (nzchar(title)) 1.5 else .5, .6))
  plot(NA, xlim = range(times) + c(-.5, .5) * 7, ylim = ylim, xaxs = "i", xaxt = "n",
    xlab = "", ylab = if (first_column) row_label else "", las = 1, cex.axis = .75,
    main = title)
  abline(v = as.numeric(run$case$peaks$peak_date), col = "gray30", lty = 3)
  broken <- break_gaps(dates, experts, run$predictions[[method]][, a], truth)   # Gaps break lines.
  many <- max(rowSums(!is.na(experts))) > 40L          # Experts drawn in the same week.
  for (k in seq_len(ncol(experts))) lines(broken$dates, broken[[2]][, k],
    col = adjustcolor(fills[colnames(experts)[k]], if (many) .6 else .9), lwd = if (many) .35 else .8)
  lines(broken$dates, broken[[3]], col = colours[[method]], lwd = mixture_lwd, lty = mixture_lty)
  lines(broken$dates, broken[[4]], col = "black", lwd = .8)
  points(dates, truth, pch = 16, cex = .4)
  if (key) legend("topleft", method_short_labels[method], col = colours[[method]],
    lwd = mixture_lwd, lty = mixture_lty, seg.len = 3, bty = "o", box.col = NA,
    bg = adjustcolor("white", .85), cex = .75, inset = c(.005, .02))
  axis.Date(1, at = date_ticks(dates), format = "%b %Y", cex.axis = .75)
  box(col = "gray70")
}
# Key of the weekly starts: one ramp per multiplier, first start (dark) to last start (light).
draw_start_ramps <- function(experts, fills) {
  multipliers <- sort(unique(experts$multiplier))
  for (i in seq_along(multipliers)) {
    starts <- experts[experts$multiplier == multipliers[i], ]
    names <- intersect(names(fills), starts$expert)          # First start first.
    y <- .8 - (i - 1) * .3
    x <- seq(.17, .37, length.out = length(names) + 1L)
    rect(x[-length(x)], y - .1, x[-1], y + .1, col = fills[names], border = NA)
    text(.165, y, paste0("Weekly starts, m=", multipliers[i]), adj = 1, cex = .95)
    text(.375, y, paste("first start", format(min(starts$start_date), "%b %Y"), "(dark) to last",
      format(max(starts$start_date), "%b %Y"), "(light)"), adj = 0, cex = .85)
  }
}
# Rows of a page: each level's weights (only if a mixture of the page has one weight vector
# per level; a mixture with one vector for all levels shows it at every level), below 0.2,
# 0.5 and 0.8 the forecasts at that level, then the mixture with one weight vector for all
# levels of each column (the column's mixture, or its common-weight variant): its weights
# and its forecasts at alpha = 0.5.
row_inches <- c(weights = 1.25, forecasts = 2.3, common = 1.25, common_forecasts = 2.3)
axis_inches <- .45            # Added to a last weight row for its date axis.
first_margin <- 5             # Left margin (lines) of the first column: three-line row labels.
row_labels <- function(kind, level) switch(kind,
  weights = paste("alpha =", level),
  forecasts = paste0("Forecast, alpha = ", level, "\n(", score_units, ")"),
  common = "All levels:\nweights",
  common_forecasts = paste0("All levels:\nforecast, alpha = ", level, "\n(", score_units, ")"))
weight_page_height <- sum(row_inches[c(rep("weights", length(plot_levels)),
  rep("forecasts", length(weight_forecast_levels)), "common", "common_forecasts")]) +
  axis_inches + 1.2 + 3.7
per_level <- function(run, method) dim(run$weights[[method]])[3] > 1L
# The mixture of a column with one weight vector for all levels: the column's own, or its
# common-weight variant (NA: none).
common_mixture <- function(run, method, common_method)
  if (!per_level(run, method)) method else if (!is.na(common_method) &&
    common_method %in% names(run$weights)) common_method else NA_character_
page_rows <- function(run, columns, common_mixtures) {
  common <- !vapply(columns$method, function(m) per_level(run, m), logical(1))
  kind <- level <- NULL
  for (a in plot_levels) {
    shown <- c(if (!all(common)) "weights", if (a %in% weight_forecast_levels) "forecasts")
    kind <- c(kind, shown)
    level <- c(level, rep(a, length(shown)))
  }
  if (any(!is.na(common_mixtures))) {
    kind <- c(kind, "common", "common_forecasts")
    level <- c(level, NA, common_forecast_level)
  }
  data.frame(kind, level)
}
# An empty cell with the margins of a weight panel: the column title in a page's first row
# and the row label in its first column, so empty mixtures never hide them.
blank_cell <- function(title, label, first_column) {
  par(mar = c(.3, if (first_column) first_margin else 2.2, 1.5, .6))
  plot.new()
  if (nzchar(title)) title(main = title)
  if (first_column) mtext(label, side = 2, line = 2, cex = .9)
}
draw_weight_pages <- function(runs) for (run in runs) {
  for (page in names(weight_pages)) {
  columns <- weight_pages[[page]]
  columns <- columns[columns$method %in% names(run$weights), ]
  if (!nrow(columns)) next
  fills <- expert_fills(run, page, columns$method[1])
  common_mixtures <- vapply(seq_len(nrow(columns)), function(j)
    common_mixture(run, columns$method[j], columns$common_method[j]), "")
  rows <- page_rows(run, columns, common_mixtures)
  last_row <- nrow(rows)
  # One axis per forecast level, shared by its rows and columns.
  limits <- lapply(setNames(weight_forecast_levels, weight_forecast_levels), function(level) {
    a <- match(level, run$case$alpha)
    shown <- c(columns$method, if (level == common_forecast_level) na.omit(common_mixtures))
    range(run$case$truth_latest / run$scaling$scale, lapply(shown, function(m)
      c(weighted_experts(run, m, a), run$predictions[[m]][, a])), finite = TRUE)
  })
  panel_ids <- matrix(seq_len(nrow(rows) * nrow(columns)), ncol = nrow(columns), byrow = TRUE)
  # Rows in inches; a shorter page keeps the free space below its key.
  heights <- c(row_inches[rows$kind], 1.2)
  if (rows$kind[last_row] %in% c("weights", "common"))
    heights[last_row] <- heights[last_row] + axis_inches
  layout(rbind(panel_ids, max(panel_ids) + 1L, max(panel_ids) + 2L),
    heights = c(lcm(2.54 * heights), 1))
  par(oma = c(4.8, .8, 5.2, .8), mgp = c(2, .4, 0), cex = .9)
  for (row in seq_len(nrow(rows))) for (j in seq_len(nrow(columns))) {
    kind <- rows$kind[row]
    level <- rows$level[row]
    label <- row_labels(kind, level)
    title <- if (row == 1L) columns$title[j] else ""
    # The rows 'All levels' show the column's mixture with one weight vector for all levels.
    method <- if (kind %in% c("common", "common_forecasts")) common_mixtures[j] else
      columns$method[j]
    if (is.na(method)) {                                 # No such mixture in this column.
      blank_cell(title, label, j == 1L)
      next
    }
    if (kind %in% c("forecasts", "common_forecasts")) {
      plot_mixture_forecasts(run, method, level, fills, limits[[as.character(level)]], label,
        j == 1L, key = kind == "common_forecasts" || level == weight_forecast_levels[1], title)
      next
    }
    # A mixture with one weight vector for all levels: that vector at every level.
    weights <- run$weights[[method]]
    weights <- matrix(weights[, , if (kind == "weights" && per_level(run, method))
      match(level, run$case$alpha) else 1], nrow(weights), dimnames = dimnames(weights)[1:2])
    stack <- intersect(names(fills), colnames(weights))
    stopifnot(length(stack) == ncol(weights))
    plot_weight_distribution(run, weights[, stack, drop = FALSE], fills[stack], title, label,
      first_column = j == 1L, last_row = row == last_row)
  }
  par(mar = c(0, 0, 0, 0))
  plot.new()
  if (weekly_start_page(page)) draw_start_ramps(start_copies(run, columns$method[1]), fills)
  else legend(0, .5, expert_names(names(fills)), fill = fills, border = NA, yjust = .5,
    ncol = ceiling(length(fills) / 2), bty = "n", cex = .95,
    title = "Experts: weights and forecasts", title.adj = 0, title.font = 2)
  legend(1, .5, c("Latest reported counts", "Each expert, while weighted: its weight colour",
    "Mixture: dashed, in the colour of its method"), xjust = 1, yjust = .5,
    col = c("black", "gray55", "gray25"), lwd = c(.8, .8, mixture_lwd),
    lty = c("solid", "solid", mixture_lty), seg.len = 3, pch = c(16, NA, NA), pt.cex = .6,
    bty = "n", cex = .95)
  plot.new()                                             # The free space of a shorter page.
  mtext(page, side = 3, outer = TRUE, line = 2.4, font = 2, cex = 1.3)
  mtext(plot_title(run), side = 3, outer = TRUE, line = .9, cex = .9)
  mtext("Target date | Weight at issuance for each target | Vertical dotted lines: peaks",
    side = 1, outer = TRUE, line = .4, cex = .85)
  mtext(paste("Rows alpha = 0.1-0.9: the weights of each level (one weight vector for all",
    "levels: the same at every level); below alpha = 0.2, 0.5 and 0.8 the forecasts at that",
    "level (after crossing repair, before any outer correction)."), side = 1, outer = TRUE,
    line = 1.6, cex = .8)
  if ("common" %in% rows$kind) mtext(paste("Rows 'All levels': the mixture with one weight",
    "vector for all levels (the column's mixture, or its common-weight variant), learned from",
    "the mean quantile loss over the levels (equal weights: not learned); its weights and its",
    "forecasts at alpha =", paste0(common_forecast_level, ".")), side = 1, outer = TRUE,
    line = 2.7, cex = .8)
  base_label <- c(cmu_submission = "CMU", windowed_seasonal = "windowed_seasonal")[[run$case$base_name]]
  if (any(run$case$filled)) mtext(paste("Lighter bars: rounds without a", base_label,
    "forecast, filled with the latest earlier", base_label, "forecast of the same target week."),
    side = 1, outer = TRUE,
    line = 3.8, cex = .8)
  }
  draw_component_page(run)
  for (method in phase_models) draw_hidden_page(run, method)
}

# Angle + slow offset: probability and contributions, after a location's weight pages (the
# issued components of phase_angle, phase_weighted_multiqt(diagnostics = TRUE) in R/03). Top:
# p_t and 1 - 2p_t, the probability of each issue week and its multiplier. Per level 0.1-0.9
# the signed additive corrections in the plotted units: the slow offset sigma_t c_t, the angle
# contribution sigma_t (1 - 2 p_t) u_t, their sum before the ordering projection, the issued
# correction q_t - b_t and the ordering adjustment (issued minus the sum; drawn where nonzero,
# attributed to neither). They are not mixture weights: they need not sum to one, and u_t is
# signed, so a positive multiplier does not mean a positive correction. Below alpha = 0.2, 0.5
# and 0.8: the base, the issued forecast and the scoring target. Re-run: every week from that
# week's replay (rerun_methods()). No page without phase inputs (the US).
component_colours <- c(slow = "#0072B2", angle = "#E69F00", sum = "black", issued = "gray60",
  adjustment = "#C0392B")
component_inches <- c(probability = 2.1, multiplier = 2.1, level = 4.3, forecast = 3.5,
  key = 1.3)
draw_component_page <- function(run, method = "phase_angle") {
  d <- run$diagnostics[[method]]
  if (is.null(d) || !isTRUE(d$available)) return(invisible(NULL))
  dates <- run$case$target_date
  ticks <- date_ticks(dates)
  p <- as.numeric(d$p)
  m <- 1 - 2 * p
  slow <- matrix(d$components[, "shared", ], length(dates))
  angle <- matrix(d$components[, "flip", ], length(dates))
  total <- slow + angle
  base <- matrix(d$base, length(dates))
  issued <- matrix(d$issued, length(dates))
  correction <- issued - base
  adjustment <- matrix(d$adjustment, length(dates))
  adjustment[!is.finite(adjustment) | abs(adjustment) < 1e-9] <- NA
  broken <- break_gaps(dates, p, m, slow, angle, total, correction, adjustment, base, issued,
    run$truth)
  b <- broken$dates
  heights <- component_inches[c("probability", "multiplier", rep("level", 3), "forecast", "key")]
  ids <- rbind(1, 2, matrix(3:11, 3, byrow = TRUE), 12:14, 15, 16)
  layout(ids, heights = c(lcm(2.54 * heights), 1))
  par(oma = c(4.8, .8, 5.2, .8), mgp = c(2.2, .5, 0), cex = .9)
  time_panel <- function(ylim, ylab, main = "", axis_dates = FALSE, margin_bottom = .6) {
    par(mar = c(if (axis_dates) 2.3 else margin_bottom, 5, if (nzchar(main)) 1.6 else .6, .8))
    plot(dates, rep(NA, length(dates)), ylim = ylim, xaxt = "n", xlab = "", ylab = ylab,
      main = main, las = 1, cex.axis = .8)
    mark_time(run$case)
    if (axis_dates) axis.Date(1, at = ticks, format = "%b %Y", cex.axis = .8)
  }
  time_panel(0:1, "p_t (probability\nbase too high)")
  abline(h = .5, col = "gray40", lty = 2)
  lines(b, broken[[2]], col = colours[["phase_angle"]], lwd = 1.4)
  points(dates, p, pch = 16, cex = .35, col = colours[["phase_angle"]])
  time_panel(c(-1, 1), "1 - 2p_t\n(angle multiplier)", axis_dates = TRUE)
  abline(h = 0, col = "gray40", lty = 2)
  lines(b, broken[[3]], col = colours[["phase_angle"]], lwd = 1.4)
  for (k in seq_along(plot_levels)) {
    j <- match(plot_levels[k], run$case$alpha)
    ylim <- range(0, slow[, j], angle[, j], total[, j], correction[, j], adjustment[, j],
      finite = TRUE)
    time_panel(ylim, if (k %% 3 == 1) paste0("Correction\n(", score_units, ")") else "",
      paste("alpha =", plot_levels[k]), axis_dates = TRUE)
    abline(h = 0, col = "gray40")
    lines(b, broken[[7]][, j], col = component_colours[["issued"]], lwd = 3.2)
    lines(b, broken[[4]][, j], col = component_colours[["slow"]], lwd = 1.3)
    lines(b, broken[[5]][, j], col = component_colours[["angle"]], lwd = 1.3)
    lines(b, broken[[6]][, j], col = component_colours[["sum"]], lwd = .9, lty = 2)
    lines(b, broken[[8]][, j], col = component_colours[["adjustment"]], lwd = .8)
    points(dates, adjustment[, j], col = component_colours[["adjustment"]], pch = 16, cex = .3)
  }
  for (level in weight_forecast_levels) {
    j <- match(level, run$case$alpha)
    time_panel(range(base[, j], issued[, j], run$truth, finite = TRUE),
      if (level == weight_forecast_levels[1]) paste0("Forecast\n(", score_units, ")") else "",
      paste("Forecast, alpha =", level), axis_dates = TRUE)
    lines(b, broken[[9]][, j], col = colours[["original"]], lwd = 1.1)
    lines(b, broken[[10]][, j], col = colours[["phase_angle"]], lwd = 1.3)
    lines(b, broken[[11]], col = "black", lwd = .7)
    points(dates, run$truth, pch = 16, cex = .35)
  }
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", c("Slow offset sigma_t c_t", "Angle contribution sigma_t (1 - 2p_t) u_t",
    "Sum of the two (before the ordering projection)", "Issued correction q_t - b_t",
    "Ordering adjustment: issued minus the sum (where nonzero)", "Base", method_short_labels[[method]],
    "Scoring target"), col = c(component_colours, colours[["original"]], colours[[method]], "black"),
    lwd = c(1.3, 1.3, .9, 3.2, .8, 1.1, 1.3, .7), lty = c(1, 1, 2, 1, 1, 1, 1, 1),
    pch = c(NA, NA, NA, NA, 16, NA, NA, 16), pt.cex = .5, ncol = 3, bty = "n", cex = .95)
  plot.new()                                             # The free space of the page.
  mtext("Angle + slow offset: probability and contributions", side = 3, outer = TRUE,
    line = 2.4, font = 2, cex = 1.3)
  mtext(plot_title(run), side = 3, outer = TRUE, line = .9, cex = .9)
  mtext(paste("Issued at each target date (re-run: from that week's replay). Corrections in",
    score_units, "on the power scale of the tracker: signed additive parts, not weights; u_t is",
    "signed, so a positive multiplier need not give a positive correction."), side = 1,
    outer = TRUE, line = .4, cex = .82)
  mtext(paste("Probability source:", d$source, "| Vertical dotted lines: peaks | Gray: first",
    "season (not scored) | The ordering adjustment belongs to neither component."), side = 1,
    outer = TRUE, line = 1.6, cex = .82)
}

# Three phases: probability and contributions, after the angle page, for phase_gam (the issued
# components, phase_weighted_multiqt(diagnostics = TRUE) in
# R/03; notes, "Three phases"). Top: the issued probabilities P_t^k of rise, overshoot and tail. Below, the
# feedback assigned to each phase: per learning week t, summed over the rows s learned that
# week, the learning weights W_{s,t}^k (solid) and the probabilities P_s^k those rows were
# issued with (dashed); re-run: the totals of the replay at each cutoff, which re-learns every
# row reported by then with the weights known then. Per level 0.2, 0.5 and 0.8: the learned
# states u_t^{k,alpha} (standardized: before sigma_t and the probabilities); the signed
# contributions sigma_t P_t^k u_t^{k,alpha} in the plotted units, positive parts stacked above
# zero and negative parts below, so cancellation stays visible, with their sum (the forecast
# before the ordering projection minus the base), the issued correction q_t - b_t and the
# ordering adjustment; and the forecasts (base, issued, scoring target). Re-run: every week
# from that week's replay. No page without phase inputs (the US).
phase_colours <- c(rise = "#0072B2", overshoot = "#D55E00", tail = "#009E73")
hidden_inches <- c(probability = 2.6, assigned = 3, states = 4.4, contributions = 5.6,
  forecast = 4.4, key = 1.8)
draw_hidden_page <- function(run, method) {
  d <- run$diagnostics[[method]]
  if (is.null(d) || !isTRUE(d$available)) return(invisible(NULL))
  dates <- run$case$target_date
  n <- length(dates)
  ticks <- date_ticks(dates)
  phases <- dimnames(d$states)[[2]]
  colour_of <- phase_colours[phases]
  P <- matrix(d$P, n, dimnames = list(NULL, phases))
  # Feedback assigned to each phase; NA in weeks without learned rows.
  rows_learned <- as.numeric(d$learn_rows)
  learned <- matrix(d$learn_weights, n)
  issued_with <- matrix(d$learn_issued, n)
  learned[!(rows_learned > 0), ] <- NA
  issued_with[!(rows_learned > 0), ] <- NA
  base <- matrix(d$base, n)
  issued <- matrix(d$issued, n)
  correction <- issued - base
  total <- matrix(d$raw, n) - base
  adjustment <- matrix(d$adjustment, n)
  adjustment[!is.finite(adjustment) | abs(adjustment) < 1e-9] <- NA
  broken <- break_gaps(dates, P, learned, issued_with)
  b <- broken$dates
  rerun <- isTRUE(run$case$feedback_revised)
  heights <- hidden_inches[c("probability", "assigned", "states", "contributions", "forecast",
    "key")]
  layout(rbind(1, 2, 3:5, 6:8, 9:11, 12, 13), heights = c(lcm(2.54 * heights), 1))
  par(oma = c(4.8, .8, 5.2, .8), mgp = c(2.2, .5, 0), cex = .9)
  time_panel <- function(ylim, ylab, main = "") {
    par(mar = c(2.3, 5, if (nzchar(main)) 1.6 else .6, .8))
    plot(dates, rep(NA, n), ylim = ylim, xaxt = "n", xlab = "", ylab = ylab, main = main,
      las = 1, cex.axis = .8)
    mark_time(run$case)
    axis.Date(1, at = ticks, format = "%b %Y", cex.axis = .8)
  }
  time_panel(0:1, "P_t^k (issued\nprobability)")
  for (k in seq_along(phases)) lines(b, broken[[2]][, k], col = colour_of[k], lwd = 1.4)
  time_panel(range(0, learned, issued_with, finite = TRUE), if (rerun)
    "Feedback weight\n(replay at cutoff)" else "Feedback weight\n(rows learned)")
  for (k in seq_along(phases)) {
    lines(b, broken[[4]][, k], col = colour_of[k], lwd = 1, lty = 2)
    lines(b, broken[[3]][, k], col = colour_of[k], lwd = 1.4)
    points(dates, learned[, k], col = colour_of[k], pch = 16, cex = .35)
  }
  levels_shown <- weight_forecast_levels
  for (level in levels_shown) {
    j <- match(level, run$case$alpha)
    states <- matrix(d$states[, , j], n)
    sb <- break_gaps(dates, states)
    time_panel(range(0, states, finite = TRUE), if (level == levels_shown[1])
      "State u_t^k\n(standardized)" else "", paste("Learned states, alpha =", level))
    abline(h = 0, col = "gray40")
    for (k in seq_along(phases)) lines(sb$dates, sb[[2]][, k], col = colour_of[k], lwd = 1.3)
  }
  for (level in levels_shown) {
    j <- match(level, run$case$alpha)
    parts <- matrix(d$components[, , j], n)
    up <- t(apply(pmax(parts, 0), 1, cumsum))
    down <- t(apply(pmin(parts, 0), 1, cumsum))
    cb <- break_gaps(dates, total[, j], correction[, j])
    time_panel(range(0, up, down, correction[, j], adjustment[, j], finite = TRUE),
      if (level == levels_shown[1]) paste0("Contribution\n(", score_units, ")") else "",
      paste("Contributions, alpha =", level))
    abline(h = 0, col = "gray40")
    x <- as.numeric(dates)
    for (k in seq_along(phases)) {
      lower_up <- if (k == 1) 0 else up[, k - 1]
      lower_down <- if (k == 1) 0 else down[, k - 1]
      fill <- adjustcolor(colour_of[k], alpha.f = .8)
      rect(x - 2.6, lower_up, x + 2.6, up[, k], col = fill, border = NA)
      rect(x - 2.6, lower_down, x + 2.6, down[, k], col = fill, border = NA)
    }
    lines(cb$dates, cb[[3]], col = adjustcolor("gray30", alpha.f = .55), lwd = 3)
    lines(cb$dates, cb[[2]], col = "black", lwd = .9, lty = 2)
    points(dates, adjustment[, j], col = component_colours[["adjustment"]], pch = 16, cex = .4)
  }
  for (level in levels_shown) {
    j <- match(level, run$case$alpha)
    fb <- break_gaps(dates, base[, j], issued[, j], run$truth)
    time_panel(range(base[, j], issued[, j], run$truth, finite = TRUE),
      if (level == levels_shown[1]) paste0("Forecast\n(", score_units, ")") else "",
      paste("Forecast, alpha =", level))
    lines(fb$dates, fb[[2]], col = colours[["original"]], lwd = 1.1)
    lines(fb$dates, fb[[3]], col = colours[[method]], lwd = 1.3)
    lines(fb$dates, fb[[4]], col = "black", lwd = .7)
    points(dates, run$truth, pch = 16, cex = .35)
  }
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend(0, .5, phases, fill = adjustcolor(colour_of, alpha.f = .8), border = NA, yjust = .5,
    bty = "n", cex = .95, title = "Phases", title.adj = 0, title.font = 2)
  legend(.5, .5, c(if (rerun) "Learning weights W_{s,t} of the replay at each cutoff (solid)"
    else "Learning weights W_{s,t}, summed over the rows learned that week (solid)",
    "Issuance probabilities P_s of the same rows (dashed)",
    "Sum of the contributions (before the ordering projection)", "Issued correction q_t - b_t",
    "Ordering adjustment: issued minus the sum (where nonzero)", "Base",
    method_short_labels[[method]], "Scoring target"),
    col = c("gray20", "gray20", "black", adjustcolor("gray30", alpha.f = .55),
      component_colours[["adjustment"]], colours[["original"]], colours[[method]], "black"),
    lwd = c(1.4, 1, .9, 3, NA, 1.1, 1.3, .7), lty = c(1, 2, 2, 1, NA, 1, 1, 1),
    pch = c(NA, NA, NA, NA, 16, NA, NA, 16), pt.cex = .5, ncol = 2, bty = "n", cex = .95,
    xjust = .5, yjust = .5)
  plot.new()                                             # The free space of the page.
  mtext(paste0(method_short_labels[[method]], ": probability and contributions"), side = 3,
    outer = TRUE,
    line = 2.4, font = 2, cex = 1.3)
  mtext(plot_title(run), side = 3, outer = TRUE, line = .9, cex = .9)
  mtext(c(paste("Issued at each target date from its cutoff (re-run: from that week's replay).",
    "States u_t^k: standardized, before sigma_t and the probabilities."),
    paste("Contributions sigma_t P_t^k u_t^k in", score_units, "on the power scale: positive",
      "parts stacked above zero, negative below; the ordering adjustment belongs to no phase."),
    paste("Probability source:", d$source, "| Vertical dotted lines: peaks, known only in",
      "hindsight (for interpretation) | Gray: first season (not scored)")), side = 1,
    outer = TRUE, line = c(.4, 1.6, 2.8), cex = .82)
}

# 6. EVERY DISEASE, HORIZON AND FEEDBACK DESIGN ---------------------
# One PDF per combination and plot (one folder per plot), its pages going through the
# locations of multiqt_settings(); the combinations run in parallel, re-runs first (the
# longest). A re-run combination re-runs every week, so the plots show the first season too;
# its scores (evaluation weeks only) equal those of section 7. Each combination returns its
# scores and result tables; the runs of disease_name, horizon_id and the feedback design of
# multiqt_settings() also go to issued_forecasts.rds.
plot_folders <- c(forecasts = "multiqt_method_forecasts", weights = "multiqt_weight_timelines")
for (folder in plot_folders) dir.create(file.path(figure_dir, folder), showWarnings = FALSE)
combinations <- expand.grid(feedback = seq_len(nrow(tradeoff_feedback)),
  horizon = settings$horizons, disease = score_diseases, stringsAsFactors = FALSE)
combinations <- combinations[order(!tradeoff_feedback$revisions[combinations$feedback]), ]
saved <- which(combinations$disease == disease_name & combinations$horizon == horizon_id &
  tradeoff_feedback$delay[combinations$feedback] == settings$feedback_delay &
  tradeoff_feedback$revisions[combinations$feedback] == settings$feedback_revisions &
  tradeoff_feedback$corrected[combinations$feedback] == settings$feedback_corrected)
stopifnot(length(saved) == 1L)
combination_file <- function(i) paste0(combinations$disease[i], "_horizon",
  combinations$horizon[i], "_", feedback_files[combinations$feedback[i]], ".pdf")
# The case of each row of a result table.
with_case <- function(run, rows) data.frame(disease = run$case$disease,
  location = run$case$location, location_name = run$case$location_name,
  horizon = run$case$horizon, feedback_delay = run$case$feedback_delay,
  feedback_revisions = run$case$feedback_revised,
  feedback_corrected = isTRUE(run$case$feedback_corrected), rows, row.names = NULL)
# The result tables of one combination's runs.
run_results <- function(runs, run_params) list(
  scores = do.call(rbind, lapply(runs, `[[`, "scores")),
  scores_by_level = do.call(rbind, lapply(runs, `[[`, "scores_by_level")),
  scales = do.call(rbind, lapply(runs, function(run) with_case(run, data.frame(
    feedback_protocol = run$case$feedback_protocol,
    scale_method = run$scaling$method, scale_used = run$scaling$used, count_scale = run$scaling$scale,
    transform, scale_as_of = run$case$scale_as_of, reference_weeks = run$scaling$reference_weeks,
    initialization_date = run$s0$date, warmup_weeks = run$s0$warmup_weeks,
    raw_error_scale = run$s0$raw_scale, error_scale = run$s0$scale,
    sigma_window = run$sigma$window, sigma_warmup_weeks = run$median_warmup_weeks,
    constant_sigma = run$constant_sigma,
    base_sigma_levels = paste(run_params$median_base_levels, collapse = "-"),
    median_start = run_params$median_start)))),
  expert_grid = do.call(rbind, lapply(runs, function(run) if (!is.null(run$rate_experts))
    with_case(run, run$rate_experts$experts))),
  restart_experts = do.call(rbind, lapply(runs, function(run) with_case(run,
    data.frame(run$restart_experts$experts, birth_week = run$restart_experts$birth_week)))))
plotted <- parallel::mclapply(seq_len(nrow(combinations)), function(i) {
  disease <- combinations$disease[i]
  horizon <- combinations$horizon[i]
  k <- combinations$feedback[i]
  run_params <- tradeoff_params[[disease]][[k]]
  labels <- method_labels(run_params)
  runs <- list()
  for (location in intersect(settings$location_ids, locations_of(disease))) {
    case <- get_case(prepared, disease, location, horizon, tradeoff_feedback$delay[k],
      tradeoff_feedback$revisions[k], tradeoff_feedback$corrected[k])
    check_peak_window(case, settings$weeks_before_peak, settings$weeks_after_peak,
      score_truth(case, settings$score_target, settings$score_filled))
    runs[[location]] <- cached("04_runs", run_methods, case, run_params)
  }
  message("Plots: ", disease, " | horizon ", horizon, " | ", feedback_names[k])
  file <- combination_file(i)
  cairo_pdf(file.path(figure_dir, plot_folders[["forecasts"]], file), width = 18, height = 21,
    family = "DejaVu Sans")
  draw_forecast_pages(runs, labels)
  dev.off()
  cairo_pdf(file.path(figure_dir, plot_folders[["weights"]], file), width = 18,
    height = weight_page_height, family = "DejaVu Sans")
  draw_weight_pages(runs)
  dev.off()
  list(results = run_results(runs, run_params), runs = if (i == saved) runs)
}, mc.cores = cores, mc.preschedule = FALSE)
failed <- vapply(plotted, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
if (any(failed)) stop("Plots of ", paste(unlist(combinations[which(failed)[1], ]),
  collapse = " "), " failed: ", if (is.null(plotted[[which(failed)[1]]])) "no result (memory?)"
  else plotted[[which(failed)[1]]])
saveRDS(plotted[[saved]]$runs, file.path(result_dir, "issued_forecasts.rds"))
results <- lapply(setNames(names(plotted[[1]]$results), names(plotted[[1]]$results)),
  function(table) do.call(rbind, lapply(plotted, function(p) p$results[[table]])))

# 7. SCORES OF EVERY LOCATION ----------------------------------------
# Scores of every prepared location, horizon and feedback design of score_diseases for the
# trade-off pages (section 8) and R/06_evaluation_tree.R, in parallel; only the scores are
# kept. A re-run re-runs only the
# evaluation weeks. The plotted locations (section 6) are reused.
tradeoff_cases <- do.call(rbind, lapply(score_diseases, function(disease)
  expand.grid(disease = disease, location = setdiff(locations_of(disease),
    settings$location_ids), horizon = settings$horizons,
    feedback = seq_len(nrow(tradeoff_feedback)), stringsAsFactors = FALSE)))
for (disease in score_diseases) message("Trade-off scores: ", disease, " | ",
  length(locations_of(disease)), " locations x ", length(settings$horizons), " horizons x ",
  nrow(tradeoff_feedback), " feedback designs")
# The scores of one case.
evaluation_scores <- function(case, run_params)
  run_methods(case, run_params, which(case$period == "evaluation"))$scores
other_scores <- parallel::mclapply(seq_len(nrow(tradeoff_cases)), function(i) {
  disease <- tradeoff_cases$disease[i]
  k <- tradeoff_cases$feedback[i]
  case <- get_case(prepared, disease, tradeoff_cases$location[i], tradeoff_cases$horizon[i],
    tradeoff_feedback$delay[k], tradeoff_feedback$revisions[k], tradeoff_feedback$corrected[k])
  cached("04_scores", evaluation_scores, case, tradeoff_params[[disease]][[k]])
}, mc.cores = cores)
failed <- vapply(other_scores, inherits, logical(1), "try-error")
if (any(failed)) stop(other_scores[[which(failed)[1]]])
all_scores <- rbind(results$scores, do.call(rbind, other_scores))
rownames(all_scores) <- NULL
write_result(results$scores, "summary_scores.csv")                # The plotted locations.
write_result(all_scores, "summary_scores_all_locations.csv")    # Every disease of score_diseases.
write_result(results$scores_by_level, "summary_scores_by_level.csv")
write_result(results$scales, "scales.csv")
# The rate grid only when a rate-grid mixture runs (none since 17 November: paused_methods).
if (is.null(results$expert_grid)) unlink(file.path(result_dir, "expert_grid.csv")) else
  write_result(results$expert_grid, "expert_grid.csv")
write_result(results$restart_experts, "restart_experts.csv")

# 8. CALIBRATION ERROR AND QUANTILE LOSS ON MATCHED WINDOWS ----------
# Per disease of score_diseases: one page per location, after two pages with the pooled
# locations (settings$pooled_locations; with the single locations, then the means only). Columns:
# horizons; rows: the feedback designs of tradeoff_feedback, each with its three windows.
# Every method in each panel. The loss is scored on the tracker's scale: log(counts + 1)
# for the log1p tracker, counts per 100k residents for raw counts.
# Colours: tradeoff_colours in R/03_functions.R (one colour family per method group, one
# shade per method; common-weight and outer variants share their method's shade; also
# 06's colours). CE = mean over levels of |coverage - alpha| over the window's weeks.
# Every panel has its own axis ranges (panel_limits()); up to peak includes the peak week.
# Original: open circle. Filled circle: weights per level; triangle: common weights;
# square: + outer MultiQT; diamond: common weights + outer.
tradeoff_methods <- names(tradeoff_colours)
outer_variant <- grepl("_outer$", tradeoff_methods)
tradeoff_shapes <- setNames(ifelse(outer_variant, ifelse(common[tradeoff_methods], 18, 15),
  ifelse(common[tradeoff_methods], 17, 16)), tradeoff_methods)
tradeoff_shapes["original"] <- 1
tradeoff_sizes <- ifelse(tradeoff_methods == "original", 2.2, 1.6)
names(tradeoff_sizes) <- tradeoff_methods
# Axis range of one panel: the values, with the loss axis capped at `cap` times the
# original's loss (reference), so one diverging method does not squeeze the others.
panel_limits <- function(x, reference = NA, cap = 4) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(0, 1))
  upper <- if (is.finite(reference) && reference > 0) min(max(x), cap * reference) else max(x)
  extendrange(c(min(x), upper))
}
tradeoff_loss <- if (transform == "log1p") "log_quantile_loss" else "quantile_loss"
tradeoff_loss_label <- if (transform == "log1p") "Mean quantile loss of log(counts + 1)" else
  mean_loss_axis_label
# multiqt_peak_reasoning_tradeoff.pdf: the designs without corrected labels;
# multiqt_peak_reasoning_tradeoff_corrected.pdf: the corrected ones, in the same layout.
main_designs <- which(!tradeoff_feedback$corrected)
panel_rows <- expand.grid(phase = phases, feedback = main_designs,
  stringsAsFactors = FALSE)                 # Rows: the windows of each feedback design.
panel_height <- 2.6                         # Inches per row of panels.
legend_height <- 2.6
# One disease's pages: the pooled locations (settings$pooled_locations), then each location of
# settings$location_ids. Legend values: the settings of that disease and the feedback design
# of multiqt_settings().
# designs: the rows of tradeoff_feedback drawn.
draw_tradeoff_pages <- function(disease, designs = main_designs) {
  labels <- method_labels(run_params)
  panel_rows <- expand.grid(phase = phases, feedback = designs, stringsAsFactors = FALSE)
  all_locations <- intersect(locations_of(disease), settings$pooled_locations)
  tradeoff_scores <- all_scores[all_scores$disease == disease &
    all_scores$method %in% tradeoff_methods &
    all_scores$feedback_corrected %in% tradeoff_feedback$corrected[designs], ]
  # Duplicates (identical forecasts) of a drawn method are not drawn; those hidden in
  # every case also leave the legend.
  tradeoff_scores$hidden <- tradeoff_scores$duplicate_of %in% tradeoff_methods
  hidden_everywhere <- names(which(tapply(tradeoff_scores$hidden, tradeoff_scores$method, all)))
  # Legend: one column per group, headed by the group name; the two studentized groups
  # share a column, so the legend fits the page width.
  legend_groups <- lapply(setNames(names(method_groups), names(method_groups)), function(group_name)
    setdiff(c(if (group_name == names(method_groups)[1]) "original",
      names(home_group)[home_group == group_name]), hidden_everywhere))
  legend_columns <- c(as.list(setdiff(names(legend_groups), c("Studentized median",
    "Studentized full base"))), list(c("Studentized median", "Studentized full base")))
  legend_columns <- lapply(legend_columns, function(groups)
    unlist(lapply(groups, function(group_name) c(group_name, legend_groups[[group_name]]))))
  legend_rows <- max(lengths(legend_columns))
  legend_entries <- unlist(lapply(legend_columns, function(column)
    c(column, rep("", legend_rows - length(column)))))
  legend_method <- legend_entries %in% tradeoff_methods
  legend_header <- legend_entries %in% names(legend_groups)
  tradeoff_title <- function(location = NULL) paste(disease, "|",
    if (is.null(location)) paste("the", pooled_label(length(all_locations), settings)) else
      paste0(tradeoff_scores$location_name[match(location, tradeoff_scores$location)],
        " (", location, ")"), "| evaluation:", evaluation_label, "|",
    if (transform == "log1p") "log1p(counts) updates, loss of log(counts + 1)" else
      paste("raw-count updates, loss in", score_units))
  # One page; location NULL: the pooled locations (pooled_rows()), with every
  # location as a small symbol or, means_only, only the means over locations. Every panel
  # has its own axis ranges; a loss beyond the axis is drawn at its edge as ">".
  draw_tradeoff_page <- function(location = NULL, means_only = FALSE) {
    all_page <- is.null(location)
    single_locations <- all_page && !means_only
    page <- if (all_page) pooled_rows(tradeoff_scores[!tradeoff_scores$method %in%
      hidden_everywhere, ], settings) else
      tradeoff_scores[tradeoff_scores$location == location & !tradeoff_scores$hidden, ]
    page <- page[order(page$method == "original"), ]   # The base last, on top of the others.
    # Notes below the legend, one per line; the bottom margin fits them.
    notes <- c("Calibration error (CE): mean absolute coverage residual after averaging weeks within each quantile level.",
      paste("Open circle: base forecasts. Filled circle: weights per quantile level; triangle: one",
        "weight vector shared by all levels; square / diamond: the same + outer MultiQT."),
      paste("Every tracker learns at the adaptive rate (no tuning); the same settings for every",
        "feedback design."))
    n_panels <- nrow(panel_rows) * length(settings$horizons)
    layout(rbind(matrix(seq_len(n_panels), nrow(panel_rows), byrow = TRUE), n_panels + 1L),
      heights = c(rep(panel_height, nrow(panel_rows)), legend_height))
    par(oma = c(1.8 + 1.3 * (length(notes) - 1), 3.4, 7.8, 0), mgp = c(2.2, .6, 0))
    for (r in seq_len(nrow(panel_rows))) for (horizon in settings$horizons) {
      phase <- panel_rows$phase[r]
      k <- panel_rows$feedback[r]
      rows <- page[page$horizon == horizon & page$feedback_delay == tradeoff_feedback$delay[k] &
        page$feedback_revisions == tradeoff_feedback$revisions[k] &
        page$feedback_corrected == tradeoff_feedback$corrected[k] & page$phase == phase, ]
      # Pooled locations: every location as a small, light symbol per method (legend shapes)
      # and the mean over locations as the usual symbol; the axes span the 1st to 99th
      # percentile of the single locations and the means.
      drawn <- if (all_page) aggregate(rows[c(tradeoff_loss, "coverage_error")], rows["method"],
        mean, na.rm = TRUE) else rows
      drawn <- drawn[order(drawn$method == "original"), ]
      spread <- function(x) if (single_locations) quantile(x, c(.01, .99), na.rm = TRUE)
      xlim <- panel_limits(c(spread(rows[[tradeoff_loss]]), drawn[[tradeoff_loss]]),
        drawn[[tradeoff_loss]][drawn$method == "original"])
      ylim <- panel_limits(c(spread(rows$coverage_error), drawn$coverage_error))
      beyond <- is.finite(drawn[[tradeoff_loss]]) & drawn[[tradeoff_loss]] > xlim[2]
      par(mar = c(3.4, 3.6, 2.9, .8))
      plot(NA, xlim = xlim, ylim = ylim, xlab = tradeoff_loss_label, ylab = "Calibration error")
      mtext(window_titles[phase], side = 3, line = 1.4, font = 2, cex = .75)
      mtext(paste0("Horizon ", horizon, " | ", feedback_names[k], " | ",
        if (all_page) paste(length(unique(rows$location)), "locations") else
          paste(rows$n_weeks[1], "weeks"), if (any(beyond)) " | >: beyond 4x the base's"),
        side = 3, line = .3, cex = .65)
      grid(col = "gray90")
      if (single_locations) points(rows[[tradeoff_loss]], rows$coverage_error,
        pch = tradeoff_shapes[rows$method], cex = .5 * tradeoff_sizes[rows$method],
        col = adjustcolor(tradeoff_colours[rows$method], alpha.f = .35))
      points(pmin(drawn[[tradeoff_loss]], xlim[2]), drawn$coverage_error,
        col = tradeoff_colours[drawn$method], pch = ifelse(beyond, 62, tradeoff_shapes[drawn$method]),
        cex = tradeoff_sizes[drawn$method], lwd = ifelse(drawn$method == "original", 2, 1))
      if (!any(is.finite(drawn$coverage_error)))
        text(mean(xlim), mean(ylim), "No observations inside the peak window", cex = .8)
    }
    par(mar = c(0, 0, 0, 0))
    plot.new()
    key <- function(cex, plot = TRUE) legend("center", ifelse(legend_method,
      labels[legend_entries], legend_entries),
      col = ifelse(legend_method, tradeoff_colours[legend_entries], NA),
      pch = ifelse(legend_method, tradeoff_shapes[legend_entries], NA),
      pt.cex = ifelse(legend_method, tradeoff_sizes[legend_entries], 1),
      pt.lwd = ifelse(legend_entries == "original", 2, 1),
      text.font = ifelse(legend_header, 2, 1), ncol = length(legend_columns), bty = "n", cex = cex,
      text.width = NA, plot = plot)            # Column-wise widths, so every group column fits.
    # The largest text size up to 1.1 at which the key fits the page width.
    legend_cex <- 1.1
    while (legend_cex > .6 && key(legend_cex, FALSE)$rect$w > diff(par("usr")[1:2]))
      legend_cex <- legend_cex - .05
    key(legend_cex)
    # Feedback blocks: a label in the left margin and a line between blocks; horizons on top.
    inner_height <- nrow(panel_rows) * panel_height + legend_height
    block <- length(phases) * panel_height / inner_height
    for (b in seq_along(designs)) mtext(paste("Feedback", feedback_names[designs[b]]),
      side = 2, outer = TRUE, line = 1.6, at = 1 - (b - .5) * block, font = 2, cex = 1.2)
    par(xpd = NA)
    for (b in seq_along(designs)[-1]) segments(grconvertX(0, "nic"),
      grconvertY(1 - (b - 1) * block, "nic"), grconvertX(1, "nic"),
      grconvertY(1 - (b - 1) * block, "nic"), col = "gray45", lwd = 1.5)
    par(xpd = FALSE)
    for (j in seq_along(settings$horizons)) mtext(paste("Horizon", settings$horizons[j]),
      side = 3, outer = TRUE, line = .5, at = (j - .5) / length(settings$horizons), font = 2,
      cex = 1.2)
    mtext(tradeoff_title(location), side = 3, outer = TRUE, line = 5.9, font = 2, cex = 1.45)
    if (means_only) mtext("Means over locations only; axes fitted to the means.", side = 3,
      outer = TRUE, line = 3.9, cex = 1.05) else if (all_page) mtext(paste("Small: single",
      "locations; large: means over locations; axes: 1st to 99th percentile of both."),
      side = 3, outer = TRUE, line = 3.9, cex = 1.05) else
      mtext(paste0("Rows: feedback design (delay d: learn ",
        "once, d weeks after the first report, from the report current then; re-run: re-run ",
        "every week on the reports known then) and window; columns: horizon."), side = 3,
        outer = TRUE, line = 3.9, cex = 1.05)
    mtext(notes, side = 1, outer = TRUE, line = .6 + 1.3 * (seq_along(notes) - 1), cex = .95)
  }
  draw_tradeoff_page()
  draw_tradeoff_page(means_only = TRUE)
  for (location in intersect(settings$location_ids, tradeoff_scores$location))
    draw_tradeoff_page(location)
}
cairo_pdf(file.path(figure_dir, "multiqt_peak_reasoning_tradeoff.pdf"), width = 19,
  height = nrow(panel_rows) * panel_height + legend_height + 2.8, family = "DejaVu Sans")
for (disease in score_diseases) draw_tradeoff_pages(disease)
dev.off()
corrected_designs <- which(tradeoff_feedback$corrected)
if (length(corrected_designs)) {
  cairo_pdf(file.path(figure_dir, "multiqt_peak_reasoning_tradeoff_corrected.pdf"), width = 19,
    height = length(phases) * length(corrected_designs) * panel_height + legend_height + 2.8,
    family = "DejaVu Sans")
  for (disease in score_diseases) draw_tradeoff_pages(disease, corrected_designs)
  dev.off()
}
