################################################################################
# STUDY FIGURES
# Standalone figure-generation workflow for the full-population agent-based model.
# Source scripts: CONFIGURATION.R, MAIN RESULTS.R and RESISTANCE PATHWAY ANALYSIS.R
# Source scripts assume 1,000 agent-based model simulations have completed.
#
# FOUR INDEPENDENT FIGURES
#  1   Symptomatic burden by phenotype: 4 scenario-pair rows, with community
#      (left two columns) and hospital (right two columns)
#  2   Hospital resistance generation by three pathways
#  3   Community resistance generation by source origin and selection
#  4   Eligible non-resistant antibiotic courses by intervention and setting
################################################################################

rm(list = ls())

# ----------------------------- USER CONTROLS ----------------------------------
FIGURES_TO_RUN <- c("1","2","3","4")
REBUILD_CACHES <- FALSE
SAVE_PNG_DPI <- 400
# Figures 2 and 3 always reuse the original pathway analysis outputs.
# Missing origin attribution causes a clear error.
USE_ORIGINAL_PATHWAY_OUTPUTS <- TRUE

# Plot colours deliberately separate epidemiological PHENOTYPE from the
# resistance-GENERATION PATHWAYS depicted in figures 2 and 3.
PHENOTYPE_COLOURS <- c("Non-resistant" = "#409789", "Resistant" = "#D0A04B")
PATHWAY_COLOURS <- c(
  "Onward resistant transmission: community-origin source" = "#CB4F5A",
  "Onward resistant transmission: hospital-origin source"  = "#EA9198",
  "Onward resistant transmission" = "#CB4F5A",
  "Within-host selection" = "#377FB5"
)

# ----------------------- CONFIGURATION & DEPENDENCIES -------------------------

required_packages <- c("data.table", "ggplot2", "readr", "scales", "gtable")
not_installed <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(not_installed)) {
  stop("Install the following R packages: ", paste(not_installed, collapse = ", "),
       call. = FALSE)
}
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(readr)
  library(scales)
})

script_location <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) return(sub("^--file=", "", file_arg[[1L]]))
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (length(p) == 1L && nzchar(p)) return(p)
  }
  if (sys.nframe()) {
    for (i in rev(seq_len(sys.nframe()))) {
      p <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
      if (!is.null(p) && length(p) == 1L && nzchar(p)) return(p)
    }
  }
  ""
}

script_path <- script_location()
script_dir <- if (nzchar(script_path)) dirname(normalizePath(script_path, mustWork = FALSE)) else getwd()
config_candidates <- unique(c(
  file.path(script_dir, "CONFIGURATION.R"),
  file.path(getwd(), "CONFIGURATION.R"),
  file.path(getwd(), "ANALYSIS", "CONFIGURATION.R"),
  "/Volumes/PHD/PHD STUDY 2 ABM/ANALYSIS/CONFIGURATION.R"
))
config_path <- config_candidates[file.exists(config_candidates)]
if (!length(config_path)) {
  stop("Could not locate CONFIGURATION.R. Place this script alongside the project's ",
       "CONFIGURATION.R in /Volumes/PHD/PHD STUDY 2 ABM/ANALYSIS, or run it from ",
       "that directory.", call. = FALSE)
}
source(config_path[[1L]])

plot_root <- file.path(dirname(config_path[[1L]]), "STUDY_FIGURES")
figure_dir <- file.path(plot_root, "FIGURES")
table_dir <- file.path(plot_root, "TABLES")
cache_dir <- file.path(plot_root, "CACHE")
for (d in c(plot_root, figure_dir, table_dir, cache_dir))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

original_pathway_dirs <- make_analysis_dirs("RESISTANCE_PATHWAY_ANALYSIS")
original_tables <- original_pathway_dirs$table_dir
original_checkpoints <- file.path(original_pathway_dirs$root, "CHECKPOINTS")

# Interventions
scenario_ids <- c("baseline", "stewardship", "lower_admission", "awareness",
                  "new_vaccine", "vaccine", "combined", "full_combined")
scenario_labels <- c(
  baseline = "Baseline",
  stewardship = "Antimicrobial\nStewardship",
  lower_admission = "Lower Hospital\nAdmission",
  awareness = "Public Health\nAwareness Campaign",
  new_vaccine = "New Vaccination\nProgramme",
  vaccine = "Established Vaccination\nProgramme",
  combined = "Combined Interventions\n(New Vaccination)",
  full_combined = "Combined Interventions\n(Established Vaccination)"
)
scenario_rows <- copy(EPIDEMIOLOGICAL_SCENARIOS)
missing_ids <- setdiff(scenario_ids, scenario_rows$scenario_id)
if (length(missing_ids)) stop("Missing scenarios in CONFIGURATION.R: ",
                              paste(missing_ids, collapse = ", "), call. = FALSE)
scenario_rows <- scenario_rows[match(scenario_ids, scenario_id)]
scenario_rows[, scenario_id := as.character(scenario_id)]

city_multipliers <- setNames(as.numeric(city_metadata$count_multiplier),
                             as.character(city_metadata$city))
if (anyNA(city_multipliers) || any(!is.finite(city_multipliers)))
  stop("Invalid city count multipliers in CONFIGURATION.R.")

figure_arg <- grep("^--figure=", commandArgs(trailingOnly = TRUE), value = TRUE)
if (length(figure_arg)) {
  FIGURES_TO_RUN <- trimws(strsplit(sub("^--figure=", "", figure_arg[[1L]]), ",")[[1L]])
}
FIGURES_TO_RUN <- tolower(FIGURES_TO_RUN)
if ("all" %in% FIGURES_TO_RUN) FIGURES_TO_RUN <- c("1", "2", "3", "4")
if ("4" %in% FIGURES_TO_RUN) FIGURES_TO_RUN <- c(setdiff(FIGURES_TO_RUN, "4"), "4")
if (any(!FIGURES_TO_RUN %in% c("1", "2", "3", "4")))
  stop("Use --figure=1, 2, 3, 4 (alias for 4), 4 or all.", call. = FALSE)
FIGURES_TO_RUN <- unique(FIGURES_TO_RUN)
message("Requested figures: ", paste(FIGURES_TO_RUN, collapse = ", "))


# ------------------------- DATA ACCESS & VALIDATION --------------------------

required_input <- function(scenario_row, suffix) {
  p <- result_file(as.character(scenario_row$prefix), suffix)
  if (!file.exists(p) || is.na(file.info(p)$size) || file.info(p)$size == 0)
    stop("Missing or empty model output for ", scenario_row$scenario_id,
         ": ", p, call. = FALSE)
  p
}

scale_recipient <- function(n, city) {
  m <- city_multipliers[as.character(city)]
  if (anyNA(m)) stop("Unknown recipient/home city in input file.", call. = FALSE)
  as.numeric(n) * as.numeric(m)
}

required_cols <- function(dt, names_needed, label) {
  absent <- setdiff(names_needed, names(dt))
  if (length(absent)) stop(label, " missing columns: ", paste(absent, collapse = ", "),
                           call. = FALSE)
}

cache_path <- function(sid, kind) file.path(cache_dir, paste0(sid, "_", kind, ".rds"))

cached_from <- function(path, destination, build_fun) {
  sig <- file.info(path)[, c("size", "mtime"), drop = FALSE]
  if (!REBUILD_CACHES && file.exists(destination)) {
    previous <- tryCatch(readRDS(destination), error = function(e) NULL)
    if (is.list(previous) && isTRUE(all.equal(previous$input_signature, sig,
                  check.attributes = FALSE, tolerance = 0))) return(previous$data)
  }
  data <- build_fun(path)
  saveRDS(list(input_signature = sig, data = data), destination, compress = TRUE)
  data
}

read_by_chunks <- function(path, callback_fun, chunk_size = 25000L) {
  cb <- readr::SideEffectChunkCallback$new(function(x, pos) callback_fun(as.data.table(x)))
  readr::read_csv_chunked(path, callback = cb, chunk_size = chunk_size,
                          show_col_types = FALSE, progress = TRUE)
  invisible(NULL)
}

scenario_expected_runs <- function(row) {
  cfg <- fread(required_input(row, "_config.csv"), showProgress = FALSE)
  required_cols(cfg, c("parameter", "value"), "Scenario config")
  if ("model_version" %in% cfg$parameter && exists("EXPECTED_MODEL_VERSION")) {
    v <- as.character(cfg[parameter == "model_version", value][[1L]])
    if (!identical(v, EXPECTED_MODEL_VERSION))
      stop("Incorrect model version in ", row$scenario_id, call. = FALSE)
  }
  nr <- suppressWarnings(as.integer(cfg[parameter == "runs", value][[1L]]))
  if (!length(nr) || is.na(nr) || nr < 1L)
    stop("Invalid runs value for ", row$scenario_id)
  nr
}

# Preflight run
validate_scenario_configs <- function() {
  audit <- rbindlist(lapply(seq_len(nrow(scenario_rows)), function(i) {
    row <- scenario_rows[i]
    cfg <- fread(required_input(row, "_config.csv"), showProgress = FALSE)
    required_cols(cfg, c("parameter", "value"), "Scenario config")
    vals <- setNames(as.character(cfg$value), as.character(cfg$parameter))
    keys <- c("model_version", "model_schema_revision", "resistance_definition",
              "resistance_parameters_calibrated", "pathway_tracking_on",
              "base_alpha_C", "base_alpha_H", "base_beta_CN", "base_beta_CR",
              "base_beta_HN", "base_beta_HR")
    absent <- setdiff(keys, names(vals))
    if (length(absent)) stop("Configuration fields missing for ", row$scenario_id,
                             ": ", paste(absent, collapse = ", "))
    data.table(scenario_id = as.character(row$scenario_id),
      model_version = vals[["model_version"]],
      schema = vals[["model_schema_revision"]],
      definition = vals[["resistance_definition"]],
      calibrated = tolower(vals[["resistance_parameters_calibrated"]]),
      pathway_on = tolower(vals[["pathway_tracking_on"]]),
      base_alpha_C = vals[["base_alpha_C"]],
      base_alpha_H = vals[["base_alpha_H"]],
      base_beta_CN = vals[["base_beta_CN"]],
      base_beta_CR = vals[["base_beta_CR"]],
      base_beta_HN = vals[["base_beta_HN"]],
      base_beta_HR = vals[["base_beta_HR"]])
  }))
  for (v in c("model_version", "schema", "definition", "base_alpha_C",
              "base_alpha_H", "base_beta_CN", "base_beta_CR",
              "base_beta_HN", "base_beta_HR")) {
    if (uniqueN(audit[[v]]) != 1L)
      stop("Scenario configurations disagree on ", v, ".", call. = FALSE)
  }
  if (unique(audit$definition) != "aggregate_AMR_any_resistance")
    stop("study figures require aggregate_AMR_any_resistance.")
  if (any(!audit$calibrated %in% c("true", "1", "yes")))
    stop("Uncalibrated output in scenario configuration.")
  if (any(!audit$pathway_on %in% c("true", "1", "yes")))
    stop("Pathway tracing was off for one or more scenarios.")
  if (exists("EXPECTED_MODEL_VERSION") &&
      unique(audit$model_version) != EXPECTED_MODEL_VERSION)
    stop("Model version does not match CONFIGURATION.R.")
  if (exists("EXPECTED_MODEL_SCHEMA_REVISION") &&
      unique(audit$schema) != EXPECTED_MODEL_SCHEMA_REVISION)
    stop("Model schema does not match CONFIGURATION.R.")
  fwrite(audit, file.path(table_dir, "study_scenario_config_audit.csv"))
  invisible(TRUE)
}
validate_scenario_configs()

# ----------------- PREPARE DAILY SYMPTOMATIC-BURDEN CURVES ---------------------

# The burden here is the mean number of currently symptomatic individuals.
# Community = I_CN + I_CR
# Hospital = I_HN + I_HR + H_CN + H_CR

prepare_daily_burden <- function(row) {
  sid <- as.character(row$scenario_id)
  path <- required_input(row, "_results.csv")
  cached_from(path, cache_path(sid, "daily_symptomatic"), function(p) {
    message("Reading daily symptomatic states for: ", sid)
    acc <- NULL
    read_by_chunks(p, function(dt) {
      needed <- c("run", "day", "city", "I_CN", "I_CR", "I_HN", "I_HR", "H_CN", "H_CR")
      required_cols(dt, needed, basename(p))
      dt <- dt[day >= 0 & day <= 1825L]
      if (!nrow(dt)) return(invisible(NULL))
      m <- city_multipliers[as.character(dt$city)]
      if (anyNA(m)) stop("Missing city scaling factor: ", sid)
      dt[, `:=`(
        cm_nr_scaled = I_CN * m,
        cm_res_scaled = I_CR * m,
        hosp_nr_scaled = (I_HN + H_CN) * m,
        hosp_res_scaled = (I_HR + H_CR) * m
      )]
      z <- dt[, .(
        community_nonres = sum(cm_nr_scaled),
        community_res = sum(cm_res_scaled),
        hospital_nonres = sum(hosp_nr_scaled),
        hospital_res = sum(hosp_res_scaled),
        recorded_rows = .N
      ), by = day]
      if (is.null(acc)) acc <<- z else {
        acc <<- rbindlist(list(acc, z))[
          , .(community_nonres = sum(community_nonres),
              community_res = sum(community_res),
              hospital_nonres = sum(hospital_nonres),
              hospital_res = sum(hospital_res),
              recorded_rows = sum(recorded_rows)), by = day]
      }
      invisible(NULL)
    })
    if (is.null(acc) || !nrow(acc)) stop("No daily state rows for ", sid)
    n_runs <- scenario_expected_runs(row)
    expected_per_day <- n_runs * uniqueN(city_metadata$city)
    if (any(acc$recorded_rows != expected_per_day)) {
      bad <- acc[recorded_rows != expected_per_day][1L]
      stop("Incomplete daily run/city coverage: scenario ", sid,
           ", day ", bad$day, ", rows=", bad$recorded_rows,
           ", expected=", expected_per_day, call. = FALSE)
    }
    for (v in c("community_nonres", "community_res", "hospital_nonres", "hospital_res"))
      set(acc, j = v, value = acc[[v]] / n_runs)
    acc[, scenario_id := sid]
    setorder(acc, day)
    acc[]
  })
}

# ----------------- PREPARE SELECTION & ELIGIBLE COURSE STARTS -----------------
# `eligible_courses` are all antibiotic-course initiations while an individual carries a non-resistant pneumococcal episode.

prepare_selection <- function(row) {
  sid <- as.character(row$scenario_id)
  path <- required_input(row, "_resistance_events_stratified.csv")
  cached_from(path, cache_path(sid, "selection_courses"), function(p) {
    message("Reading resistance selection and eligible course starts for: ", sid)
    acc <- NULL
    read_by_chunks(p, function(dt) {
      required_cols(dt, c("run", "window_start_day", "window_end_day", "setting",
        "strain", "stage", "home_city", "antibiotic_course_starts", "selection_events"),
        basename(p))
      dt <- dt[setting %in% c("community", "hospital") &
               window_start_day >= 1 & window_end_day <= 1825L]
      if (!nrow(dt)) return(invisible(NULL))
      m <- city_multipliers[as.character(dt$home_city)]
      if (anyNA(m)) stop("Unrecognised home_city in resistance events: ", sid)
      dt[, eligible_courses_scaled := fifelse(strain == "non_resistant",
                   antibiotic_course_starts * m, 0)]
      dt[, total_courses_scaled := antibiotic_course_starts * m]
      dt[, selection_scaled := selection_events * m]
      z <- dt[, .(
        eligible_courses = sum(eligible_courses_scaled),
        total_recorded_courses = sum(total_courses_scaled),
        selection_events = sum(selection_scaled)),
        by = .(run, window_start_day, window_end_day, setting)]
      if (is.null(acc)) acc <<- z else {
        acc <<- rbindlist(list(acc, z))[
          , .(eligible_courses = sum(eligible_courses),
              total_recorded_courses = sum(total_recorded_courses),
              selection_events = sum(selection_events)),
          by = .(run, window_start_day, window_end_day, setting)]
      }
      invisible(NULL)
    })
    if (is.null(acc) || !nrow(acc)) stop("No resistance-event rows for ", sid)
    acc[, scenario_id := sid]
    acc[]
  })
}

# ------------------------------- PLOT UTILITIES -------------------------------
get_all <- function(prepare_fun) {
  rbindlist(lapply(seq_len(nrow(scenario_rows)), function(i)
    prepare_fun(scenario_rows[i])), use.names = TRUE, fill = TRUE)
}

add_scenario_factor <- function(dt) {
  dt[, scenario_label := factor(scenario_labels[scenario_id],
                                 levels = unname(scenario_labels[scenario_ids]))]
  dt
}

save_study <- function(p, stem, width, height) {
  ggsave(file.path(figure_dir, paste0(stem, ".pdf")), plot = p,
         width = width, height = height, units = "in", device = "pdf", bg = "white")
  ggsave(file.path(figure_dir, paste0(stem, ".png")), plot = p,
         width = width, height = height, units = "in", dpi = SAVE_PNG_DPI, bg = "white")
  message("Saved ", file.path(figure_dir, paste0(stem, ".pdf")), " and PNG")
}

pub_theme <- function(base = 11) {
  theme_minimal(base_size = base) + theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "bottom", legend.title = element_blank(),
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 10.5, hjust = 0.5),
    plot.title.position = "plot", plot.margin = margin(12, 24, 12, 12),
    strip.background = element_rect(fill = "#F3F4F6", colour = "#D7DBDF"),
    strip.text = element_text(face = "bold", size = 9.5, lineheight = 0.95)
  )
}

# -------------------- FIGURE 1 (STUDY FIGURE 3): BURDEN / COMPOSITION ---------------------------
make_figure1 <- function() {
  wide <- get_all(prepare_daily_burden)
  if (uniqueN(wide$scenario_id) != 8L) stop("Figure 1 requires eight scenarios.")
  rows <- rbindlist(list(
    wide[, .(scenario_id, day, setting = "Community",
             nonres = community_nonres, resistant = community_res)],
    wide[, .(scenario_id, day, setting = "Hospital",
             nonres = hospital_nonres, resistant = hospital_res)]
  ))
  rows[, `:=`(total = nonres + resistant,
              bottom_nonres = 0, top_nonres = nonres,
              bottom_res = nonres, top_res = nonres + resistant)]
  rows <- add_scenario_factor(rows)
  rows[, setting := factor(setting, levels = c("Community", "Hospital"))]
  # Panel percentages represent the composition of symptomatic burden (mean of daily active counts).
  share <- rows[day >= 1461 & day <= 1825, .(
    year5_nonres = mean(nonres), year5_res = mean(resistant)),
    by = .(scenario_id, scenario_label, setting)]
  share[, `:=`(pct_nonres = 100 * year5_nonres / pmax(year5_nonres + year5_res, 1e-12),
                pct_res = 100 * year5_res / pmax(year5_nonres + year5_res, 1e-12))]
  anchor <- rows[, .SD[which.min(abs(day - 1642L))],
                 by = .(scenario_id, setting)]
  anchors <- merge(share, anchor[, .(scenario_id, setting, day,
                                     nonres, resistant)],
                   by = c("scenario_id", "setting"), sort = FALSE)
  resistant_label_positions <- rows[, .(
    resistant_label_y = 1.02 * max(total, na.rm = TRUE)
  ), by = .(scenario_id, setting)]
  anchors <- merge(anchors, resistant_label_positions,
                   by = c("scenario_id", "setting"), all.x = TRUE,
                   sort = FALSE)
  labs <- rbindlist(list(
    anchors[, .(scenario_id, setting, scenario_label, day,
                resistance = "Non-resistant", y = nonres / 2,
                label = sprintf("%.2f%%", pct_nonres))],
    anchors[, .(scenario_id, setting, scenario_label, day,
                resistance = "Resistant", y = resistant_label_y,
                label = sprintf("%.2f%%", pct_res))]
  ))
  labs <- labs[is.finite(y) & y > 0]
  plot_data <- rbindlist(list(
    rows[, .(scenario_id, scenario_label, setting, day,
             resistance = "Non-resistant", ymin = bottom_nonres, ymax = top_nonres)],
    rows[, .(scenario_id, scenario_label, setting, day,
             resistance = "Resistant", ymin = bottom_res, ymax = top_res)]
  ))
  plot_data[, resistance := factor(resistance, levels = names(PHENOTYPE_COLOURS))]
  fwrite(rows[, .(scenario_id, setting, day, nonresistant_mean = nonres,
                   resistant_mean = resistant, total_mean = total)],
         file.path(table_dir, "figure1_daily_symptomatic_burden.csv"))
  fwrite(share[, .(scenario_id, setting, nonresistant_year5_mean = year5_nonres,
                  resistant_year5_mean = year5_res, nonresistant_percent = pct_nonres,
                  resistant_percent = pct_res)],
         file.path(table_dir, "figure1_year5_burden_composition.csv"))

  # Four rows of scenario pairs in each setting, displayed side by side.
  # Left: Community (2 columns x 4 rows); Right: Hospital (2 x 4).
  make_setting_figure1 <- function(setting_name) {
    setting_plot <- plot_data[setting == setting_name]
    setting_labels <- labs[setting == setting_name]
    ggplot(setting_plot,
           aes(x = day, ymin = ymin, ymax = ymax, fill = resistance)) +
      geom_ribbon(alpha = 0.95, linewidth = 0) +
      geom_text(data = setting_labels,
        aes(x = day, y = y, label = label, colour = resistance),
        inherit.aes = FALSE, size = 3.65, fontface = "bold",
        show.legend = FALSE) +
      facet_wrap(~ scenario_label, ncol = 2, scales = "fixed", drop = FALSE) +
      scale_fill_manual(values = PHENOTYPE_COLOURS,
                        breaks = names(PHENOTYPE_COLOURS)) +
      scale_colour_manual(values = c("Non-resistant" = "white",
                                     "Resistant" = "#24303D"), guide = "none") +
      scale_x_continuous(breaks = seq(0, 1825, by = 365), labels = 0:5,
        limits = c(0, 1825), expand = expansion(mult = c(0, 0))) +
      scale_y_continuous(labels = scales::label_comma(accuracy = 1),
        expand = expansion(mult = c(0, 0.055))) +
      labs(title = setting_name, x = "Simulation Year",
        y = "Active Pneumococcal Disease Burden", fill = NULL) +
      pub_theme(12) +
      theme(
        plot.title = element_text(face = "bold", size = 17, hjust = 0.5,
                                  margin = margin(b = 8)),
        axis.text.x = element_text(size = 10.5),
        axis.text.y = element_text(size = 10),
        axis.title.x = element_text(size = 12.5, margin = margin(t = 7)),
        axis.title.y = element_text(size = 12.5, margin = margin(r = 7)),
        strip.text = element_text(size = 11.5, face = "bold", lineheight = 1.0,
                                  margin = margin(t = 7, b = 7, l = 3, r = 3)),
        panel.spacing.x = grid::unit(16, "pt"),
        panel.spacing.y = grid::unit(13, "pt"),
        panel.grid.major.x = element_line(linewidth = 0.25,
                                          colour = "#E8EBED"),
        legend.position = "none",
        plot.margin = margin(4, 6, 4, 6)
      )
  }

  community_plot <- make_setting_figure1("Community")
  hospital_plot <- make_setting_figure1("Hospital")

  body <- gtable::gtable_matrix(
    name = "figure1_setting_halves",
    grobs = matrix(list(
      ggplotGrob(community_plot),
      grid::nullGrob(),
      ggplotGrob(hospital_plot)
    ), nrow = 1L),
    widths = grid::unit.c(grid::unit(1, "null"),
                          grid::unit(24, "pt"),
                          grid::unit(1, "null")),
    heights = grid::unit(1, "null")
  )

  shared_legend <- grid::grobTree(
    grid::rectGrob(x = 0.405, y = 0.5,
      width = grid::unit(20, "pt"), height = grid::unit(20, "pt"),
      gp = grid::gpar(fill = PHENOTYPE_COLOURS[["Non-resistant"]], col = NA)),
    grid::textGrob("Non-resistant", x = 0.425, y = 0.5, just = "left",
      gp = grid::gpar(fontsize = 16)),
    grid::rectGrob(x = 0.58, y = 0.5,
      width = grid::unit(20, "pt"), height = grid::unit(20, "pt"),
      gp = grid::gpar(fill = PHENOTYPE_COLOURS[["Resistant"]], col = NA)),
    grid::textGrob("Resistant", x = 0.60, y = 0.5, just = "left",
      gp = grid::gpar(fontsize = 16))
  )
  combined <- gtable::gtable(
    widths = grid::unit(1, "null"),
    heights = grid::unit.c(grid::unit(0.42, "in"),
                           grid::unit(0.36, "in"),
                           grid::unit(1, "null"),
                           grid::unit(0.54, "in"))
  )
  combined <- gtable::gtable_add_grob(combined,
    grid::textGrob("Active Pneumococcal Disease Burden by Resistance Phenotype",
      gp = grid::gpar(fontsize = 20, fontface = "bold")), t = 1, l = 1)
  combined <- gtable::gtable_add_grob(combined,
    grid::textGrob(
      "mean symptomatic burden across stochastic runs | percentages indicate mean phenotype composition by the end of the simulation period (aggregate)",
      gp = grid::gpar(fontsize = 12)), t = 2, l = 1)
  combined <- gtable::gtable_add_grob(combined, body, t = 3, l = 1)
  combined <- gtable::gtable_add_grob(combined, shared_legend, t = 4, l = 1)

  save_study(combined,
    "figure1_symptomatic_resistant_nonresistant_areas", 19.2, 15.2)
  invisible(combined)
}

# ------------- PATHWAY DECOMPOSITION FOR FIGURE 2 (STUDY FIGURE 4) ------------------

original_summary_filename <- function(setting_name) {
  file.path(original_tables, paste0(setting_name,
    "_resistance_three_pathway_annual_summary.csv"))
}

validate_against_original_mechanisms <- function(d, setting_name) {
  mechanism_file <- file.path(original_tables, "resistance_mechanism_summary.csv")
  if (!file.exists(mechanism_file)) {
    message("Original mechanism summary not found; pathway internal checks only.")
    return(invisible(TRUE))
  }
  m <- data.table::fread(mechanism_file, showProgress = FALSE)
  required_cols(m, c("scenario_id", "setting", "window_end_day",
    "resistant_transmission_acquisitions_mean", "selection_events_mean"),
    "Original resistance mechanism summary")
  m <- m[setting == setting_name & window_end_day == 1825L &
           scenario_id %in% scenario_ids]
  if (nrow(m) != length(scenario_ids) || anyDuplicated(m$scenario_id)) {
    stop("Incomplete original mechanism summary for ", setting_name, ".")
  }
  summary_check <- d[, .(
    selection = sum(mean_events[pathway == "Within-host selection"]),
    transmission = sum(mean_events[pathway != "Within-host selection"])
  ), by = scenario_id]
  audit <- merge(summary_check,
    m[, .(scenario_id,
      reference_selection = selection_events_mean,
      reference_transmission = resistant_transmission_acquisitions_mean)],
    by = "scenario_id", all = TRUE)
  if (anyNA(audit) || any(abs(audit$selection - audit$reference_selection) >
                  (1e-4 + 1e-8 * abs(audit$reference_selection))) ||
      any(abs(audit$transmission - audit$reference_transmission) >
                  (1e-4 + 1e-8 * abs(audit$reference_transmission)))) {
    stop("The ", setting_name, " source-origin summaries do not reconcile with ",
      "the original resistance_mechanism_summary.csv. Rebuild the original ",
      "pathway tables/checkpoints together.", call. = FALSE)
  }
  message("Validated ", setting_name,
    " source-origin totals against the original resistance-mechanism summary.")
  invisible(TRUE)
}

community_origin_checkpoint_paths <- function() {
  vapply(scenario_ids, function(sid) {
    file.path(original_checkpoints, "COMMUNITY_RESISTANT_ORIGIN",
              paste0(safe_name(sid), ".rds"))
  }, character(1))
}

load_community_pooled_from_mechanisms <- function() {
  path <- file.path(original_tables, "resistance_mechanism_summary.csv")
  if (file.exists(path)) {
    message("Community source-origin split is not cached for all scenarios; ",
            "loading pooled community transmission from: ", path)
    m <- data.table::fread(path, showProgress = FALSE)
    required_cols(m, c("scenario_id", "setting", "window_end_day",
      "resistant_transmission_acquisitions_mean", "selection_events_mean"),
      "Original resistance-mechanism summary")
    m <- m[setting == "community" & window_end_day == 1825L &
             scenario_id %in% scenario_ids]
    if (nrow(m) != length(scenario_ids) || anyDuplicated(m$scenario_id) ||
        !setequal(as.character(m$scenario_id), scenario_ids)) {
      stop("The original resistance-mechanism summary is incomplete or ",
           "duplicated for community scenarios: ", path, call. = FALSE)
    }
    d <- data.table::rbindlist(list(
      m[, .(scenario_id, pathway = "Onward resistant transmission",
            mean_events = as.numeric(resistant_transmission_acquisitions_mean))],
      m[, .(scenario_id, pathway = "Within-host selection",
            mean_events = as.numeric(selection_events_mean))]
    ))
  } else {
    message("Original mechanism summary not found. Loading ",
            "community pathways from existing run_flow/run_events RDS files.")
    pieces <- lapply(scenario_ids, function(sid) {
      directory <- file.path(original_checkpoints, safe_name(sid))
      flow_path <- file.path(directory, "run_flow.rds")
      events_path <- file.path(directory, "run_events.rds")
      if (!file.exists(flow_path) || !file.exists(events_path)) {
        stop("Cannot produce community Figure 3 without the source-origin ",
             "summary or existing mechanism checkpoints for ", sid, ".\n",
             "Missing: ", paste(c(flow_path, events_path)[
               !file.exists(c(flow_path, events_path))], collapse = "\n"),
             call. = FALSE)
      }
      f <- data.table::as.data.table(readRDS(flow_path))
      e <- data.table::as.data.table(readRDS(events_path))
      required_cols(f, c("run", "setting", "strain", "window_end_day",
                         "transmission_acquisitions"), paste0(sid, " run_flow"))
      required_cols(e, c("run", "setting", "window_end_day",
                         "selection_events"), paste0(sid, " run_events"))
      f <- f[setting == "community" & strain == "resistant" &
             window_end_day == 1825L,
             .(events = sum(transmission_acquisitions)), by = run]
      e <- e[setting == "community" & window_end_day == 1825L,
             .(events = sum(selection_events)), by = run]
      if (!nrow(f) || !nrow(e) || anyDuplicated(f$run) || anyDuplicated(e$run) ||
          !setequal(f$run, e$run)) {
        stop("Community run coverage differs between mechanism ",
             "checkpoints for ", sid, call. = FALSE)
      }
      data.table::data.table(
        scenario_id = sid,
        pathway = c("Onward resistant transmission", "Within-host selection"),
        mean_events = c(mean(f$events), mean(e$events)))
    })
    d <- data.table::rbindlist(pieces, use.names = TRUE)
  }
  if (anyNA(d$mean_events) || any(!is.finite(d$mean_events)) ||
      any(d$mean_events < 0)) {
    stop("Invalid/negative community resistance-generation means.",
         call. = FALSE)
  }
  d
}

# Fallback if the original pathway analysis was interrupted after it created checkpoint files.
load_pathways_from_original_checkpoints <- function(setting_name) {
  message("No aggregated ", setting_name,
          " annual table found; assembling from existing RDS checkpoints.")
  pieces <- lapply(seq_len(nrow(scenario_rows)), function(i) {
    row <- scenario_rows[i]
    sid <- as.character(row$scenario_id)
    original_sid_dir <- file.path(original_checkpoints, safe_name(sid))
    run_flow_path <- file.path(original_sid_dir, "run_flow.rds")
    run_events_path <- file.path(original_sid_dir, "run_events.rds")
    missing <- c(run_flow_path, run_events_path)[
      !file.exists(c(run_flow_path, run_events_path))]
    if (length(missing)) {
      stop("Missing original scenario checkpoints for ", sid, ":\n",
           paste(missing, collapse = "\n"), call. = FALSE)
    }
    flow <- as.data.table(readRDS(run_flow_path))
    evt <- as.data.table(readRDS(run_events_path))
    required_cols(flow, c("run", "window_start_day", "window_end_day",
      "setting", "strain", "transmission_acquisitions"),
      paste0(sid, " original run_flow checkpoint"))
    required_cols(evt, c("run", "window_start_day", "window_end_day",
      "setting", "selection_events"),
      paste0(sid, " original run_events checkpoint"))
    flow <- flow[setting == setting_name & strain == "resistant" &
                   window_end_day == 1825L,
      .(transmission = sum(transmission_acquisitions)),
      by = .(run, window_start_day, window_end_day)]
    evt <- evt[setting == setting_name & window_end_day == 1825L,
      .(selection = sum(selection_events)),
      by = .(run, window_start_day, window_end_day)]
    ref <- merge(flow, evt,
      by = c("run", "window_start_day", "window_end_day"), all = TRUE)
    if (!nrow(ref)) stop("No  checkpoint data for ", sid,
                         " / ", setting_name, call. = FALSE)
    for (v in c("transmission", "selection")) {
      ref[is.na(get(v)), (v) := 0]
    }
    if (setting_name == "hospital") {
      origin_path <- file.path(original_sid_dir, "hospital_origin.rds")
      if (!file.exists(origin_path)) stop("Missing hospital-origin checkpoint: ",
          origin_path, call. = FALSE)
      origin <- as.data.table(readRDS(origin_path))
      required_cols(origin, c("run", "window_start_day", "window_end_day",
         "strain", "source_origin", "count_scaled"),
         paste0(sid, " hospital_origin checkpoint"))
      origin <- origin[strain == "resistant" & window_end_day == 1825L,
        .(origin_events = sum(count_scaled)),
        by = .(run, window_start_day, window_end_day, source_origin)]
    } else {
      origin_path <- file.path(original_checkpoints, "COMMUNITY_RESISTANT_ORIGIN",
                                paste0(safe_name(sid), ".rds"))
      if (!file.exists(origin_path)) {
        stop("Community source-origin checkpoint is missing for ", sid, ":\n",
          origin_path, "\nThe original run_flow.rds does not retain this split. ",
          "Run RESISTANCE PATHWAY ANALYSIS(10).R once to generate its ",
          "COMMUNITY_RESISTANT_ORIGIN cache, or supply its completed annual ",
          "three-pathway summary.", call. = FALSE)
      }
      wrapped <- readRDS(origin_path)
      if (!is.list(wrapped) || is.null(wrapped$data) ||
          is.null(wrapped$signature)) {
        stop("Unrecognised community-origin checkpoint format: ", origin_path)
      }
      origin <- as.data.table(wrapped$data)
      required_cols(origin, c("run", "window_start_day", "window_end_day",
         "source_origin", "origin_events"),
         paste0(sid, " community origin checkpoint"))
      origin <- origin[window_end_day == 1825L,
        .(origin_events = sum(origin_events)),
        by = .(run, window_start_day, window_end_day, source_origin)]
      # This cache is separately versioned and source-file signed by the
      # original analysis. Reject old/modified source data instead of trusting it.
      raw_file <- result_file(as.character(row$prefix), "_transmission_pathways.csv")
      if (!file.exists(raw_file)) {
        stop("Cannot verify source signature for community cache: ", raw_file,
             call. = FALSE)
      }
      info <- file.info(raw_file)
      expected_signature <- list(
        path = normalizePath(raw_file, winslash = "/", mustWork = TRUE),
        size = as.numeric(info$size), mtime = as.numeric(info$mtime),
        version = "community_resistant_origin_v1")
      if (!identical(wrapped$signature, expected_signature)) {
        stop("Community-origin checkpoint is stale for ", sid,
             ". Refresh it using the original pathway analysis.", call. = FALSE)
      }
    }
    if (nrow(origin) &&
        (anyNA(origin$source_origin) ||
         any(!origin$source_origin %in% c("community", "hospital")))) {
      stop("Invalid source_origin categories in cached data for ", sid)
    }
    keys <- c("run", "window_start_day", "window_end_day")
    if (nrow(origin) && nrow(origin[!ref, on = keys])) {
      stop("Source-origin checkpoint includes runs absent from  ",
           "mechanism checkpoints for ", sid, call. = FALSE)
    }
    completed <- ref[, .(source_origin = c("community", "hospital")), by = keys]
    completed <- merge(completed, origin, by = c(keys, "source_origin"),
      all.x = TRUE, sort = FALSE)
    completed[is.na(origin_events), origin_events := 0]
    total_origin <- completed[, .(by_origin = sum(origin_events)), by = keys]
    audit <- merge(ref, total_origin, by = keys, all.x = TRUE)
    audit[is.na(by_origin), by_origin := 0]
    if (any(abs(audit$by_origin - audit$transmission) >
            (1e-5 + 1e-9 * pmax(abs(audit$by_origin),
                                abs(audit$transmission))))) {
      stop("Cached ", setting_name, " resistant-source origins do not add up ",
        "to resistant transmission in ", sid, ". No plot produced.",
        call. = FALSE)
    }
    origin_mean <- completed[, .(mean_events = mean(origin_events)),
      by = source_origin]
    origin_mean[, pathway := paste0("Onward resistant transmission: ",
       source_origin, "-origin source")]
    selection_mean <- data.table(
      pathway = "Within-host selection", mean_events = mean(ref$selection))
    out <- rbindlist(list(origin_mean[, .(pathway, mean_events)], selection_mean))
    out[, scenario_id := sid]
    message("Loaded ", setting_name, " run-level checkpoints for ", sid, ".")
    out
  })
  rbindlist(pieces, use.names = TRUE)
}

get_setting_pathways <- function(setting_name) {
  if (!setting_name %in% c("hospital", "community")) {
    stop("Unknown setting: ", setting_name)
  }
  if (!isTRUE(USE_ORIGINAL_PATHWAY_OUTPUTS)) {
    stop("This study workflow requires aggregated pathway outputs.")
  }
  original_summary <- original_summary_filename(setting_name)
  if (file.exists(original_summary)) {
    message("Loading aggregated ", setting_name,
            " pathway table: ", original_summary)
    d <- data.table::fread(original_summary, showProgress = FALSE)
    required_cols(d, c("scenario_id", "pathway", "events_mean", "year"),
                  paste0(setting_name, " original annual pathway summary"))
    d <- d[year == 5L & scenario_id %in% scenario_ids,
           .(scenario_id, pathway, mean_events = as.numeric(events_mean))]
    if (!nrow(d)) stop("No  rows in ", original_summary)
  } else if (setting_name == "community" &&
             !all(file.exists(community_origin_checkpoint_paths()))) {
    d <- load_community_pooled_from_mechanisms()
  } else {
    d <- load_pathways_from_original_checkpoints(setting_name)
  }
  d[, pathway := as.character(pathway)]
  d[, pathway := sub("^Resistant transmission", "Onward resistant transmission",
                     pathway)]
  source_split_available <- !any(d$pathway == "Onward resistant transmission")
  full_pathways <- c("Onward resistant transmission: community-origin source",
                     "Onward resistant transmission: hospital-origin source",
                     "Within-host selection")
  pooled_pathways <- c("Onward resistant transmission", "Within-host selection")
  expected_pathways <- if (source_split_available) full_pathways else pooled_pathways
  if (setting_name == "hospital" && !source_split_available) {
    stop("Hospital source-origin information must not be silently pooled.",
         call. = FALSE)
  }
  if (anyNA(d$mean_events) || any(!is.finite(d$mean_events)) ||
      any(d$mean_events < 0) || any(!d$pathway %in% expected_pathways)) {
    stop("Invalid pathway counts/categories for ", setting_name,
         ". Check the original summaries/checkpoints.", call. = FALSE)
  }
  by_scenario <- d[, .(n_pathways = .N,
                       valid_set = setequal(as.character(pathway), expected_pathways)),
                   by = scenario_id]
  if (anyDuplicated(d[, .(scenario_id, pathway)]) ||
      !setequal(as.character(d$scenario_id), scenario_ids) ||
      nrow(by_scenario) != length(scenario_ids) ||
      any(by_scenario$n_pathways != length(expected_pathways)) ||
      any(!by_scenario$valid_set)) {
    stop("Incomplete/duplicate  pathways for ", setting_name,
         ": expected ", length(expected_pathways),
         " correctly labelled pathways per scenario.", call. = FALSE)
  }
  validate_against_original_mechanisms(d, setting_name)
  if (setting_name == "community" && source_split_available &&
      !any(d[pathway == "Onward resistant transmission: hospital-origin source",
             mean_events] > 0)) {
    d <- d[pathway != "Onward resistant transmission: hospital-origin source"]
    message("No hospital-origin resistant acquisitions in the community: ",
            "plotting resistant transmission and selection only.")
  }
  d <- add_scenario_factor(d)
  d[, pathway := factor(pathway,
    levels = c("Onward resistant transmission: community-origin source",
               "Onward resistant transmission: hospital-origin source",
               "Onward resistant transmission",
               "Within-host selection"))]
  d[, source_origin_split_available := source_split_available]
  d[, `:=`(
    scenario_total = sum(mean_events),
    share_percent = 100 * mean_events / pmax(sum(mean_events), 1e-12)
  ), by = scenario_id]
  d[, percent_label := sprintf("%.2f%%", share_percent)]
  d[, setting := tools::toTitleCase(setting_name)]
  message("Ready to plot ", setting_name, " Figure ",
          ifelse(setting_name == "hospital", "2", "3"),
          " (no raw transmission file read).")
  d
}

make_pathway_plot <- function(setting_name, number) {
  d <- get_setting_pathways(setting_name)
  pooled_community <- setting_name == "community" &&
    !isTRUE(unique(d$source_origin_split_available))
  levels_for_plot <- rev(unname(scenario_labels[scenario_ids]))
  d[, scenario_label := factor(as.character(scenario_label), levels = levels_for_plot)]
  if (setting_name == "community") {
    d[, show_inside_label := mean_events > 0 &
        !(as.character(pathway) == "Within-host selection" &
          scenario_id %in% c("combined", "full_combined"))]
  } else {
    d[, show_inside_label := mean_events >= 0.056 * max(scenario_total) |
        (grepl("hospital-origin source$", as.character(pathway)) & mean_events > 0)]
  }
  d[, inside_label := ifelse(show_inside_label & mean_events > 0,
                             percent_label, "")]
  totals <- d[, .(total_mean_events = sum(mean_events)), by = scenario_label]
  fwrite(d[, .(scenario_id, setting, pathway = as.character(pathway),
               source_origin_split_available, year5_mean_events = mean_events,
               percent_of_scenario = share_percent)],
         file.path(table_dir, paste0("figure", number, "_", setting_name,
                                    "_year5_pathways.csv")))
  present <- levels(d$pathway)[levels(d$pathway) %in% as.character(d$pathway)]
  p <- ggplot(d, aes(x = scenario_label, y = mean_events, fill = pathway)) +
    geom_col(width = 0.74, colour = "white", linewidth = 0.25) +
    geom_text(aes(label = inside_label, colour = pathway),
      position = position_stack(vjust = 0.5), fontface = "bold",
      size = 3.3, show.legend = FALSE) +
    geom_text(data = totals, inherit.aes = FALSE,
      aes(x = scenario_label, y = total_mean_events,
          label = scales::comma(round(total_mean_events))),
      hjust = -0.14, size = 3.35, colour = "#263547") +
    coord_flip(clip = "off") +
    scale_fill_manual(values = PATHWAY_COLOURS, breaks = present, drop = TRUE) +
    scale_colour_manual(values = c(
      "Onward resistant transmission: community-origin source" = "white",
      "Onward resistant transmission: hospital-origin source" = "#253344",
      "Onward resistant transmission" = "white", "Within-host selection" = "white"),
      guide = "none") +
    scale_y_continuous(labels = scales::label_comma(accuracy = 1),
      limits = c(0, max(totals$total_mean_events) * 1.17),
      expand = expansion(mult = c(0, 0))) +
    labs(title = if (setting_name == "hospital") {
      "Resistance Generation Events in Hospital by Pathway and Scenario"
    } else {
      "Resistance Generation Events in Community by Pathway and Scenario"
    },
      subtitle = if (pooled_community) {
        paste0("mean resistance generation events across stochastic runs by the end of the simulation period (aggregate)")
      } else {
        "mean resistance generation events across stochastic runs by the end of the simulation period (aggregate)"
      },
      x = NULL, y = "Number of Resistance Generation Events", fill = NULL) +
    pub_theme(11) +
    theme(panel.grid.major.x = element_line(colour = "#EDF0F2", linewidth = 0.28),
          axis.text.y = element_text(size = 10, colour = "#263547"),
          axis.text.x = element_text(size = 9.5),
          legend.text = element_text(size = 10)) +
    guides(fill = guide_legend(nrow = length(present), byrow = TRUE))
  stem <- paste0("figure", number, "_", setting_name,
                 "_resistance_pathways_year5")
  if (pooled_community) stem <- paste0(stem, "_sources_pooled")
  save_study(p, stem, 13.2, 7.7)
  invisible(p)
}

# ----------------- FIGURE 3 (STUDY FIGURE 5A): ELIGIBLE ANTIBIOTIC COURSES ---------------------

all_year5_selection <- function() {
  raw <- get_all(prepare_selection)
  raw <- raw[window_end_day == 1825L]
  if (uniqueN(raw$scenario_id) != 8L || uniqueN(raw$setting) != 2L)
    stop("Figure 4 requires  community/hospital results for all eight scenarios.")
  d <- raw[, .(
    eligible_courses = mean(eligible_courses),
    selection_events = mean(selection_events),
    total_recorded_courses = mean(total_recorded_courses),
    n_runs = uniqueN(run)),
    by = .(scenario_id, setting)]
  d <- add_scenario_factor(d)
  d[, setting_label := factor(tools::toTitleCase(setting),
                              levels = c("Community", "Hospital"))]
  d[, selection_per_eligible_course := fifelse(eligible_courses > 0,
                                               selection_events / eligible_courses, NA_real_)]
  d
}

make_figure4 <- function() {
  d <- all_year5_selection()
  base <- d[scenario_id == "baseline", .(setting, baseline_courses = eligible_courses)]
  d <- merge(d, base, by = "setting", all.x = TRUE, sort = FALSE)
  d[, reduction_vs_baseline_pct := 100 * (1 - eligible_courses / baseline_courses)]
  fwrite(d[, .(scenario_id, setting, n_runs, eligible_courses,
               total_recorded_courses, selection_events,
               selection_per_eligible_course, reduction_vs_baseline_pct)],
         file.path(table_dir, "figure4_year5_eligible_courses.csv"))
  d[, scenario_label := factor(as.character(scenario_label),
                                levels = rev(unname(scenario_labels[scenario_ids])))]
  d[, label := scales::comma(round(eligible_courses))]
  dodge <- position_dodge(width = 0.80)
  p <- ggplot(d, aes(x = scenario_label, y = eligible_courses,
                      fill = setting_label, group = setting_label)) +
    geom_col(position = dodge, width = 0.70) +
    geom_text(aes(label = label), position = dodge,
              hjust = -0.10, size = 3.0, colour = "#283847") +
    coord_flip(clip = "off") +
    scale_fill_manual(
      values = c("Community" = "#5E9A86", "Hospital" = "#937BB3"),
      breaks = c("Community", "Hospital")) +
    scale_y_continuous(labels = scales::label_comma(accuracy = 1),
                       expand = expansion(mult = c(0, 0.19))) +
    labs(title = "Eligible Antibiotic Course Initiations by Scenario",
      subtitle = "mean number of antibiotic courses initiated during non-resistant pneumococcal episodes across stochastic runs by the end of the simulation period (aggregate)",
      x = NULL, y = "Number of Eligible Antibiotic Course Initiations", fill = NULL) +
    pub_theme(11) +
    theme(axis.text.y = element_text(size = 9.5),
      panel.grid.major.x = element_line(colour = "#EDF0F2", linewidth = 0.25),
      legend.position = "bottom") +
    guides(fill = guide_legend(nrow = 1))
  save_study(p, "figure4_eligible_antibiotic_courses_eight_scenarios", 13.4, 9.2)
  invisible(p)
}

# -------------------------------- EXECUTION -----------------------------------

# Each choice invokes only the data preparations it needs.
if ("1" %in% FIGURES_TO_RUN) make_figure1()
if ("2" %in% FIGURES_TO_RUN) make_pathway_plot("hospital", "2")
if ("3" %in% FIGURES_TO_RUN) make_pathway_plot("community", "3")
if ("4" %in% FIGURES_TO_RUN) make_figure4()
message("Completed requested study figures. Output directory: ", plot_root)

