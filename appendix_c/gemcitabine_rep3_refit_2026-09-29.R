# =============================================================================
# Gemcitabine dose-response refit: AsPC-1 vs SUIT-2, 17 July 2026 assay (rep3)
# Written 2026-09-29. Supersedes the GR calculation in the original script.
#
# What changed versus the original analysis
#   1. GR values use a COMMON time-zero reference per cell line (Hafner et al.
#      2016, Nat Methods 13:521-527), not each treated well's own time zero
#      combined with the vehicle endpoint.
#        primary:     50%-trimmed mean of time-zero counts over all usable wells
#        sensitivity: mean time-zero count of vehicle wells only
#   2. The Hill-slope upper bound is an argument. SUIT-2 hit the bound of 5 in
#      the original fits, so a hill <= 20 sensitivity fit is included.
#   3. Readout is labelled correctly: total cell (object) count per image from
#      Incucyte Cell-by-Cell analysis job 1730, not confluence.
#   4. GRinf (fitted lower plateau) and GRmax (observed mean GR at the highest
#      usable dose) are reported alongside GR50.
#   5. Every output goes into a NEW folder with a NEW prefix. The original
#      "ASPC1_SUIT2_17_07_2026_*" files are never touched.
#
# Inputs: unchanged from the original script.
# Relative-response IC50 does not depend on the time-zero reference, so it
# should reproduce the original 24.4 nM (AsPC-1) and 7.77 nM (SUIT-2) exactly
# in the hill <= 5 runs. Gate A below checks this.
# =============================================================================

# ----------------------------
# 0. Packages (install once beforehand if needed)
# ----------------------------
suppressPackageStartupMessages({
  library(readr); library(readxl); library(dplyr); library(tidyr)
  library(ggplot2); library(stringr); library(minpack.lm)
})

# ----------------------------
# 1. File paths and output location
# ----------------------------
plate_map_file <- "/Users/blake01/Documents/platemap_384_aspc1_suit2_rep3.xlsx"
incucyte_file  <- "/Users/blake01/Documents/PDA_cell_lines_GEMCITABINE_384_well_17_07_2026.txt"

out_dir <- file.path(dirname(incucyte_file), "gemcitabine_rep3_refit_2026-09-29")
if (dir.exists(out_dir) && length(list.files(out_dir)) > 0) {
  stop("Output folder already exists and is not empty: ", out_dir,
       "\nRename or remove it deliberately before re-running; nothing was overwritten.")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
base_prefix <- "rep3_refit"
out <- function(...) file.path(out_dir, paste0(base_prefix, "_", ...))

# ----------------------------
# 2. Settings (unchanged from the original unless noted)
# ----------------------------
endpoint_target_hour <- 120   # 120 h post drug; drug added at Elapsed = 0 immediately before imaging
endpoint_tolerance_h <- 6
time0_target_hour    <- 0
time0_tolerance_h    <- 6
treat_zero_as_missing <- TRUE # zero counts = failed image loads (see job 1730 processing errors)
min_reps_per_dose    <- 3
x0_trim_fraction     <- 0.25  # trim 25% from each tail = 50% trimmed mean (Hafner et al. 2016)

readout_label <- "cell count per image"

# Original values, used only for the reproducibility gate
original_IC50_nM <- c(ASPC1 = 24.4, `SUIT-2` = 7.77)

# ----------------------------
# 3. Plate map
# ----------------------------
plate_map <- readxl::read_excel(plate_map_file, sheet = "Well List") %>%
  dplyr::rename(
    well = Well, row = Row, column = Column, cell_line = `Cell line`,
    dose_label = Gemcitabine, concentration_nM = Concentration_nM,
    replicate = Replicate, role = Role, include_in_ic50 = Include_in_IC50, notes = Notes
  ) %>%
  dplyr::mutate(
    well = stringr::str_trim(as.character(well)),
    cell_line = stringr::str_trim(as.character(cell_line)),
    dose_label = stringr::str_trim(as.character(dose_label)),
    include_in_ic50 = stringr::str_trim(as.character(include_in_ic50)),
    concentration_nM = as.numeric(concentration_nM),
    concentration_uM = concentration_nM / 1000,
    replicate = as.integer(replicate)
  ) %>%
  dplyr::filter(include_in_ic50 == "Yes", !is.na(cell_line), !is.na(concentration_nM), !is.na(well))

# ----------------------------
# 4. Incucyte export (line 1 = vessel name only, so skip = 1)
# ----------------------------
raw <- readr::read_tsv(incucyte_file, skip = 1, na = c("", "NA", "NaN", "nan"),
                       show_col_types = FALSE)
names(raw) <- names(raw) %>% stringr::str_replace_all("[\r\n]", "") %>% stringr::str_trim()
raw <- raw %>% dplyr::mutate(Elapsed = as.numeric(Elapsed))

incucyte_wells <- setdiff(names(raw), c("Date Time", "Elapsed"))
usable_wells_in_file <- intersect(unique(plate_map$well), incucyte_wells)
not_in_export <- setdiff(unique(plate_map$well), incucyte_wells)
cat("Plate-map wells:", length(unique(plate_map$well)),
    "| in export:", length(usable_wells_in_file),
    "| not in export (doses not prepared):", length(not_in_export), "\n")

# ----------------------------
# 5. Long format and missing flags
# ----------------------------
inc_long <- raw %>%
  dplyr::select(`Date Time`, Elapsed, dplyr::all_of(usable_wells_in_file)) %>%
  tidyr::pivot_longer(dplyr::all_of(usable_wells_in_file), names_to = "well",
                      values_to = "count_raw") %>%
  dplyr::left_join(plate_map, by = "well") %>%
  dplyr::mutate(
    count_raw = suppressWarnings(as.numeric(count_raw)),
    missing_scan = is.na(count_raw) | (treat_zero_as_missing & count_raw <= 0),
    cell_count_t = dplyr::if_else(missing_scan, NA_real_, count_raw)
  )

# ----------------------------
# 6. Time zero and endpoint per well
# ----------------------------
time0_df <- inc_long %>%
  dplyr::filter(!is.na(cell_count_t), abs(Elapsed - time0_target_hour) <= time0_tolerance_h) %>%
  dplyr::mutate(d = abs(Elapsed - time0_target_hour)) %>%
  dplyr::arrange(well, d, Elapsed) %>%
  dplyr::group_by(well) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
  dplyr::select(well, cell_count__time0 = cell_count_t, time0_actual_hour = Elapsed)

endpoint_df <- inc_long %>%
  dplyr::filter(!is.na(cell_count_t), abs(Elapsed - endpoint_target_hour) <= endpoint_tolerance_h) %>%
  dplyr::mutate(d = abs(Elapsed - endpoint_target_hour),
                at_or_before = Elapsed <= endpoint_target_hour) %>%
  dplyr::arrange(well, d, dplyr::desc(at_or_before)) %>%
  dplyr::group_by(well) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
  dplyr::select(well, cell_count = cell_count_t, endpoint_actual_hour = Elapsed)

analysis_all <- plate_map %>%
  dplyr::filter(well %in% usable_wells_in_file) %>%
  dplyr::left_join(time0_df, by = "well") %>%
  dplyr::left_join(endpoint_df, by = "well") %>%
  dplyr::mutate(usable_for_analysis = !is.na(cell_count__time0) & !is.na(cell_count))

readr::write_csv(analysis_all, out("analysis_all_wells.csv"))

# ----------------------------
# 7. Controls, time-zero references and seeding balance
# ----------------------------
usable <- analysis_all %>% dplyr::filter(usable_for_analysis)

ctrl_df <- usable %>%
  dplyr::filter(concentration_nM == 0) %>%
  dplyr::group_by(cell_line) %>%
  dplyr::summarise(cell_count__ctrl = mean(cell_count), ctrl_sd = sd(cell_count),
                   ctrl_n = dplyr::n(), .groups = "drop")

x0_df <- usable %>%
  dplyr::group_by(cell_line) %>%
  dplyr::summarise(
    x0_trim    = mean(cell_count__time0, trim = x0_trim_fraction),
    x0_vehicle = mean(cell_count__time0[concentration_nM == 0]),
    x0_treated = mean(cell_count__time0[concentration_nM > 0]),
    .groups = "drop"
  ) %>%
  dplyr::mutate(vehicle_over_treated_time0 = x0_vehicle / x0_treated)

cat("\nTime-zero references (cell count per image):\n"); print(x0_df)
readr::write_csv(dplyr::left_join(x0_df, ctrl_df, by = "cell_line"), out("time0_references_and_controls.csv"))

# ----------------------------
# 8. Response table for a given time-zero reference
# ----------------------------
make_response <- function(x0_col) {
  usable %>%
    dplyr::filter(concentration_nM > 0) %>%
    dplyr::left_join(ctrl_df %>% dplyr::select(cell_line, cell_count__ctrl), by = "cell_line") %>%
    dplyr::left_join(x0_df, by = "cell_line") %>%
    dplyr::mutate(
      x0 = .data[[x0_col]],
      relative_cell = cell_count / cell_count__ctrl,
      GR_value = dplyr::if_else(cell_count > 0 & cell_count__ctrl > x0,
                                2^(log2(cell_count / x0) / log2(cell_count__ctrl / x0)) - 1,
                                NA_real_)
    )
}

summarise_response <- function(resp) {
  resp %>%
    dplyr::group_by(cell_line, dose_label, concentration_nM, concentration_uM) %>%
    dplyr::summarise(
      n_usable = dplyr::n(),
      mean_relative_cell = mean(relative_cell, na.rm = TRUE),
      sem_relative_cell  = sd(relative_cell, na.rm = TRUE) / sqrt(n_usable),
      mean_GR = mean(GR_value, na.rm = TRUE),
      sem_GR  = sd(GR_value, na.rm = TRUE) / sqrt(sum(!is.na(GR_value))),
      .groups = "drop"
    ) %>%
    dplyr::arrange(cell_line, concentration_uM)
}

# Doses bracketing the 50% crossing in the observed means (model-free check)
observed_bracket <- function(summ, cell_line_name, col) {
  d <- summ %>% dplyr::filter(cell_line == cell_line_name, n_usable >= min_reps_per_dose) %>%
    dplyr::arrange(concentration_nM)
  y <- d[[col]]
  i <- which(y[-length(y)] >= 0.5 & y[-1] < 0.5)[1]
  if (is.na(i)) return(c(NA_real_, NA_real_))
  c(d$concentration_nM[i], d$concentration_nM[i + 1])
}

# ----------------------------
# 9. Bounded 4PL fit
# ----------------------------
bounds_lower <- c(bottom = -1,  top = 0.4, ec50 = 1e-6)
bounds_upper <- c(bottom = 1.5, top = 1.5, ec50 = 100)
hill_lower   <- 0.2

fit_bounded_4pl <- function(summ, response_col, cell_line_name, start_ec50_uM, hill_upper) {
  fit_df <- summ %>%
    dplyr::filter(cell_line == cell_line_name, n_usable >= min_reps_per_dose) %>%
    dplyr::select(concentration_uM, response = dplyr::all_of(response_col)) %>%
    dplyr::filter(is.finite(response), concentration_uM > 0)
  if (nrow(fit_df) < 5) { warning("Too few doses for ", cell_line_name); return(NULL) }
  tryCatch(
    minpack.lm::nlsLM(
      response ~ bottom + (top - bottom) / (1 + (concentration_uM / ec50)^hill),
      data = fit_df,
      start = list(bottom = min(fit_df$response), top = max(fit_df$response),
                   ec50 = start_ec50_uM, hill = 1),
      lower = c(bounds_lower, hill = hill_lower),
      upper = c(bounds_upper, hill = hill_upper),
      control = minpack.lm::nls.lm.control(maxiter = 1000)
    ),
    error = function(e) { warning("Fit failed: ", cell_line_name, " / ", response_col, ": ", e$message); NULL }
  )
}

dose_at_response <- function(y, bottom, top, ec50, hill) {
  r <- ((top - bottom) / (y - bottom)) - 1
  if (!is.finite(r) || r <= 0) return(NA_real_)
  ec50 * r^(1 / hill)
}

extract_params <- function(fit, metric, hill_upper) {
  if (is.null(fit)) return(NULL)
  p <- coef(fit)
  near <- function(a, b) abs(a - b) < 1e-6 * max(1, abs(b))
  tibble::tibble(
    metric = metric,
    bottom = unname(p["bottom"]), top = unname(p["top"]),
    ec50_midpoint_nM = unname(p["ec50"]) * 1000, hill = unname(p["hill"]),
    threshold50_nM = dose_at_response(0.5, p["bottom"], p["top"], p["ec50"], p["hill"]) * 1000,
    hill_upper_bound = hill_upper,
    hit_hill_upper = near(p["hill"], hill_upper),
    hit_hill_lower = near(p["hill"], hill_lower),
    hit_bottom_bound = near(p["bottom"], bounds_lower["bottom"]) | near(p["bottom"], bounds_upper["bottom"]),
    hit_top_bound = near(p["top"], bounds_lower["top"]) | near(p["top"], bounds_upper["top"])
  )
}

fmt_dose <- function(nM, lab) {
  if (is.na(nM)) return(paste0(lab, " not crossed"))
  if (nM < 1000) paste0(lab, " = ", signif(nM, 3), " nM") else paste0(lab, " = ", signif(nM / 1000, 3), " µM")
}

plot_curve <- function(resp, summ, fit, x50_nM, cell_line_name, ycol_well, ycol_mean, ycol_sem,
                       lab50, title, ylab, spec_label, file) {
  cs <- summ %>% dplyr::filter(cell_line == cell_line_name, n_usable >= min_reps_per_dose)
  cr <- resp %>% dplyr::filter(cell_line == cell_line_name, concentration_uM %in% cs$concentration_uM)
  grid <- tibble::tibble(concentration_uM = 10^seq(log10(min(cs$concentration_uM)),
                                                   log10(max(cs$concentration_uM)), length.out = 500))
  grid$pred <- if (!is.null(fit)) predict(fit, newdata = grid) else NA_real_
  p <- ggplot() +
    geom_point(data = cr, aes(concentration_uM, .data[[ycol_well]]), alpha = 0.3, size = 2) +
    geom_errorbar(data = cs, aes(concentration_uM, ymin = .data[[ycol_mean]] - .data[[ycol_sem]],
                                 ymax = .data[[ycol_mean]] + .data[[ycol_sem]]), width = 0.03) +
    geom_point(data = cs, aes(concentration_uM, .data[[ycol_mean]]), size = 3) +
    geom_line(data = grid, aes(concentration_uM, pred), linewidth = 1) +
    geom_hline(yintercept = 0.5, colour = "red", linetype = "dotted", linewidth = 0.7) +
    scale_x_log10() +
    labs(title = title,
         subtitle = paste0("120 h endpoint; ", spec_label, "; error bars = SEM across wells (technical)"),
         x = "Gemcitabine concentration (µM)", y = ylab) +
    theme_classic(base_size = 13)
  if (!is.na(x50_nM)) {
    p <- p + geom_vline(xintercept = x50_nM / 1000, colour = "red", linetype = "dashed", linewidth = 0.8) +
      annotate("text", x = x50_nM / 1000, y = 0.62, label = fmt_dose(x50_nM, lab50),
               colour = "red", hjust = -0.05, size = 4)
  }
  ggsave(file, p, width = 8, height = 5.5, dpi = 300)
  invisible(p)
}

# ----------------------------
# 10. Run one specification (time-zero reference x hill bound)
# ----------------------------
starts <- list(ASPC1 = c(ic50 = 0.1, gr50 = 0.1), `SUIT-2` = c(ic50 = 0.006, gr50 = 0.01))

run_spec <- function(spec_name, x0_col, hill_upper, make_plots = TRUE) {
  resp <- make_response(x0_col)
  summ <- summarise_response(resp)
  readr::write_csv(resp, out(spec_name, "_per_well_values.csv"))
  readr::write_csv(summ, out(spec_name, "_dose_summary.csv"))

  rows <- list()
  for (cl in names(starts)) {
    fit_rel <- fit_bounded_4pl(summ, "mean_relative_cell", cl, unname(starts[[cl]]["ic50"]), hill_upper)
    fit_gr  <- fit_bounded_4pl(summ, "mean_GR",            cl, unname(starts[[cl]]["gr50"]), hill_upper)
    pr <- extract_params(fit_rel, "Relative_cell_IC50", hill_upper)
    pg <- extract_params(fit_gr,  "GR50",               hill_upper)

    cs <- summ %>% dplyr::filter(cell_line == cl, n_usable >= min_reps_per_dose)
    top_dose <- max(cs$concentration_nM)
    gr_max <- cs$mean_GR[cs$concentration_nM == top_dose]
    br_rel <- observed_bracket(summ, cl, "mean_relative_cell")
    br_gr  <- observed_bracket(summ, cl, "mean_GR")

    pr <- dplyr::mutate(pr, bracket_low_nM = br_rel[1], bracket_high_nM = br_rel[2],
                        GRinf_fitted_bottom = NA_real_, GRmax_observed = NA_real_)
    pg <- dplyr::mutate(pg, bracket_low_nM = br_gr[1], bracket_high_nM = br_gr[2],
                        GRinf_fitted_bottom = bottom, GRmax_observed = gr_max)
    rows[[cl]] <- dplyr::bind_rows(pr, pg) %>%
      dplyr::mutate(spec = spec_name, x0_reference = x0_col, cell_line = cl,
                    highest_usable_dose_nM = top_dose, .before = 1)

    if (make_plots) {
      plot_curve(resp, summ, fit_rel, pr$threshold50_nM, cl, "relative_cell", "mean_relative_cell",
                 "sem_relative_cell", "IC50", paste0(cl, " gemcitabine relative cell number"),
                 "Endpoint cell count / vehicle endpoint cell count", spec_name,
                 out(spec_name, "_", cl, "_relative_IC50_plot.png"))
      plot_curve(resp, summ, fit_gr, pg$threshold50_nM, cl, "GR_value", "mean_GR", "sem_GR",
                 "GR50", paste0(cl, " gemcitabine GR curve"),
                 "GR value (cell count per image)", spec_name,
                 out(spec_name, "_", cl, "_GR50_plot.png"))
    }
  }
  dplyr::bind_rows(rows)
}

specs <- list(
  list(name = "primary_x0trim_hill5",    x0 = "x0_trim",    hill = 5),
  list(name = "sens_x0vehicle_hill5",    x0 = "x0_vehicle", hill = 5),
  list(name = "sens_x0trim_hill20",      x0 = "x0_trim",    hill = 20)
)
all_params <- dplyr::bind_rows(lapply(specs, function(s) run_spec(s$name, s$x0, s$hill)))
readr::write_csv(all_params, out("all_fit_parameters_all_specs.csv"))

# ----------------------------
# 11. Gates and summary
# ----------------------------
# Gate A: relative IC50 is independent of the time-zero reference, so the hill <= 5 runs
# must reproduce the original values (to 3 significant figures).
gateA <- all_params %>%
  dplyr::filter(metric == "Relative_cell_IC50", hill_upper_bound == 5) %>%
  dplyr::mutate(original = original_IC50_nM[cell_line],
                reproduces = abs(signif(threshold50_nM, 3) - original) < 1e-6)
print(gateA %>% dplyr::select(spec, cell_line, threshold50_nM, original, reproduces))
if (!all(gateA$reproduces)) {
  stop("Gate A failed: relative IC50 no longer reproduces the original values. ",
       "The data loading or dose summary differs from the original script -- do not use these outputs.")
}

# Gate B: the primary fit should sit inside the observed bracketing doses
gateB <- all_params %>% dplyr::filter(spec == "primary_x0trim_hill5") %>%
  dplyr::mutate(inside_bracket = threshold50_nM >= bracket_low_nM & threshold50_nM <= bracket_high_nM)
print(gateB %>% dplyr::select(cell_line, metric, threshold50_nM, bracket_low_nM, bracket_high_nM, inside_bracket))
if (!all(gateB$inside_bracket, na.rm = TRUE)) warning("A primary 50% dose lies outside its observed bracket -- inspect the plot.")

fold <- all_params %>%
  dplyr::select(spec, metric, cell_line, threshold50_nM) %>%
  tidyr::pivot_wider(names_from = cell_line, values_from = threshold50_nM) %>%
  dplyr::mutate(fold_ASPC1_over_SUIT2 = ASPC1 / `SUIT-2`)
cat("\n50% doses (nM) and fold difference by specification:\n"); print(fold)
readr::write_csv(fold, out("fold_difference_by_spec.csv"))

# Well numbers per dose, for figure legends
n_table <- usable %>%
  dplyr::group_by(cell_line, dose_label, concentration_nM) %>%
  dplyr::summarise(n_usable_wells = dplyr::n(), .groups = "drop") %>%
  dplyr::arrange(cell_line, concentration_nM)
readr::write_csv(n_table, out("usable_wells_per_dose.csv"))

# Provenance record
writeLines(c(
  paste("Run:", format(Sys.time())),
  paste("Incucyte file:", incucyte_file),
  paste("Plate map:", plate_map_file),
  "Readout: total cell (object) count per image, Incucyte Cell-by-Cell analysis job 1730",
  "Vessel: RB_FM_GEMIC50_Tray2 | ASPC1_SUIT2_Gemcitabine_third_screen_17_07_2026",
  "Drug added at Elapsed = 0 h immediately before imaging; endpoint 120 h",
  paste("Primary GR time-zero reference: mean(time0, trim =", x0_trim_fraction, ") over all usable wells"),
  "Sensitivities: vehicle-only time-zero reference; hill upper bound 20",
  capture.output(sessionInfo())
), out("provenance.txt"))

cat("\nAll outputs written to:", out_dir, "\n")
