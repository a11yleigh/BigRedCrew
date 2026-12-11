# Driveline PULSE Sensor Placement - Correction Parameters
# Six Sigma Black Belt Project
# Team Big Red Crew: Alexis Staveski, Ally Schwartz, Collin Shiang, Sophia Ramirez, Vedant Chavan
# SYSEN 5300, Cornell University
#
# Script Overview
# - Derives a multiplicative correction parameter k_p for each incorrect sensor
#   placement p from lab data, so that:
#       corrected torque = k_p * (torque read at placement p)
#       k_p = 1 / (1 + dbar_p / 100)
#   where dbar_p is the mean percent deviation from each thrower's ideal-placement
#   baseline, computed on raw throws (reps) and averaged afterwards.
# - Evaluates how much the correction reduces error against each thrower's own
#   baseline, eight ways:
#     0) Uncorrected (no correction applied)
#     Player-seen (parameters have seen the player AND the pitches being scored):
#     1) Parameters from experienced throwers only, applied to all throwers
#     2) Parameters from all throwers, applied to all throwers
#     Player-blind (parameters have never seen the player being corrected):
#     3) Leave-one-thrower-out, all throwers: each thrower is corrected with
#        parameters derived from the other five
#     4) Leave-one-thrower-out, experienced only: each thrower is corrected with
#        parameters derived from the experienced throwers other than themselves
#     Pitch-blind (parameters have seen the player but NOT the pitches being
#     scored; this matches the intended field use). Each thrower's 10 throws per
#     placement are split into odd/even halves; parameters built on one half
#     correct the other half, and vice versa, so every throw is scored once:
#     5) All-thrower parameters
#     6) Experienced-thrower parameters
#     7) Player-specific parameters (each thrower's own calibration half only)
# - All errors are calculated throw-by-throw (raw rep data) and averaged after.
# - Ends with a two-function toolkit (derive_correction_params / apply_correction)
#   that a team can run on its own lab calibration data and its own field data.
#
# Run after the main analysis script (uses `pulse_data` if it exists), or on its
# own (reads full_throw_data.csv).
# ------------------------------------------------------------------------------

library(dplyr)   # data manipulation
library(readr)   # read CSV
library(tidyr)   # pivoting
library(tibble)  # tidy data frames
library(purrr)   # map over leave-one-out folds
library(ggplot2) # figure

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
experienced_throwers = c("Thrower 1", "Thrower 5", "Thrower 6")

placement_levels = c("ideal", "long_displaced", "rot_90", "rot_180", "long_and_rot90")
placement_labels = c(
  long_displaced = "4.5 cm longitudinal",
  rot_90         = "90 deg rotation",
  rot_180        = "180 deg rotation",
  long_and_rot90 = "4.5 cm long. + 90 deg rotation"
)
conf_level = 0.95
z_crit = qnorm(1 - (1 - conf_level) / 2)

# ------------------------------------------------------------------------------
# Data - reuse pulse_data from the main script, otherwise import the CSV
# ------------------------------------------------------------------------------
if (!exists("pulse_data")) {
  pulse_data = read_csv("full_throw_data.csv", col_types = cols()) %>%
    filter(!is.na(throw_ID), !is.na(valgus_torque)) %>%
    mutate(thrower = factor(paste("Thrower", thrower_ID))) %>%
    select(thrower, throw_ID, sensor_placement, valgus_torque)
}

corr_data = pulse_data %>%
  select(thrower, throw_ID, sensor_placement, valgus_torque) %>%
  mutate(
    thrower = as.character(thrower),
    sensor_placement = factor(as.character(sensor_placement), levels = placement_levels),
    experienced = thrower %in% experienced_throwers
  )

# ------------------------------------------------------------------------------
# Core functions (these are also the team-facing toolkit, see end of script)
# ------------------------------------------------------------------------------

# Adds each thrower's baseline: the mean torque of their ideal-placement throws.
# This is the reference value that every misplaced throw is judged against.
add_baseline = function(data) {
  data %>%
    group_by(thrower) %>%
    mutate(baseline = mean(valgus_torque[sensor_placement == "ideal"])) %>%
    ungroup()
}

# Derives one correction parameter per misplaced placement from lab data.
# Lab data must have: thrower, sensor_placement (incl. "ideal"), valgus_torque.
# Step 1: per throw, percent deviation from that thrower's own ideal baseline.
# Step 2: average those per-throw deviations for each placement (reps first, average after).
# Step 3: convert to a multiplicative factor k = 1 / (1 + dbar/100).
# by_player = TRUE returns one parameter per player and placement (player-specific
# parameters) instead of one per placement pooled across players.
derive_correction_params = function(lab_data, by_player = FALSE) {
  group_vars = if (by_player) c("thrower", "sensor_placement") else "sensor_placement"
  lab_data %>%
    add_baseline() %>%
    filter(sensor_placement != "ideal") %>%
    mutate(pct_dev = (valgus_torque - baseline) / baseline * 100) %>%
    group_by(across(all_of(group_vars))) %>%
    summarize(
      n_throwers = n_distinct(thrower),
      n_throws   = n(),
      dbar_pct   = mean(pct_dev),
      se_pct     = sd(pct_dev) / sqrt(n_throws),
      .groups = "drop"
    ) %>%
    mutate(
      dbar_lower = dbar_pct - z_crit * se_pct,
      dbar_upper = dbar_pct + z_crit * se_pct,
      k          = 1 / (1 + dbar_pct / 100),
      # k decreases as dbar increases, so the CI bounds swap
      k_lower    = 1 / (1 + dbar_upper / 100),
      k_upper    = 1 / (1 + dbar_lower / 100)
    )
}

# Applies correction parameters to torque readings taken at a known placement.
# Ideal-placement throws are left unchanged (k = 1). Placements with no
# parameter are returned as NA and flagged, rather than silently passed through.
# Player-specific parameters (with a thrower column) are matched by player too.
apply_correction = function(field_data, params) {
  join_vars = intersect(c("thrower", "sensor_placement"), names(params))
  out = field_data %>%
    left_join(params %>% select(all_of(join_vars), k), by = join_vars) %>%
    mutate(
      k = if_else(sensor_placement == "ideal", 1, k),
      corrected_torque = valgus_torque * k
    )
  n_missing = sum(is.na(out$k))
  if (n_missing > 0) warning(n_missing, " throws have a placement with no correction parameter.")
  out
}

# Per-throw error of a torque column against the thrower's ideal baseline.
# Only misplaced throws are scored: the question is how well a misplaced
# reading recovers what the sensor would have read at the ideal placement.
throw_errors = function(data, torque_col = "corrected_torque") {
  data %>%
    filter(sensor_placement != "ideal") %>%
    mutate(
      pct_err     = (.data[[torque_col]] - baseline) / baseline * 100,
      abs_pct_err = abs(pct_err)
    )
}

# Summarizes per-throw errors: mean absolute percent error (MAPE) with SE and
# CI, plus mean signed error (bias).
summarize_errors = function(err) {
  err %>%
    summarize(
      n_throws = n(),
      mape     = mean(abs_pct_err),
      mape_se  = sd(abs_pct_err) / sqrt(n_throws),
      mape_lo  = mape - z_crit * mape_se,
      mape_hi  = mape + z_crit * mape_se,
      bias     = mean(pct_err),
      .groups = "drop"
    )
}

# ------------------------------------------------------------------------------
# Baseline for every thrower (used only to score error, never as a parameter
# for the thrower being corrected in the blind methods)
# ------------------------------------------------------------------------------
corr_data = add_baseline(corr_data)

# ------------------------------------------------------------------------------
# Method 0 - Uncorrected (the misplacement error already reported in Tables 3-4,
# recomputed on raw throws)
# ------------------------------------------------------------------------------
res_uncorrected = corr_data %>% mutate(corrected_torque = valgus_torque)

# ------------------------------------------------------------------------------
# Method 1 - Experienced-thrower parameters, applied to all throwers
# ------------------------------------------------------------------------------
params_exp = derive_correction_params(corr_data %>% filter(experienced))
res_m1 = apply_correction(corr_data, params_exp)

# ------------------------------------------------------------------------------
# Method 2 - All-thrower parameters, applied to all throwers
# ------------------------------------------------------------------------------
params_all = derive_correction_params(corr_data)
res_m2 = apply_correction(corr_data, params_all)

# ------------------------------------------------------------------------------
# Methods 3 & 4 - Leave-one-thrower-out (blind) folds
# For each held-out thrower, parameters are derived without any of that
# thrower's throws, then applied to that thrower only.
# ------------------------------------------------------------------------------
loto_correct = function(data, training_filter) {
  throwers = sort(unique(data$thrower))
  folds = map(throwers, function(t) {
    train  = data %>% filter(thrower != t) %>% filter({{ training_filter }})
    params = derive_correction_params(train) %>% mutate(held_out = t)
    test   = apply_correction(data %>% filter(thrower == t), params)
    list(params = params, test = test)
  })
  list(
    params = map_dfr(folds, "params"),
    data   = map_dfr(folds, "test")
  )
}

loto_all = loto_correct(corr_data, TRUE)          # Method 3
loto_exp = loto_correct(corr_data, experienced)   # Method 4
res_m3 = loto_all$data
res_m4 = loto_exp$data

# ------------------------------------------------------------------------------
# Methods 5-7 - Pitch-blind (split-half within each player)
# Mirrors field use: parameters have seen the player in the lab, but never the
# pitch being corrected. Within each thrower x placement block, throws are split
# by alternating order (odd/even), which spreads any within-block fatigue evenly
# across halves. Parameters from one half correct the other half, then the halves
# swap, so all throws are scored and results stay paired with Methods 0-4.
# The scoring baseline remains each thrower's full ideal-placement mean.
# ------------------------------------------------------------------------------
corr_data = corr_data %>%
  group_by(thrower, sensor_placement) %>%
  arrange(throw_ID, .by_group = TRUE) %>%
  mutate(half = if_else(row_number() %% 2 == 1, "odd", "even")) %>%
  ungroup()

pitch_blind_correct = function(data, training_filter, by_player = FALSE) {
  map_dfr(c("odd", "even"), function(h) {
    train  = data %>% filter(half != h) %>% filter({{ training_filter }})
    params = derive_correction_params(train, by_player = by_player)
    apply_correction(data %>% filter(half == h), params)
  })
}

res_m5 = pitch_blind_correct(corr_data, TRUE)                     # all-thrower
res_m6 = pitch_blind_correct(corr_data, experienced)              # experienced
res_m7 = pitch_blind_correct(corr_data, TRUE, by_player = TRUE)   # player-specific

# Player-specific parameters on all lab throws (what a team would deploy)
params_player = derive_correction_params(corr_data, by_player = TRUE) %>%
  mutate(placement = placement_labels[as.character(sensor_placement)], k = round(k, 2)) %>%
  select(thrower, placement, k) %>%
  pivot_wider(names_from = placement, values_from = k)
cat("\n--- Player-Specific Correction Parameters (all lab throws) ---\n")
print(params_player, width = Inf)

# ------------------------------------------------------------------------------
# Correction parameter tables
# ------------------------------------------------------------------------------
format_params = function(params, source) {
  params %>%
    mutate(
      source = source,
      placement = placement_labels[as.character(sensor_placement)],
      dev_label = sprintf("%.1f%% [%.1f%%, %.1f%%]", dbar_pct, dbar_lower, dbar_upper),
      k_label   = sprintf("%.2f [%.2f, %.2f]", k, k_lower, k_upper)
    ) %>%
    select(source, placement, n_throwers, n_throws, dev_label, k_label, k)
}

param_table = bind_rows(
  format_params(params_exp, "Experienced throwers (Method 1)"),
  format_params(params_all, "All throwers (Method 2)")
)
cat("\n--- Correction Parameters: corrected torque = k x measured torque ---\n")
print(param_table %>% select(-k), n = Inf, width = Inf)

# Stability of the parameters across leave-one-out folds: how much k moves
# when a single thrower is removed from the training set.
fold_stability = bind_rows(
  loto_all$params %>% mutate(source = "LOTO, all throwers (Method 3)"),
  loto_exp$params %>% mutate(source = "LOTO, experienced (Method 4)")
) %>%
  group_by(source, sensor_placement) %>%
  summarize(k_min = min(k), k_max = max(k), k_mean = mean(k), .groups = "drop") %>%
  mutate(placement = placement_labels[as.character(sensor_placement)]) %>%
  select(source, placement, k_mean, k_min, k_max) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
cat("\n--- Correction Parameter Range Across Leave-One-Thrower-Out Folds ---\n")
print(fold_stability, n = Inf, width = Inf)

# Per-fold parameters (useful appendix table)
fold_params_wide = bind_rows(
  loto_all$params %>% mutate(source = "Method 3"),
  loto_exp$params %>% mutate(source = "Method 4")
) %>%
  mutate(placement = placement_labels[as.character(sensor_placement)], k = round(k, 2)) %>%
  select(source, held_out, placement, k) %>%
  pivot_wider(names_from = placement, values_from = k)

# ------------------------------------------------------------------------------
# Error comparison table (main Results table)
# ------------------------------------------------------------------------------
methods = list(
  "0. Uncorrected"                                 = res_uncorrected,
  "1. Experienced params (player-seen)"            = res_m1,
  "2. All-thrower params (player-seen)"            = res_m2,
  "3. Leave-one-out, all (player-blind)"           = res_m3,
  "4. Leave-one-out, experienced (player-blind)"   = res_m4,
  "5. Split-half, all-thrower (pitch-blind)"       = res_m5,
  "6. Split-half, experienced (pitch-blind)"       = res_m6,
  "7. Split-half, player-specific (pitch-blind)"   = res_m7
)

all_errors = imap_dfr(methods, function(d, name) throw_errors(d) %>% mutate(method = name)) %>%
  mutate(method = factor(method, levels = names(methods)))

# Error by method, for all throwers and for experienced throwers
error_by_group = bind_rows(
  all_errors %>% group_by(method) %>% summarize_errors() %>% mutate(group = "All throwers"),
  all_errors %>% filter(experienced) %>% group_by(method) %>% summarize_errors() %>%
    mutate(group = "Experienced throwers")
)

# Paired change in absolute error vs. uncorrected (same throws, so a paired
# comparison on raw throws): negative = correction reduced error.
uncorrected_abs = all_errors %>%
  filter(method == "0. Uncorrected") %>%
  select(thrower, throw_ID, sensor_placement, abs_err_0 = abs_pct_err)

paired_change = function(err) {
  err %>%
    left_join(uncorrected_abs, by = c("thrower", "throw_ID", "sensor_placement")) %>%
    mutate(diff = abs_pct_err - abs_err_0) %>%
    summarize(
      change    = mean(diff),
      change_se = sd(diff) / sqrt(n()),
      change_lo = change - z_crit * change_se,
      change_hi = change + z_crit * change_se,
      .groups = "drop"
    )
}

change_by_group = bind_rows(
  all_errors %>% group_by(method) %>% paired_change() %>% mutate(group = "All throwers"),
  all_errors %>% filter(experienced) %>% group_by(method) %>% paired_change() %>%
    mutate(group = "Experienced throwers")
)

error_table_long = error_by_group %>%
  left_join(change_by_group, by = c("method", "group")) %>%
  group_by(group) %>%
  mutate(pct_reduction = (1 - mape / mape[method == "0. Uncorrected"]) * 100) %>%
  ungroup()

# Reference row: rep-to-rep noise of ideal-placement throws around their own mean.
# No correction can be expected to beat this floor.
noise_floor = corr_data %>%
  filter(sensor_placement == "ideal") %>%
  mutate(abs_pct_err = abs((valgus_torque - baseline) / baseline * 100))
noise_all = mean(noise_floor$abs_pct_err)
noise_exp = mean(noise_floor$abs_pct_err[noise_floor$experienced])

fmt_mape = function(m, lo, hi) sprintf("%.1f%% [%.1f, %.1f]", m, lo, hi)
fmt_chg  = function(red, c, lo, hi) {
  if_else(is.na(red) | abs(red) < 1e-9, "-",
          sprintf("%.0f%% (%+.1f pts [%+.1f, %+.1f])", red, c, lo, hi))
}

error_table = error_table_long %>%
  mutate(
    mape_label   = fmt_mape(mape, mape_lo, mape_hi),
    change_label = fmt_chg(pct_reduction, change, change_lo, change_hi),
    bias_label   = sprintf("%+.1f%%", bias)
  ) %>%
  select(method, group, mape_label, change_label, bias_label) %>%
  pivot_wider(
    names_from = group,
    values_from = c(mape_label, change_label, bias_label),
    names_glue = "{group} | {.value}"
  ) %>%
  select(
    method,
    `All throwers | mape_label`, `All throwers | change_label`,
    `Experienced throwers | mape_label`, `Experienced throwers | change_label`,
    `All throwers | bias_label`, `Experienced throwers | bias_label`
  ) %>%
  rename(
    Method = method,
    `Total MAPE [95% CI]`                     = `All throwers | mape_label`,
    `Total: reduction (change in abs. error)` = `All throwers | change_label`,
    `Experienced MAPE [95% CI]`               = `Experienced throwers | mape_label`,
    `Experienced: reduction (change)`         = `Experienced throwers | change_label`,
    `Total bias`                              = `All throwers | bias_label`,
    `Experienced bias`                        = `Experienced throwers | bias_label`
  ) %>%
  mutate(Method = as.character(Method)) %>%
  bind_rows(tibble(
    Method = "Reference: ideal-placement throws vs. own baseline (noise floor)",
    `Total MAPE [95% CI]` = sprintf("%.1f%%", noise_all),
    `Experienced MAPE [95% CI]` = sprintf("%.1f%%", noise_exp)
  ))

cat("\n--- Error vs. Ideal Baseline by Correction Method (raw throws, misplaced only) ---\n")
cat("MAPE = mean absolute percent error of each throw vs. its thrower's ideal baseline.\n")
cat("Reduction = % reduction in MAPE vs. uncorrected; change = paired mean change in\n")
cat("absolute error (percentage points) on the same throws. Bias = mean signed error.\n\n")
print(error_table, n = Inf, width = Inf)

# ------------------------------------------------------------------------------
# Error by placement (supplementary table) - shows which placements the
# correction can and cannot fix
# ------------------------------------------------------------------------------
error_by_placement = bind_rows(
  all_errors %>% group_by(method, sensor_placement) %>% summarize_errors() %>%
    mutate(group = "Total"),
  all_errors %>% filter(experienced) %>% group_by(method, sensor_placement) %>%
    summarize_errors() %>% mutate(group = "Experienced"),
  all_errors %>% filter(!experienced) %>% group_by(method, sensor_placement) %>%
    summarize_errors() %>% mutate(group = "Non-experienced")
) %>%
  mutate(placement = placement_labels[as.character(sensor_placement)]) %>%
  select(group, method, placement, mape) %>%
  mutate(mape = round(mape, 1)) %>%
  pivot_wider(names_from = placement, values_from = mape) %>%
  arrange(factor(group, levels = c("Total", "Experienced", "Non-experienced")), method)

cat("\n--- MAPE (%) by Placement and Correction Method ---\n")
print(error_by_placement, n = Inf, width = Inf)

# ------------------------------------------------------------------------------
# Figure: MAPE by correction method, all vs. experienced throwers
# ------------------------------------------------------------------------------
plot_data = error_table_long %>%
  mutate(method = factor(method, levels = rev(names(methods))))

plot_correction_error = ggplot(plot_data, aes(y = method, x = mape, color = group)) +
  geom_vline(xintercept = noise_all, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(xmin = mape_lo, xmax = mape_hi),
                width = 0.2, linewidth = 0.6, orientation = "y",
                position = position_dodge(width = 0.5)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c("All throwers" = "#257de0",
                                "Experienced throwers" = "#f47230")) +
  labs(
    title = "Torque Error vs. Ideal Baseline by Correction Method",
    subtitle = "Misplaced throws only; per-throw error, averaged after",
    x = "Mean absolute percent error (%), 95% CI",
    y = NULL, color = NULL,
    caption = "Dashed line: rep-to-rep noise of ideal-placement throws (all throwers)"
  ) +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5),
        panel.grid.major.y = element_blank())

print(plot_correction_error)
ggsave("figure_correction_error.png", plot = plot_correction_error,
       width = 11, height = 6, dpi = 300, bg = "white")



# ==============================================================================
# TEAM TOOLKIT (Recommendations): run on your own players
# ==============================================================================
# Step 1 - Lab calibration session. For each player, record 10+ throws at the
#   ideal placement, then 10+ throws at each misplacement you want to be able to
#   correct (the ones coaches most often find during post-workout checks).
#   Randomize the order of the misplaced blocks. Save one row per throw with
#   columns: thrower, sensor_placement, valgus_torque.
#
# Step 2 - Derive parameters (and check them blind before trusting them):
#   lab = read_csv("team_lab_calibration.csv")
#   lab = add_baseline(lab) %>% group_by(thrower, sensor_placement) %>%
#     mutate(half = if_else(row_number() %% 2 == 1, "odd", "even")) %>% ungroup()
#   team_params = derive_correction_params(lab, by_player = TRUE)  # player-specific
#   # (a) Pitch-blind check, the intended use: does it fix new pitches?
#   throw_errors(pitch_blind_correct(lab, TRUE, by_player = TRUE)) %>% summarize_errors()
#   # (b) Player-blind check: is each placement's error consistent across players?
#   throw_errors(loto_correct(lab, TRUE)$data) %>% summarize_errors()
#   # Uncorrected, for comparison:
#   throw_errors(lab %>% mutate(corrected_torque = valgus_torque)) %>% summarize_errors()
#   Only use a placement's parameter if it lowers error in the checks
#   (group by sensor_placement before summarize_errors() to see each placement).
#   For players without their own calibration yet, use group parameters:
#   derive_correction_params(lab) (pooled across similar players).
#
# Step 3 - After a practice/game, when a coach logs that a sensor was found at
#   a known misplacement, tag those throws with that placement and correct them:
#   field = read_csv("practice_session.csv")    # thrower, sensor_placement, valgus_torque
#   field_corrected = apply_correction(field, team_params)
#
# Note: parameters exist to fix field data (practice/game), not to improve the
# lab data they were derived from. In the lab, the ideal-placement reading is
# already available and is the value to use.
# ==============================================================================

