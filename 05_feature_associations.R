# Feature associations with observed and predicted cognition; Figure 4.

# PACKAGES

library(tidyverse)
library(lme4)
library(lmerTest)

if (!requireNamespace("svglite", quietly = TRUE)) {
  stop(
    "Package 'svglite' is required. ",
    "Install it with install.packages('svglite').",
    call. = FALSE
  )
}

# PATHS

results_dir <- Sys.getenv(
  "PSYSOC_RESULTS_DIR",
  unset = "results/cognitive_prediction"
)

common_sample_file <- file.path(
  results_dir,
  "common_analysis_sample.csv"
)

prediction_file <- file.path(
  results_dir,
  "all_outer_test_predictions.csv"
)

output_dir <- "results/LMM/figures"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# FONT SETTINGS

# Use monospaced fallback because its metrics are closer to Cascadia Code.
PLOT_FONT <- "mono"

SVG_FONT <- "Cascadia Code"

# SVG FONT POST-PROCESSING

set_svg_font <- function(
    svg_file,
    target_font = SVG_FONT
) {
  
  svg_text <- readLines(
    svg_file,
    warn = FALSE,
    encoding = "UTF-8"
  )
  
  svg_text <- gsub(
    pattern = 'font-family:[[:space:]]*"[^"]+";',
    replacement = paste0(
      'font-family: "',
      target_font,
      '", monospace;'
    ),
    x = svg_text,
    perl = TRUE
  )
  
  svg_text <- gsub(
    pattern = "font-family:[[:space:]]*[^;]+;",
    replacement = paste0(
      'font-family: "',
      target_font,
      '", monospace;'
    ),
    x = svg_text,
    perl = TRUE
  )
  
  writeLines(
    svg_text,
    con = svg_file,
    useBytes = TRUE
  )
}

# SVG SAVE HELPER

save_svg <- function(
    plot,
    filename,
    width,
    height
) {
  
  svg_file <- file.path(
    output_dir,
    filename
  )
  
  svglite::svglite(
    file = svg_file,
    width = width,
    height = height,
    bg = "white",
    
    # Do not squeeze Cascadia Code into fallback-font dimensions.
    fix_text_size = FALSE
  )
  
  print(plot)
  
  dev.off()
  
  set_svg_font(
    svg_file
  )
  
  invisible(
    svg_file
  )
}

# FEATURE DEFINITIONS

feature_info <- tribble(
  
  ~predictor,
  ~predictor_label,
  ~domain,
  
  "MPEDBusyness7_39",
  "Perceived busyness",
  "Cognitive engagement",
  
  "NFCTot42",
  "Need for cognition",
  "Cognitive engagement",
  
  "SWQPersonGrow51",
  "Personal growth",
  "Psychological well-being",
  
  "ActivNovelInfoProc40",
  "Novel information processing",
  "Cognitive engagement",
  
  "ActivTravel40",
  "Travel activities",
  "Cognitive engagement",
  
  "ActivSelfMain40",
  "Self-maintenance activities",
  "Cognitive engagement",
  
  "LCATot41",
  "Lifetime cognitive activity",
  "Cognitive engagement",
  
  "ActivPhysical40",
  "Physical activities",
  "Cognitive engagement",
  
  "MPEDForgetful39",
  "Perceived forgetfulness",
  "Cognitive engagement",
  
  "SWQPurposeLife51",
  "Purpose in life",
  "Psychological well-being",
  
  "SWQRelWOther51",
  "Positive relations with others",
  "Psychological well-being",
  
  "ActivInteg40",
  "Integrative information activities",
  "Cognitive engagement",
  
  "SatisfacLifeTot45",
  "Life satisfaction",
  "Psychological well-being",
  
  "ActivSocial40",
  "Social activities",
  "Cognitive engagement",
  
  "ActivPassInfoProc40",
  "Passive information processing",
  "Cognitive engagement",
  
  "SWQSelfAccept51",
  "Self-acceptance",
  "Psychological well-being",
  
  "SWQEnvirMast51",
  "Environmental mastery",
  "Psychological well-being",
  
  "SWQAuto51",
  "Autonomy",
  "Psychological well-being",
  
  "SCCTot44",
  "Self-concept clarity",
  "Psychological well-being",
  
  "MPEDRoutines39",
  "Daily routines",
  "Cognitive engagement"
)

predictor_names <- feature_info$predictor

# READ DATA

common_sample <- readr::read_csv(
  common_sample_file,
  show_col_types = FALSE
)

all_predictions <- readr::read_csv(
  prediction_file,
  show_col_types = FALSE
)

missing_sample_columns <- setdiff(
  c(
    "Subject",
    predictor_names
  ),
  names(common_sample)
)

if (length(missing_sample_columns) > 0L) {
  
  stop(
    "common_analysis_sample.csv is missing: ",
    paste(
      missing_sample_columns,
      collapse = ", "
    ),
    call. = FALSE
  )
}

required_prediction_columns <- c(
  "Subject",
  "participant_id",
  "fold",
  "predictor_set",
  "algorithm",
  "g_observed",
  "g_predicted"
)

missing_prediction_columns <- setdiff(
  required_prediction_columns,
  names(all_predictions)
)

if (length(missing_prediction_columns) > 0L) {
  
  stop(
    "all_outer_test_predictions.csv is missing: ",
    paste(
      missing_prediction_columns,
      collapse = ", "
    ),
    call. = FALSE
  )
}

# SELECT COMBINED RF PREDICTIONS

selected_predictions <- all_predictions %>%
  
  filter(
    predictor_set == "combined",
    algorithm == "RF"
  ) %>%
  
  transmute(
    Subject,
    participant_id,
    fold,
    g_obs_test = g_observed,
    g_pred_test = g_predicted
  )

if (nrow(selected_predictions) == 0L) {
  
  stop(
    "No combined RF predictions were found.",
    call. = FALSE
  )
}

if (anyDuplicated(selected_predictions$Subject)) {
  
  stop(
    "Combined RF predictions contain duplicate Subject values.",
    call. = FALSE
  )
}

raw <- selected_predictions %>%
  
  left_join(
    
    common_sample %>%
      select(
        Subject,
        all_of(predictor_names)
      ),
    
    by = "Subject"
  )

cols_to_z <- c(
  "g_obs_test",
  "g_pred_test",
  predictor_names
)

raw <- raw %>%
  
  mutate(
    across(
      all_of(cols_to_z),
      as.numeric
    )
  )

if (anyNA(raw[, cols_to_z])) {
  
  stop(
    paste0(
      "At least one prediction could not be matched to its feature values, ",
      "or an analysis value is missing."
    ),
    call. = FALSE
  )
}

message(
  "Full feature-association sample: ",
  nrow(raw),
  " observations from ",
  n_distinct(raw$participant_id),
  " participants."
)

# STANDARDISE VARIABLES

dat_z <- raw %>%
  
  mutate(
    
    across(
      
      all_of(cols_to_z),
      
      ~ as.numeric(
        scale(.x)
      ),
      
      .names = "{.col}_z"
    )
  )

predictors_z <- paste0(
  predictor_names,
  "_z"
)

# REPEATED-MEASURES DECOMPOSITION SAMPLE

dat_decomp <- raw %>%
  
  group_by(
    participant_id
  ) %>%
  
  mutate(
    n_waves = n()
  ) %>%
  
  filter(
    n_waves >= 2L
  ) %>%
  
  ungroup() %>%
  
  mutate(
    
    across(
      
      all_of(cols_to_z),
      
      ~ as.numeric(
        scale(.x)
      ),
      
      .names = "{.col}_z"
    )
  ) %>%
  
  group_by(
    participant_id
  ) %>%
  
  mutate(
    
    across(
      
      all_of(predictors_z),
      
      list(
        
        mean =
          ~ mean(
            .x,
            na.rm = TRUE
          ),
        
        dev =
          ~ .x -
          mean(
            .x,
            na.rm = TRUE
          )
      ),
      
      .names = "{.col}_{.fn}"
    )
  ) %>%
  
  ungroup()

message(
  "Decomposition sample: ",
  nrow(dat_decomp),
  " observations from ",
  n_distinct(dat_decomp$participant_id),
  " participants with >=2 waves."
)

# SANITY CHECK

deviation_columns <- paste0(
  predictors_z,
  "_dev"
)

deviation_sums <- dat_decomp %>%
  
  group_by(
    participant_id
  ) %>%
  
  summarise(
    across(
      all_of(deviation_columns),
      sum
    ),
    .groups = "drop"
  )

if (
  any(
    abs(
      as.matrix(
        deviation_sums[-1]
      )
    ) > 1e-10
  )
) {
  
  stop(
    "At least one feature deviation does not sum to zero within participant.",
    call. = FALSE
  )
}

# SINGLE-FEATURE MODEL

fit_one <- function(
    pred,
    outcome,
    data,
    ci_method = "profile",
    level = 0.95
) {
  
  fml <- stats::as.formula(
    paste0(
      outcome,
      " ~ ",
      pred,
      " + (1 | participant_id)"
    )
  )

  model <- lmerTest::lmer(
    fml,
    data = data,
    REML = FALSE
  )

  coefficients <- coef(
    summary(model)
  )

  ci_mat <- suppressMessages(
    suppressWarnings(
      confint(
        model,
        parm = pred,
        level = level,
        method = ci_method
      )
    )
  )

  tibble(
    
    predictor =
      stringr::str_remove(
        pred,
        "_z$"
      ),
    
    estimate =
      unname(
        coefficients[
          pred,
          "Estimate"
        ]
      ),
    
    std_error =
      unname(
        coefficients[
          pred,
          "Std. Error"
        ]
      ),
    
    p_value =
      unname(
        coefficients[
          pred,
          "Pr(>|t|)"
        ]
      ),
    
    ci_low_95 =
      unname(
        ci_mat[
          1,
          "2.5 %"
        ]
      ),
    
    ci_high_95 =
      unname(
        ci_mat[
          1,
          "97.5 %"
        ]
      )
  )
}

# FEATURE -> OBSERVED COGNITION

results_observed <- purrr::map_dfr(
  
  predictors_z,
  
  ~ fit_one(
    pred = .x,
    outcome = "g_obs_test_z",
    data = dat_z
  )
) %>%
  
  mutate(
    
    p_fdr =
      p.adjust(
        p_value,
        method = "BH"
      ),
    
    significant_fdr =
      p_fdr < 0.05
  )

# FEATURE -> PREDICTED COGNITION

results_predicted <- purrr::map_dfr(
  
  predictors_z,
  
  ~ fit_one(
    pred = .x,
    outcome = "g_pred_test_z",
    data = dat_z
  )
) %>%
  
  mutate(
    
    p_fdr =
      p.adjust(
        p_value,
        method = "BH"
      ),
    
    significant_fdr =
      p_fdr < 0.05
  )

# DECOMPOSED MODEL FUNCTION

fit_one_decomposed <- function(
    pred,
    ci_method = "profile",
    level = 0.95
) {
  
  mean_term <- paste0(
    pred,
    "_mean"
  )
  
  dev_term <- paste0(
    pred,
    "_dev"
  )

  fml <- stats::as.formula(
    paste0(
      "g_pred_test_z ~ ",
      mean_term,
      " + ",
      dev_term,
      " + (1 | participant_id)"
    )
  )

  model <- lmerTest::lmer(
    fml,
    data = dat_decomp,
    REML = FALSE
  )

  coefficients <- coef(
    summary(model)
  )

  ci_mat <- suppressMessages(
    suppressWarnings(
      confint(
        model,
        parm = c(
          mean_term,
          dev_term
        ),
        level = level,
        method = ci_method
      )
    )
  )

  bind_rows(
    
    tibble(
      
      predictor =
        stringr::str_remove(
          pred,
          "_z$"
        ),
      
      component = "mean",
      
      estimate =
        unname(
          coefficients[
            mean_term,
            "Estimate"
          ]
        ),
      
      std_error =
        unname(
          coefficients[
            mean_term,
            "Std. Error"
          ]
        ),
      
      p_value =
        unname(
          coefficients[
            mean_term,
            "Pr(>|t|)"
          ]
        ),
      
      ci_low_95 =
        unname(
          ci_mat[
            mean_term,
            "2.5 %"
          ]
        ),
      
      ci_high_95 =
        unname(
          ci_mat[
            mean_term,
            "97.5 %"
          ]
        )
    ),

    tibble(
      
      predictor =
        stringr::str_remove(
          pred,
          "_z$"
        ),
      
      component = "dev",
      
      estimate =
        unname(
          coefficients[
            dev_term,
            "Estimate"
          ]
        ),
      
      std_error =
        unname(
          coefficients[
            dev_term,
            "Std. Error"
          ]
        ),
      
      p_value =
        unname(
          coefficients[
            dev_term,
            "Pr(>|t|)"
          ]
        ),
      
      ci_low_95 =
        unname(
          ci_mat[
            dev_term,
            "2.5 %"
          ]
        ),
      
      ci_high_95 =
        unname(
          ci_mat[
            dev_term,
            "97.5 %"
          ]
        )
    )
  )
}

# FIT DECOMPOSED MODELS

results_decomposed <- purrr::map_dfr(
  predictors_z,
  fit_one_decomposed
) %>%
  
  group_by(
    component
  ) %>%
  
  mutate(
    
    p_fdr =
      p.adjust(
        p_value,
        method = "BH"
      ),
    
    significant_fdr =
      p_fdr < 0.05
  ) %>%
  
  ungroup()

results_between <- results_decomposed %>%
  filter(
    component == "mean"
  )

results_within <- results_decomposed %>%
  filter(
    component == "dev"
  )

# PRINT RESULTS

print(
  results_observed,
  n = Inf
)

print(
  results_predicted,
  n = Inf
)

print(
  results_between,
  n = Inf
)

print(
  results_within,
  n = Inf
)

# SAVE NUMERICAL RESULTS

readr::write_csv(
  results_observed,
  file.path(
    output_dir,
    "feature_associations_observed.csv"
  )
)

readr::write_csv(
  results_predicted,
  file.path(
    output_dir,
    "feature_associations_predicted.csv"
  )
)

readr::write_csv(
  results_between,
  file.path(
    output_dir,
    "feature_associations_predicted_between.csv"
  )
)

readr::write_csv(
  results_within,
  file.path(
    output_dir,
    "feature_associations_predicted_within.csv"
  )
)

# FEATURE ORDER

predictor_order <- results_predicted %>%
  arrange(
    estimate
  ) %>%
  pull(
    predictor
  )

predictor_label_order <- feature_info %>%
  slice(
    match(
      predictor_order,
      predictor
    )
  ) %>%
  pull(
    predictor_label
  )

# Four-panel data

plot_four_panel_df <- bind_rows(
  
  results_predicted %>%
    mutate(
      panel = "Predicted cognition"
    ),
  
  results_observed %>%
    mutate(
      panel = "Observed cognition"
    ),
  
  results_between %>%
    mutate(
      panel = "Between-person"
    ),
  
  results_within %>%
    mutate(
      panel = "Within-person"
    )
  
) %>%
  
  left_join(
    feature_info,
    by = "predictor"
  ) %>%
  
  mutate(
    
    predictor_label =
      factor(
        predictor_label,
        levels = predictor_label_order
      ),
    
    panel =
      factor(
        panel,
        levels = c(
          "Predicted cognition",
          "Observed cognition",
          "Between-person",
          "Within-person"
        )
      ),
    
    ci_label =
      sprintf(
        "[%0.2f, %0.2f]",
        ci_low_95,
        ci_high_95
      )
  )

# Four-panel plot

plot_four_panel <- ggplot(
  
  plot_four_panel_df,
  
  aes(
    x = predictor_label,
    y = estimate
  )
) +
  
  geom_col(
    aes(
      fill = domain,
      alpha = significant_fdr
    ),
    
    width = 0.62,
    
    colour = "black",
    linewidth = 0.25
  ) +
  
  geom_errorbar(
    aes(
      ymin = ci_low_95,
      ymax = ci_high_95,
      colour = significant_fdr
    ),
    
    width = 0.13,
    
    linewidth = 0.8
  ) +

geom_text(
  aes(
    label = ci_label,
    colour = significant_fdr
  ),
  
  y = 1.78,
  
  hjust = 1,
  
  size = 10.5
) +
  
  geom_hline(
    yintercept = 0,
    linewidth = 0.6
  ) +
  
  coord_flip(
    clip = "on"
  ) +
  
  facet_wrap(
    ~ panel,
    nrow = 1
  ) +
  
  scale_y_continuous(
    
    limits = c(
      -0.80,
      1.92
    ),
    
    breaks = c(
      -0.5,
      0,
      0.5,
      1.0
    ),
    
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  
  scale_fill_manual(
    values = c(
      "Cognitive engagement" = "#9d77c0",
      "Psychological well-being" = "#6B9C89"
    )
  ) +
  
  scale_alpha_manual(
    values = c(
      `TRUE` = 1,
      `FALSE` = 0.35
    ),
    guide = "none"
  ) +
  
  scale_colour_manual(
    values = c(
      `TRUE` = "black",
      `FALSE` = "grey55"
    ),
    guide = "none"
  ) +
  
  guides(
    fill =
      guide_legend(
        override.aes = list(
          alpha = 1
        )
      )
  ) +
  
  theme_classic(
    base_size = 42,
    base_family = PLOT_FONT
  ) +
  
  labs(
    x = NULL,
    y = "Standardised regression coefficient (beta)",
    fill = NULL
  ) +
  
  theme(
    
    legend.position = "bottom",
    
    strip.background =
      element_blank(),
    
    strip.text =
      element_text(
        size = 50,
        face = "bold",
        colour = "black",
        margin = margin(
          t = 12,
          b = 18
        )
      ),
    
    legend.text =
      element_text(
        size = 40
      ),
    
    legend.key.size =
      grid::unit(
        1.35,
        "lines"
      ),
    
    legend.spacing.x =
      grid::unit(
        1.0,
        "cm"
      ),
    
    axis.text.x =
      element_text(
        size = 38
      ),
    
    axis.text.y =
      element_text(
        size = 48,
        colour = "black"
      ),
    
    axis.title =
      element_text(
        size = 46
      ),
    
    panel.spacing =
      grid::unit(
        3.5,
        "lines"
      ),
    
    plot.margin =
      margin(
        34,
        55,
        34,
        65
      )
  )

# SAVE FOUR-PANEL SVG

save_svg(
  plot_four_panel,
  "feature_association_four_panel.svg",
  width = 48,
  height = 24
)

# SAVE FOUR-PANEL PNG

ggsave(
  filename =
    file.path(
      output_dir,
      "feature_association_four_panel.png"
    ),
  
  plot =
    plot_four_panel,
  
  width = 48,
  height = 24,
  
  units = "in",
  
  dpi = 300,
  
  bg = "white"
)

# SAVE FOUR-PANEL PDF

ggsave(
  filename =
    file.path(
      output_dir,
      "feature_association_four_panel.pdf"
    ),
  
  plot =
    plot_four_panel,
  
  width = 48,
  height = 24,
  
  units = "in",
  
  device = cairo_pdf
)

# DONE

message(
  "\nFinished.\n",
  "Output directory:\n",
  output_dir
)
