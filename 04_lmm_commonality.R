# Mixed-effects models, variance decomposition and commonality analysis.
# Input: LMM_dataset_corrected_modalities.csv.
# Run from the repository root, or set LMM_ANALYSIS_DIR to the input directory.

BASE_DIR <- Sys.getenv("LMM_ANALYSIS_DIR", unset = file.path(getwd(), "results", "LMM"))
BASE_DIR <- normalizePath(BASE_DIR, mustWork = TRUE)
INPUT_FILE <- file.path(BASE_DIR, "LMM_dataset_corrected_modalities.csv")
OUTPUT_ROOT <- file.path(BASE_DIR, "modality_analysis")
if (!file.exists(INPUT_FILE)) stop("Dataset not found: ", INPUT_FILE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(sjPlot)
  library(r2mlm)
  library(glmm.hp)
  library(purrr)
  library(xml2)
  library(rvest)
  library(writexl)
})

original_dataset <- readr::read_csv(INPUT_FILE, show_col_types = FALSE)
MODALITIES <- c(multimodal = "g_brain", sMRI = "sMRI", FC = "FC",
                task_fMRI = "task_fMRI", DWI = "DWI")
required <- c("Subject", "participant_id", "wave", "AgeCog", "g_obs",
              "lifestyle_all", "cognit_engag", "wellbeing", "Sex",
              unname(MODALITIES))
missing <- setdiff(required, names(original_dataset))
if (length(missing)) stop("Dataset missing columns: ", paste(missing, collapse = ", "))
if (anyNA(original_dataset$Subject) || anyDuplicated(original_dataset$Subject)) {
  stop("Subject must identify unique participant-wave observations.")
}
for (nm in unname(MODALITIES)) {
  if (!is.numeric(original_dataset[[nm]])) stop(nm, " must be numeric")
  if (any(is.infinite(original_dataset[[nm]]), na.rm = TRUE)) {
    stop(nm, " contains infinite predictions")
  }
}

# Sample coverage by MRI modality.
coverage <- purrr::imap_dfr(MODALITIES, function(column, modality) {
  d <- original_dataset[!is.na(original_dataset[[column]]), , drop = FALSE]
  d <- d %>% dplyr::group_by(participant_id) %>%
    dplyr::filter(dplyr::n() >= 2L) %>% dplyr::ungroup()
  tibble::tibble(modality = modality, observations = nrow(d),
                 participants = dplyr::n_distinct(d$participant_id),
                 wave1 = sum(d$wave == 1), wave2 = sum(d$wave == 2),
                 wave3 = sum(d$wave == 3))
})
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(coverage, file.path(OUTPUT_ROOT, "sample_sizes.csv"))
print(coverage)

start_wd <- getwd()
mri_only_summary_rows <- list()
for (modality in names(MODALITIES)) {
  message("MRI modality: ", modality)
  run_dir <- file.path(OUTPUT_ROOT, modality)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  setwd(run_dir)
  dataset_LMM_exper <- original_dataset
  # Select the MRI prediction for this analysis.
  dataset_LMM_exper$g_brain <- original_dataset[[MODALITIES[[modality]]]]
  required_columns <- c(
    "Subject", "participant_id", "AgeCog", "wave", "g_obs", "g_brain",
    "lifestyle_all", "cognit_engag", "wellbeing", "Sex"
  )

  missing_columns <- setdiff(required_columns, names(dataset_LMM_exper))
  if (length(missing_columns) > 0) {
    stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
  }

  if (anyDuplicated(dataset_LMM_exper$Subject)) {
    stop("Subject must uniquely identify participant-wave observations.")
  }

  essential_columns <- c(
    "participant_id", "AgeCog", "wave", "g_obs",
    "lifestyle_all", "cognit_engag", "wellbeing", "Sex"
  )

  if (any(!stats::complete.cases(dataset_LMM_exper[essential_columns]))) {
    stop("The corrected downstream dataset contains missing essential values.")
  }

  # Prepare longitudinal observations.

  prepare_LMM <- function(data) {
    data %>%
      dplyr::select(participant_id, AgeCog, wave, g_obs, g_brain, lifestyle_all, cognit_engag, wellbeing, Sex) %>%
      tidyr::drop_na(
        g_obs, lifestyle_all, cognit_engag, wellbeing, AgeCog, wave, Sex
      ) %>%
      dplyr::mutate(
        participant_id = stringr::str_remove(participant_id, "sub-") %>%
          forcats::as_factor(),
        Sex            = forcats::as_factor(Sex),
        AgeCog0        = AgeCog - min(AgeCog, na.rm = TRUE)
      ) %>%
      dplyr::group_by(participant_id) %>%
      dplyr::mutate(
        count_wave   = dplyr::n(),
        Age_mean = mean(AgeCog0, na.rm = TRUE),
        Age_dev  = AgeCog0 - Age_mean
      ) %>%
      dplyr::ungroup() %>%
      dplyr::filter(count_wave >= 2) %>%
      dplyr::mutate(
        g_obs_z  = as.double(scale(g_obs)),
        g_pred_lifestyle_all_z = as.double(scale(lifestyle_all)),
        g_pred_cognit_engag_z = as.double(scale(cognit_engag)),
        g_pred_wellbeing_z = as.double(scale(wellbeing))
      ) %>%
      dplyr::group_by(participant_id) %>%
      dplyr::mutate(
        g_obs_z_mean  = mean(g_obs_z,  na.rm = TRUE),
        g_pred_lifestyle_all_mean = mean(g_pred_lifestyle_all_z, na.rm = TRUE),
        g_pred_cognit_engag_mean = mean(g_pred_cognit_engag_z, na.rm = TRUE),
        g_pred_wellbeing_mean = mean(g_pred_wellbeing_z, na.rm = TRUE)
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        g_obs_z_dev  = g_obs_z  - g_obs_z_mean,
        g_pred_lifestyle_all_dev = g_pred_lifestyle_all_z - g_pred_lifestyle_all_mean,
        g_pred_cognit_engag_dev = g_pred_cognit_engag_z - g_pred_cognit_engag_mean,
        g_pred_wellbeing_dev = g_pred_wellbeing_z - g_pred_wellbeing_mean
      )
  }

  prepared <- prepare_LMM(dataset_LMM_exper)

  # Model specifications

  lifestyle_all = lmer(g_obs_z ~ g_pred_lifestyle_all_z + (1 | participant_id), data = prepared, REML = FALSE)
  summary(lifestyle_all)

  cognit_engag_mod     = lmer(g_obs_z ~ g_pred_cognit_engag_z + (1 | participant_id), data = prepared, REML = FALSE)
  summary(cognit_engag_mod)

  wellbeing_mod = lmer(g_obs_z ~ g_pred_wellbeing_z + (1 | participant_id), data = prepared, REML = FALSE)
  summary(wellbeing_mod)

  # Between-person and within-person decomposition
  lifestyle_all_dec = lmer(g_obs_z ~ g_pred_lifestyle_all_mean + g_pred_lifestyle_all_dev + (1 | participant_id), data = prepared, REML = FALSE)
  summary(lifestyle_all_dec)

  cognit_engag_dec     = lmer(g_obs_z ~ g_pred_cognit_engag_mean + g_pred_cognit_engag_dev + (1 | participant_id), data = prepared, REML = FALSE)
  summary(cognit_engag_dec)

  wellbeing_dec = lmer(g_obs_z ~ g_pred_wellbeing_mean + g_pred_wellbeing_dev + (1 | participant_id), data = prepared, REML = FALSE)
  summary(wellbeing_dec)

  # Model summary tables
  tab_1 <- sjPlot::tab_model(
    lifestyle_all,
    cognit_engag_mod,
    wellbeing_mod,
    p.style     = "numeric",
    show.ci     = FALSE,
    show.se     = TRUE,
    show.df     = TRUE,
    show.re.var = TRUE,
    show.aic    = TRUE,
    show.dev    = TRUE,
    dv.labels   = c("Lifestyle combined", "Cognitive engagement", "Wellbeing"),
    file        = NULL,
    use.viewer  = FALSE
  )

  dir.create("tables", showWarnings = FALSE, recursive = TRUE)

  if (!("page.complete" %in% names(tab_1))) {
    stop("tab_model output does not contain 'page.complete'. Check sjPlot version / object structure.")
  }
  writeLines(tab_1$page.complete, file.path("tables", "LMM_prediction.html"), useBytes = TRUE)

  table_df <- read_html(file.path("tables", "LMM_prediction.html")) |>
    html_element("table") |>
    html_table(fill = TRUE)

  write.csv(table_df, file.path("tables", "LMM_prediction.csv"), row.names = FALSE, fileEncoding = "UTF-8")

  write_xlsx(table_df, file.path("tables", "LMM_prediction.xlsx"))

  tab_2 <- sjPlot::tab_model(
    lifestyle_all_dec,
    cognit_engag_dec,
    wellbeing_dec,
    p.style     = "numeric",
    show.ci     = FALSE,
    show.se     = TRUE,
    show.df     = TRUE,
    show.re.var = TRUE,
    show.aic    = TRUE,
    show.dev    = TRUE,
    dv.labels   = c("Lifestyle combined", "Cognitive engagement", "Wellbeing"),
    file        = NULL,
    use.viewer  = FALSE
  )

  dir.create("tables", showWarnings = FALSE, recursive = TRUE)

  if (!("page.complete" %in% names(tab_2))) {
    stop("tab_model output does not contain 'page.complete'. Check sjPlot version / object structure.")
  }
  writeLines(tab_2$page.complete, file.path("tables", "LMM_prediction_decomp.html"), useBytes = TRUE)

  table_df <- read_html(file.path("tables", "LMM_prediction_decomp.html")) |>
    html_element("table") |>
    html_table(fill = TRUE)

  write.csv(table_df, file.path("tables", "LMM_prediction_decomp.csv"), row.names = FALSE, fileEncoding = "UTF-8")

  write_xlsx(table_df, file.path("tables", "LMM_prediction_decomp.xlsx"))

  # Variance decomposition

  dir.create("stats", showWarnings = FALSE)

  safe_r2 <- purrr::safely(function(mod) {
    df <- model.frame(mod)                       # recover the data
    refit <- lme4::lmer(formula(mod),
                        data  = df,
                        REML  = FALSE,
                        control = lme4::lmerControl(calc.derivs = FALSE))
    r2mlm::r2mlm(refit)
  })

  models_3 <- list(
    lifestyle_all_dec    = lifestyle_all_dec,
    cognit_engag_dec = cognit_engag_dec,
    wellbeing_dec    = wellbeing_dec
  )

  variance_decomp <- imap(models_3, function(mod, model_name) {
    safe_r2(mod)$result
  })

  str(variance_decomp, max.level = 1)
  length(variance_decomp)

  # Summarise variance decomposition
  r2_long <- imap_dfr(variance_decomp, function(res, model_name) {
    mat <- res$R2s
    if (is.null(mat)) return(NULL)

    # Convert from noquote-matrix to a clean numeric matrix
    mat <- matrix(as.numeric(mat), nrow = nrow(mat),
                  dimnames = dimnames(mat))

    # Coerce to data frame with safe column names
    df <- as.data.frame(mat)
    names(df) <- c("total", "within", "between")[seq_len(ncol(df))]

    df %>%
      rownames_to_column("component") %>%
      pivot_longer(
        cols = c("total", "within", "between"),
        names_to = "level",
        values_to = "value"
      ) %>%
      mutate(model = model_name, .before = 1)
  })
  readr::write_csv(r2_long, "stats/R2_decomposition_long.csv")

  r2_total_wide <- r2_long %>%
    filter(level == "total") %>%
    select(-level) %>%
    pivot_wider(names_from = component,
                values_from = value)
  readr::write_csv(r2_total_wide, "stats/R2_decomposition_total.csv")

  # Pull summary table for within and between decomposition
  summary_decomp <- imap_dfr(variance_decomp, function(res, model_name) {
    mat <- res$Decompositions
    if (is.null(mat)) return(NULL)

    # coerce to a numeric matrix (preserving row- and colnames)
    num_mat <- matrix(
      as.numeric(mat),
      nrow = nrow(mat),
      ncol = ncol(mat),
      dimnames = dimnames(mat)
    )

    # only proceed if we have both within and between
    if (!all(c("within", "between") %in% colnames(num_mat))) {
      return(NULL)
    }

    as_tibble(num_mat, rownames = "component") %>%
      select(component, within, between) %>%
      mutate(model = model_name) %>%
      select(model, everything())
  })

  print(summary_decomp)
  readr::write_csv(summary_decomp, "stats/R2_r_int_decompositions.csv")

  # within-only wide
  within_wide <- summary_decomp %>%
    select(model, component, within) %>%
    pivot_wider(
      names_from  = component,
      values_from = within
    )
  readr::write_csv(within_wide, "stats/within_decomp_wide.csv")

  # between-only wide
  between_wide <- summary_decomp %>%
    dplyr::select(model, component, between) %>%
    tidyr::pivot_wider(
      names_from  = component,
      values_from = between
    )
  readr::write_csv(between_wide, "stats/between_decomp_wide.csv")

  # Commonality between MRI and cognitive engagement/well-being

  dat_brain <- prepared %>%
    tidyr::drop_na(g_brain) %>%
    dplyr::group_by(participant_id) %>%
    dplyr::filter(dplyr::n() >= 2) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      g_brain_z = as.double(scale(g_brain))
    ) %>%
    dplyr::group_by(participant_id) %>%
    dplyr::mutate(
      # Recalculate participant means and deviations on matched MRI observations.
      g_pred_lifestyle_all_mean = mean(g_pred_lifestyle_all_z),
      g_pred_cognit_engag_mean  = mean(g_pred_cognit_engag_z),
      g_pred_wellbeing_mean     = mean(g_pred_wellbeing_z),
      g_brain_mean              = mean(g_brain_z),
      Age_mean                  = mean(AgeCog0),
      g_pred_lifestyle_all_dev  =
        g_pred_lifestyle_all_z - g_pred_lifestyle_all_mean,
      g_pred_cognit_engag_dev   =
        g_pred_cognit_engag_z - g_pred_cognit_engag_mean,
      g_pred_wellbeing_dev      =
        g_pred_wellbeing_z - g_pred_wellbeing_mean,
      g_brain_dev               = g_brain_z - g_brain_mean,
      Age_dev                   = AgeCog0 - Age_mean
    ) %>%
    dplyr::ungroup()

  deviation_sums <- dat_brain %>%
    dplyr::group_by(participant_id) %>%
    dplyr::summarise(
      dplyr::across(
        c(
          g_pred_lifestyle_all_dev,
          g_pred_cognit_engag_dev,
          g_pred_wellbeing_dev,
          g_brain_dev,
          Age_dev
        ),
        sum
      ),
      .groups = "drop"
    )

  if (any(abs(as.matrix(deviation_sums[-1])) > 1e-10)) {
    stop("At least one MRI-model deviation does not sum to zero within person.")
  }

  # MRI-only decomposed model
  # Same matched observations, outcome scaling, MRI scaling, and participant
  # random intercept as the joint analyses below. This model measures MRI-only
  # associations; it is not the outer-fold cross-validated predictive R2.
  brain_only_dec <- lmer(
    g_obs_z ~ g_brain_mean + g_brain_dev + (1 | participant_id),
    data = dat_brain, REML = FALSE
  )

  tab_brain_only <- sjPlot::tab_model(
    brain_only_dec,
    p.style = "numeric",
    show.ci = FALSE,
    show.se = TRUE,
    show.df = TRUE,
    show.re.var = TRUE,
    show.aic = TRUE,
    show.dev = TRUE,
    dv.labels = "MRI-only (decomposed)",
    file = NULL,
    use.viewer = FALSE
  )
  if (!("page.complete" %in% names(tab_brain_only))) {
    stop("MRI-only tab_model output does not contain 'page.complete'.")
  }
  brain_only_html <- file.path("tables", "LMM_MRI_only_decomp.html")
  writeLines(tab_brain_only$page.complete, brain_only_html, useBytes = TRUE)
  brain_only_table <- rvest::read_html(brain_only_html) |>
    rvest::html_element("table") |>
    rvest::html_table(fill = TRUE)
  utils::write.csv(
    brain_only_table, file.path("tables", "LMM_MRI_only_decomp.csv"),
    row.names = FALSE, fileEncoding = "UTF-8"
  )
  writexl::write_xlsx(
    brain_only_table, file.path("tables", "LMM_MRI_only_decomp.xlsx")
  )

  brain_only_r2_result <- safe_r2(brain_only_dec)
  if (!is.null(brain_only_r2_result$error)) {
    stop("r2mlm failed for MRI-only model: ",
         conditionMessage(brain_only_r2_result$error))
  }
  if (is.null(brain_only_r2_result$result)) {
    stop("r2mlm returned no result for MRI-only model: ", modality)
  }
  brain_only_r2 <- brain_only_r2_result$result
  dir.create("stats_brain_only", showWarnings = FALSE, recursive = TRUE)

  # The 'f' total is marginal R2 (fixed effects), matching the r2mlm-based
  # marginal R2 reported in sjPlot. Within and between R2 use their own
  # level-specific variance denominators, not total observed variance.
  r2_matrix <- brain_only_r2$R2s
  decomposition_matrix <- brain_only_r2$Decompositions
  if (is.null(r2_matrix) || is.null(decomposition_matrix) ||
      !all(c("f") %in% rownames(r2_matrix)) ||
      !("total" %in% colnames(r2_matrix)) ||
      !all(c("fixed, within", "fixed, between") %in% rownames(decomposition_matrix)) ||
      !all(c("within", "between") %in% colnames(decomposition_matrix))) {
    stop("Unexpected r2mlm output structure for MRI-only model: ", modality)
  }
  # r2mlm may return formatted noquote matrices. Preserve dimnames while
  # converting to numeric for the exported CSVs.
  r2_matrix <- matrix(as.numeric(r2_matrix), nrow = nrow(r2_matrix),
                      dimnames = dimnames(r2_matrix))
  decomposition_matrix <- matrix(as.numeric(decomposition_matrix),
                                 nrow = nrow(decomposition_matrix),
                                 dimnames = dimnames(decomposition_matrix))

  brain_only_r2_summary <- tibble::tibble(
    modality = modality,
    observations = nrow(dat_brain),
    participants = dplyr::n_distinct(dat_brain$participant_id),
    marginal_R2 = as.numeric(r2_matrix["f", "total"]),
    within_R2 = as.numeric(decomposition_matrix["fixed, within", "within"]),
    between_R2 = as.numeric(decomposition_matrix["fixed, between", "between"])
  )
  readr::write_csv(
    brain_only_r2_summary, file.path("stats_brain_only", "MRI_only_R2_summary.csv")
  )
  readr::write_csv(
    tibble::as_tibble(r2_matrix, rownames = "component"),
    file.path("stats_brain_only", "MRI_only_R2_full.csv")
  )
  readr::write_csv(
    tibble::as_tibble(decomposition_matrix, rownames = "component"),
    file.path("stats_brain_only", "MRI_only_R2_decompositions.csv")
  )
  print(brain_only_r2_summary)
  mri_only_summary_rows[[modality]] <- brain_only_r2_summary

  # Age-only decomposed model on the matched MRI sample
  # No age interactions; use the same observations as the joint models.
  age_only_dec <- lmer(
    g_obs_z ~ Age_mean + Age_dev + (1 | participant_id),
    data = dat_brain, REML = FALSE
  )
  tab_age_only <- sjPlot::tab_model(
    age_only_dec,
    digits = 3, p.style = "numeric", show.ci = FALSE,
    show.se = TRUE, show.df = TRUE, show.re.var = TRUE,
    show.aic = TRUE, show.dev = TRUE,
    dv.labels = "Age only (mean and deviation)",
    file = NULL, use.viewer = FALSE
  )
  if (is.null(tab_age_only$page.complete)) {
    stop("Age-only HTML export failed for ", modality)
  }
  writeLines(
    tab_age_only$page.complete,
    file.path("tables", "LMM_age_only_decomp.html"),
    useBytes = TRUE
  )

  # Export the corresponding r2mlm variance decomposition separately.
  age_only_r2_out <- safe_r2(age_only_dec)
  if (!is.null(age_only_r2_out$error) || is.null(age_only_r2_out$result)) {
    stop("Age-only r2mlm decomposition failed for ", modality)
  }
  age_only_r2 <- age_only_r2_out$result
  dir.create("stats_age_only", recursive = TRUE, showWarnings = FALSE)
  age_r2_matrix <- age_only_r2$R2s
  age_decomp_matrix <- age_only_r2$Decompositions
  if (is.null(age_r2_matrix) || is.null(age_decomp_matrix) ||
      !("f" %in% rownames(age_r2_matrix)) ||
      !("total" %in% colnames(age_r2_matrix)) ||
      !all(c("fixed, within", "fixed, between") %in% rownames(age_decomp_matrix)) ||
      !all(c("within", "between") %in% colnames(age_decomp_matrix))) {
    stop("Unexpected age-only r2mlm result structure for ", modality)
  }
  age_r2_matrix <- matrix(
    as.numeric(age_r2_matrix), nrow = nrow(age_r2_matrix),
    dimnames = dimnames(age_r2_matrix)
  )
  age_decomp_matrix <- matrix(
    as.numeric(age_decomp_matrix), nrow = nrow(age_decomp_matrix),
    dimnames = dimnames(age_decomp_matrix)
  )
  readr::write_csv(
    tibble::tibble(
      modality = modality,
      observations = nrow(dat_brain),
      participants = dplyr::n_distinct(dat_brain$participant_id),
      marginal_R2 = age_r2_matrix["f", "total"],
      within_R2 = age_decomp_matrix["fixed, within", "within"],
      between_R2 = age_decomp_matrix["fixed, between", "between"]
    ),
    file.path("stats_age_only", "Age_only_R2_summary.csv")
  )
  readr::write_csv(
    tibble::as_tibble(age_r2_matrix, rownames = "component"),
    file.path("stats_age_only", "Age_only_R2_full.csv")
  )
  readr::write_csv(
    tibble::as_tibble(age_decomp_matrix, rownames = "component"),
    file.path("stats_age_only", "Age_only_R2_decompositions.csv")
  )

  # Joint MRI and cognitive engagement/well-being models
  lifestyle_all_brain = lmer(g_obs_z ~ g_pred_lifestyle_all_mean + g_pred_lifestyle_all_dev + g_brain_mean + g_brain_dev + (1 | participant_id), data = dat_brain, REML = FALSE)
  summary(lifestyle_all_brain)

  cognit_engag_brain     = lmer(g_obs_z ~ g_pred_cognit_engag_mean + g_pred_cognit_engag_dev + g_brain_mean + g_brain_dev +  (1 | participant_id), data = dat_brain, REML = FALSE)
  summary(cognit_engag_brain)

  wellbeing_brain = lmer(g_obs_z ~ g_pred_wellbeing_mean + g_pred_wellbeing_dev + g_brain_mean + g_brain_dev +  (1 | participant_id), data = dat_brain, REML = FALSE)
  summary(wellbeing_brain)

  tab_3 <- sjPlot::tab_model(
    lifestyle_all_brain,
    cognit_engag_brain,
    wellbeing_brain,
    p.style     = "numeric",
    show.ci     = FALSE,
    show.se     = TRUE,
    show.df     = TRUE,
    show.re.var = TRUE,
    show.aic    = TRUE,
    show.dev    = TRUE,
    dv.labels   = c("Lifestyle combined", "Cognitive engagement", "Wellbeing"),
    file        = NULL,
    use.viewer  = FALSE
  )

  if (!("page.complete" %in% names(tab_3))) {
    stop("tab_model output does not contain 'page.complete'. Check sjPlot version / object structure.")
  }
  writeLines(tab_3$page.complete, file.path("tables", "LMM_lifestyle_brain.html"), useBytes = TRUE)

  # Commonality analysis without age

  dir.create("stats_brain", showWarnings = FALSE, recursive = TRUE)

  safe_hp <- purrr::safely(function(mod) {
    df <- model.frame(mod)                       # recover the data
    refit <- lme4::lmer(
      formula(mod),
      data  = df,
      REML  = FALSE,
      control = lme4::lmerControl(calc.derivs = FALSE)
    )
    glmm.hp::glmm.hp(
      refit,
      type        = "adjR2",
      commonality = TRUE
    )
  })

  models_brain <- list(
    lifestyle_all_brain = lifestyle_all_brain,
    cognit_engag_brain  = cognit_engag_brain,
    wellbeing_brain     = wellbeing_brain
  )

  commonality_results_brain <- purrr::imap(models_brain, function(mod, model_name) {

    res <- safe_hp(mod)$result
    if (is.null(res)) return(NULL)

    ca <- res$commonality.analysis
    if (is.null(ca)) return(NULL)

    df <- as.data.frame(ca, check.names = FALSE) %>%
      tibble::rownames_to_column("term") %>%
      tibble::as_tibble() %>%
      dplyr::mutate(term = trimws(term))

    pct_col <- setdiff(names(df), c("term", "Fractions"))[1]

    commonality_long <- df %>%
      dplyr::transmute(
        term,
        Fractions = as.numeric(Fractions),
        Percent   = as.numeric(.data[[pct_col]])
      )

    # Export raw commonality fractions
    readr::write_csv(
      commonality_long %>% dplyr::select(term, Fractions),
      file.path("stats_brain", paste0(model_name, "_commonality_fractions.csv"))
    )

    readr::write_csv(
      commonality_long %>% dplyr::select(term, Percent),
      file.path("stats_brain", paste0(model_name, "_commonality_percent.csv"))
    )

    list(
      model_name            = model_name,
      glmm_hp               = res,                   # full glmm.hp result
      commonality_long      = commonality_long
    )
  })

  commonality_results_brain[["lifestyle_all_brain"]]

  # Aggregate commonality fractions
  common_2_factors_brain_simple <- function(data_input,
                                            var1,
                                            var2,
                                            value_col = "Fractions",
                                            term_col  = "term",
                                            mean_suffix = "_mean",
                                            dev_suffix  = "_dev") {

    df <- data_input %>%
      dplyr::transmute(
        term  = as.character(.data[[term_col]]),
        value = as.numeric(.data[[value_col]])
      ) %>%
      dplyr::filter(!is.na(value), term != "Total")

    has <- function(x, pat) stringr::str_detect(x, stringr::fixed(pat))

    sum_unique <- function(pat1, pat2) sum(df$value[has(df$term, pat1) & !has(df$term, pat2)], na.rm = TRUE)
    sum_common <- function(pat1, pat2) sum(df$value[has(df$term, pat1) &  has(df$term, pat2)], na.rm = TRUE)

    # TOTAL (all terms)
    total_1 <- sum_unique(var1, var2)
    total_2 <- sum_unique(var2, var1)
    total_c <- sum_common(var1, var2)

    # BETWEEN (means)
    v1_m <- paste0(var1, mean_suffix)
    v2_m <- paste0(var2, mean_suffix)
    between_1 <- sum_unique(v1_m, v2_m)
    between_2 <- sum_unique(v2_m, v1_m)
    between_c <- sum_common(v1_m, v2_m)

    # WITHIN (deviations)
    v1_d <- paste0(var1, dev_suffix)
    v2_d <- paste0(var2, dev_suffix)
    within_1 <- sum_unique(v1_d, v2_d)
    within_2 <- sum_unique(v2_d, v1_d)
    within_c <- sum_common(v1_d, v2_d)

    tibble::tibble(
      names   = c(var1, var2, "common"),
      total   = c(total_1, total_2, total_c),
      between = c(between_1, between_2, between_c),
      within  = c(within_1, within_2, within_c)
    )
  }

  # Raw fractions are used for numerical results.
  commonality_brain_raw <- common_2_factors_brain_simple(
    data_input = commonality_results_brain[["lifestyle_all_brain"]]$commonality_long,
    var1 = "g_pred_lifestyle_all",
    var2 = "g_brain",
    value_col = "Fractions"
  )

  readr::write_csv(
    commonality_brain_raw,
    file.path("stats_brain", "lifestyle_brain_collapsed_raw_fractions.csv")
  )

  commonality_brain_raw

  # Commonality between MRI, cognitive engagement/well-being and age

  lifestyle_all_brain_age = lmer(g_obs_z ~ g_pred_lifestyle_all_mean + g_pred_lifestyle_all_dev + g_brain_mean + g_brain_dev + Age_mean + Age_dev + (1 | participant_id), data = dat_brain, REML = FALSE)
  summary(lifestyle_all_brain_age)

  cognit_engag_brain_age     = lmer(g_obs_z ~ g_pred_cognit_engag_mean + g_pred_cognit_engag_dev + g_brain_mean + g_brain_dev + Age_mean + Age_dev + (1 | participant_id), data = dat_brain, REML = FALSE)
  summary(cognit_engag_brain_age)

  wellbeing_brain_age = lmer(g_obs_z ~ g_pred_wellbeing_mean + g_pred_wellbeing_dev + g_brain_mean + g_brain_dev + Age_mean + Age_dev + (1 | participant_id), data = dat_brain, REML = FALSE)
  summary(wellbeing_brain_age)

  tab_4 <- sjPlot::tab_model(
    lifestyle_all_brain_age,
    cognit_engag_brain_age,
    wellbeing_brain_age,
    p.style     = "numeric",
    show.ci     = FALSE,
    show.se     = TRUE,
    show.df     = TRUE,
    show.re.var = TRUE,
    show.aic    = TRUE,
    show.dev    = TRUE,
    dv.labels   = c("Lifestyle combined", "Cognitive engagement", "Wellbeing"),
    file        = NULL,
    use.viewer  = FALSE
  )

  if (!("page.complete" %in% names(tab_4))) {
    stop("tab_model output does not contain 'page.complete'. Check sjPlot version / object structure.")
  }
  writeLines(tab_4$page.complete, file.path("tables", "LMM_lifestyle_brain_age.html"), useBytes = TRUE)

  # Joint model with age, without interactions.
  tab_age_brain_psych <- sjPlot::tab_model(
    lifestyle_all_brain_age,
    digits = 3, p.style = "numeric", show.ci = FALSE,
    show.se = TRUE, show.df = TRUE, show.re.var = TRUE,
    show.aic = TRUE, show.dev = TRUE,
    dv.labels = "Psychosocial + MRI + age (decomposed)",
    file = NULL, use.viewer = FALSE
  )
  if (is.null(tab_age_brain_psych$page.complete)) {
    stop("Joint psychosocial/MRI/age HTML export failed for ", modality)
  }
  writeLines(
    tab_age_brain_psych$page.complete,
    file.path("tables", "LMM_psychosocial_MRI_age_decomp.html"),
    useBytes = TRUE
  )

  # Commonality analysis with age

  dir.create("stats_brain_age", showWarnings = FALSE, recursive = TRUE)

  models_brain_age <- list(
    lifestyle_all_brain_age = lifestyle_all_brain_age,
    cognit_engag_brain_age  = cognit_engag_brain_age,
    wellbeing_brain_age     = wellbeing_brain_age
  )

  commonality_results_brain_age <- purrr::imap(models_brain_age, function(mod, model_name) {

    res <- safe_hp(mod)$result
    if (is.null(res)) return(NULL)

    ca <- res$commonality.analysis
    if (is.null(ca)) return(NULL)

    df <- as.data.frame(ca, check.names = FALSE) %>%
      tibble::rownames_to_column("term") %>%
      tibble::as_tibble() %>%
      dplyr::mutate(term = trimws(term))

    pct_col <- setdiff(names(df), c("term", "Fractions"))[1]

    commonality_long <- df %>%
      dplyr::transmute(
        term,
        Fractions = as.numeric(Fractions),
        Percent   = as.numeric(.data[[pct_col]])
      )

    # Export raw commonality fractions
    readr::write_csv(
      commonality_long %>% dplyr::select(term, Fractions),
      file.path("stats_brain_age", paste0(model_name, "_commonality_fractions.csv"))
    )

    readr::write_csv(
      commonality_long %>% dplyr::select(term, Percent),
      file.path("stats_brain_age", paste0(model_name, "_commonality_percent.csv"))
    )

    list(
      model_name             = model_name,
      glmm_hp                = res,
      commonality_long       = commonality_long
    )
  })

  # Aggregate commonality fractions
  common_3_factors <- function(data_input,
                                         var_names_1,
                                         var_names_2,
                                         var_names_3,
                                         value_col   = "Fractions",
                                         term_col    = "term",
                                         mean_suffix = "_mean",
                                         dev_suffix  = "_dev") {

    df <- data_input %>%
      dplyr::transmute(
        var_names = as.character(.data[[term_col]]),
        common    = as.numeric(.data[[value_col]])
      ) %>%
      dplyr::filter(!is.na(common), var_names != "Total")

    has <- function(x, pat) stringr::str_detect(x, stringr::fixed(pat))

    # TOTAL patterns
    v1 <- var_names_1; v2 <- var_names_2; v3 <- var_names_3

    # BETWEEN patterns (means)
    v1_m <- paste0(v1, mean_suffix)
    v2_m <- paste0(v2, mean_suffix)
    v3_m <- paste0(v3, mean_suffix)

    # WITHIN patterns (devs)
    v1_d <- paste0(v1, dev_suffix)
    v2_d <- paste0(v2, dev_suffix)
    v3_d <- paste0(v3, dev_suffix)

    sum_mask <- function(mask) sum(df$common[mask], na.rm = TRUE)

    # ---------------- TOTAL ----------------
    # Unique regions: contains exactly that variable, and none of the others
    total_var_1_unique <- sum_mask(has(df$var_names, v1) & !has(df$var_names, v2) & !has(df$var_names, v3))
    total_var_2_unique <- sum_mask(!has(df$var_names, v1) & has(df$var_names, v2) & !has(df$var_names, v3))
    total_var_3_unique <- sum_mask(!has(df$var_names, v1) & !has(df$var_names, v2) & has(df$var_names, v3))

    # Pairwise shared regions: contains exactly those two variables, but not the third
    total_var_1_2_common <- sum_mask(has(df$var_names, v1) & has(df$var_names, v2) & !has(df$var_names, v3))
    total_var_1_3_common <- sum_mask(has(df$var_names, v1) & !has(df$var_names, v2) & has(df$var_names, v3))
    total_var_2_3_common <- sum_mask(!has(df$var_names, v1) & has(df$var_names, v2) & has(df$var_names, v3))

    # Triple shared region: contains all three variables
    total_var_1_2_3_common <- sum_mask(has(df$var_names, v1) & has(df$var_names, v2) & has(df$var_names, v3))

    # ---------------- BETWEEN (means) ----------------
    between_var_1_unique <- sum_mask(has(df$var_names, v1_m) & !has(df$var_names, v2_m) & !has(df$var_names, v3_m))
    between_var_2_unique <- sum_mask(!has(df$var_names, v1_m) & has(df$var_names, v2_m) & !has(df$var_names, v3_m))
    between_var_3_unique <- sum_mask(!has(df$var_names, v1_m) & !has(df$var_names, v2_m) & has(df$var_names, v3_m))

    between_var_1_2_common <- sum_mask(has(df$var_names, v1_m) & has(df$var_names, v2_m) & !has(df$var_names, v3_m))
    between_var_1_3_common <- sum_mask(has(df$var_names, v1_m) & !has(df$var_names, v2_m) & has(df$var_names, v3_m))
    between_var_2_3_common <- sum_mask(!has(df$var_names, v1_m) & has(df$var_names, v2_m) & has(df$var_names, v3_m))

    between_var_1_2_3_common <- sum_mask(has(df$var_names, v1_m) & has(df$var_names, v2_m) & has(df$var_names, v3_m))

    # ---------------- WITHIN (devs) ----------------
    within_var_1_unique <- sum_mask(has(df$var_names, v1_d) & !has(df$var_names, v2_d) & !has(df$var_names, v3_d))
    within_var_2_unique <- sum_mask(!has(df$var_names, v1_d) & has(df$var_names, v2_d) & !has(df$var_names, v3_d))
    within_var_3_unique <- sum_mask(!has(df$var_names, v1_d) & !has(df$var_names, v2_d) & has(df$var_names, v3_d))

    within_var_1_2_common <- sum_mask(has(df$var_names, v1_d) & has(df$var_names, v2_d) & !has(df$var_names, v3_d))
    within_var_1_3_common <- sum_mask(has(df$var_names, v1_d) & !has(df$var_names, v2_d) & has(df$var_names, v3_d))
    within_var_2_3_common <- sum_mask(!has(df$var_names, v1_d) & has(df$var_names, v2_d) & has(df$var_names, v3_d))

    within_var_1_2_3_common <- sum_mask(has(df$var_names, v1_d) & has(df$var_names, v2_d) & has(df$var_names, v3_d))

    # Return a 7-row summary: 3 uniques + 3 pairwise shared + 1 triple shared,
    # with columns for total / between / within contributions
    tibble::tibble(
      names = c(
        var_names_1,
        var_names_2,
        var_names_3,
        paste0("common_", var_names_1, "_", var_names_2),
        paste0("common_", var_names_1, "_", var_names_3),
        paste0("common_", var_names_2, "_", var_names_3),
        paste0("common_", var_names_1, "_", var_names_2, "_", var_names_3)
      ),
      total = c(
        total_var_1_unique, total_var_2_unique, total_var_3_unique,
        total_var_1_2_common, total_var_1_3_common, total_var_2_3_common, total_var_1_2_3_common
      ),
      between = c(
        between_var_1_unique, between_var_2_unique, between_var_3_unique,
        between_var_1_2_common, between_var_1_3_common, between_var_2_3_common, between_var_1_2_3_common
      ),
      within = c(
        within_var_1_unique, within_var_2_unique, within_var_3_unique,
        within_var_1_2_common, within_var_1_3_common, within_var_2_3_common, within_var_1_2_3_common
      )
    )
  }

  commonality_brain_age_raw <- common_3_factors(
    data_input  = commonality_results_brain_age[["lifestyle_all_brain_age"]]$commonality_long,
    var_names_1 = "g_pred_lifestyle_all",
    var_names_2 = "g_brain",
    var_names_3 = "Age",
    value_col   = "Fractions"
  )

  readr::write_csv(
    commonality_brain_age_raw,
    file.path(
      "stats_brain_age",
      "lifestyle_brain_age_collapsed_raw_fractions.csv"
    )
  )

  commonality_brain_age_raw

  # Verify primary analysis outputs.
  expected_outputs <- c(
    "stats_brain_only/MRI_only_R2_summary.csv",
    "tables/LMM_MRI_only_decomp.html",
    "tables/LMM_age_only_decomp.html",
    "tables/LMM_psychosocial_MRI_age_decomp.html",
    "stats_age_only/Age_only_R2_summary.csv",
    "stats/R2_r_int_decompositions.csv",
    "stats_brain/lifestyle_brain_collapsed_raw_fractions.csv",
    "stats_brain_age/lifestyle_brain_age_collapsed_raw_fractions.csv"
  )
  absent <- expected_outputs[!file.exists(expected_outputs)]
  if (length(absent)) stop("Missing expected outputs for ", modality,
                           ": ", paste(absent, collapse = ", "))
  message("Finished: ", modality)
  setwd(start_wd)
  gc(verbose = FALSE)
}
readr::write_csv(
  dplyr::bind_rows(mri_only_summary_rows),
  file.path(OUTPUT_ROOT, "MRI_only_R2_all_modalities.csv")
)
message("Analyses completed. Results: ", OUTPUT_ROOT)
