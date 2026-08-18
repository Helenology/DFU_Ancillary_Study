# ==============================================================================
# 0. Packages
# ==============================================================================

library(caret)      # Train and evaluate predictive models
library(pROC)       # Compute ROC curves, AUCs, and DeLong tests
library(dplyr)      # Manipulate and summarize data
library(ggplot2)    # Create statistical graphics
library(ggsci)      # Apply journal-style color palettes
library(patchwork)  # Combine ggplot objects
library(ranger)     # Random forest engine used by caret

# ==============================================================================
# 1. Analysis settings
# ==============================================================================

# Set random seed for reproducibility
seed <- 20260112
set.seed(seed)

# Configure leave-one-out cross-validation
ctrl <- trainControl(
  method = "LOOCV",
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final"
)

# ==============================================================================
# 2. Construct patient-level wide-format data
# ==============================================================================

# Convert the longitudinal analysis dataset to one row per participant
# with separate baseline/week-specific SOC and eKare measurement columns
wide_df <- img_df %>%
  select(SUBJECT_ID, heal, week, MEAS_L, MEAS_W, WOUND_SIZE, EK_L_CM, EK_W_CM, EK_A_CM2) %>%
  rename(
    heal12       = heal,
    soc_length   = MEAS_L,
    soc_width    = MEAS_W,
    soc_area     = WOUND_SIZE,
    ekare_length = EK_L_CM, 
    ekare_width  = EK_W_CM,
    ekare_area   = EK_A_CM2
  ) %>%
  tidyr::pivot_wider(
    names_from  = week,
    values_from = c(soc_length, soc_width, soc_area, ekare_length, ekare_width, ekare_area),
    names_glue  = "{.value}_week{week}"
  ) %>%
  mutate(heal12 = factor(heal12,
                         levels = c("Healer", "Non-healer"),
                         labels = c("Healer", "Nonhealer")))

# ==============================================================================
# 3. Construct complete-case datasets for each surrogate endpoint
# ==============================================================================

# Create matched SOC/eKare datasets for wound length, width, and area
# Relative change = (baseline - follow-up) / baseline
make_week_data <- function(wide_df, week = 4, eps = 0) {
  w <- week
  
  # Step 1: Construct the matched complete-case dataset for wound length
  len <- wide_df[, c("SUBJECT_ID", "heal12",
                     "soc_length_week0", paste0("soc_length_week", w),
                     "ekare_length_week0", paste0("ekare_length_week", w))] %>%
    filter(complete.cases(.)) %>%
    mutate(
      soc_change   = (soc_length_week0 - .data[[paste0("soc_length_week", w)]]) / (soc_length_week0 + eps),
      ekare_change = (ekare_length_week0 - .data[[paste0("ekare_length_week", w)]]) / (ekare_length_week0 + eps)
    ) %>%
    rename(
      soc_week0   = soc_length_week0,
      ekare_week0 = ekare_length_week0
    ) %>%
    select(SUBJECT_ID, heal12, soc_week0, soc_change, ekare_week0, ekare_change)
  
  # Step 2: Construct the matched complete-case dataset for wound width
  wid <- wide_df[, c("SUBJECT_ID", "heal12",
                     "soc_width_week0", paste0("soc_width_week", w),
                     "ekare_width_week0", paste0("ekare_width_week", w))] %>%
    filter(complete.cases(.)) %>%
    mutate(
      soc_change   = (soc_width_week0 - .data[[paste0("soc_width_week", w)]]) / (soc_width_week0 + eps),
      ekare_change = (ekare_width_week0 - .data[[paste0("ekare_width_week", w)]]) / (ekare_width_week0 + eps)
    ) %>%
    rename(
      soc_week0   = soc_width_week0,
      ekare_week0 = ekare_width_week0
    ) %>%
    select(SUBJECT_ID, heal12, soc_week0, soc_change, ekare_week0, ekare_change)
  
  # Step 3: Construct the matched complete-case dataset for wound area
  area <- wide_df[, c("SUBJECT_ID", "heal12",
                      "soc_area_week0", paste0("soc_area_week", w),
                      "ekare_area_week0", paste0("ekare_area_week", w))] %>%
    filter(complete.cases(.)) %>%
    mutate(
      soc_change   = (soc_area_week0 - .data[[paste0("soc_area_week", w)]]) / (soc_area_week0 + eps),
      ekare_change = (ekare_area_week0 - .data[[paste0("ekare_area_week", w)]]) / (ekare_area_week0 + eps)
    ) %>%
    rename(
      soc_week0   = soc_area_week0,
      ekare_week0 = ekare_area_week0
    ) %>%
    select(SUBJECT_ID, heal12, soc_week0, soc_change, ekare_week0, ekare_change)
  
  # Step 4: Return the three datasets
  list(len = len, wid = wid, area = area)
}

# ==============================================================================
# 4. Extract leave-one-out cross-validated (LOOCV) predictions
# ==============================================================================

# Extract one out-of-fold predicted healing probability per participant
# from the caret LOOCV object, retaining predictions at the selected tuning parameters
get_oof_pred <- function(fit, data, positive = "Healer", id_col = "SUBJECT_ID") 
  {
  
  # Map each out-of-fold prediction back to the corresponding participant
  fit$pred %>%
    arrange(rowIndex) %>%
    mutate(SUBJECT_ID = data[[id_col]][rowIndex]) %>%
    transmute(SUBJECT_ID, rowIndex, obs, prob = .data[[positive]])
}

# ==============================================================================
# 5. Fit prediction models and evaluate
# ==============================================================================

# Fit paired SOC and eKare prediction models and compare LOOCV discrimination
fit_and_eval <- function(
    dat,
    week_label = "Week 4",
    type_label = "Length",
    ctrl,
    model = c("glm", "rf"),
    rf_ntree = 1000,
    rf_grid = expand.grid(
      mtry = c(1, 2),
      splitrule = "gini",
      min.node.size = c(1, 3, 5, 10, 15, 20)
    )
) {
  # Step 1: Validate the requested model type
  model  <- match.arg(model)
  
  # Step 2: Define a helper function to fit the selected model
  fit_model <- function(formula, df) {
    if (model == "glm") {
      train(
        formula,
        data = df,
        method = "glm",
        family = binomial,
        metric = "ROC",
        trControl = ctrl
      )
    } else {
      # Fit a random forest model and tune mtry and minimum node size
      train(
        formula,
        data = df,
        method = "ranger",
        metric = "ROC",
        trControl = ctrl,
        num.trees = rf_ntree,
        tuneGrid = rf_grid
      )
    }
  }
  
  # Step 3: Fit paired SOC and eKare models using fixed random seeds
  set.seed(seed)
  soc_fit <- fit_model(heal12 ~ soc_week0 + soc_change, dat)
  
  set.seed(seed)
  ek_fit  <- fit_model(heal12 ~ ekare_week0 + ekare_change, dat)
  
  # Step 4: Extract participant-level out-of-fold predictions
  soc_oof <- get_oof_pred(soc_fit, dat)
  ek_oof  <- get_oof_pred(ek_fit,  dat)
  # Pair SOC and eKare predictions from the same participants
  oof <- inner_join(soc_oof, ek_oof, by = c("rowIndex", "SUBJECT_ID"),
                    suffix = c("_soc", "_ek"))
  
  # Step 5: Construct ROC curves from the LOOCV predictions and calculate AUCs
  soc_roc <- roc(oof$obs_soc, oof$prob_soc, levels = c("Nonhealer","Healer"), direction = "<")
  ek_roc  <- roc(oof$obs_ek,  oof$prob_ek,  levels = c("Nonhealer","Healer"), direction = "<")
  soc_auc <- as.numeric(pROC::auc(soc_roc))
  ek_auc  <- as.numeric(pROC::auc(ek_roc))
  delta_auc <- soc_auc - ek_auc
  
  # Step 6: Compare paired SOC and eKare ROC curves using DeLong's test
  rt <- pROC::roc.test(soc_roc, ek_roc, paired = TRUE, method = "delong", conf.level = 0.95)
  
  # Step 7: Return fitted-model evaluation results
  list(
    week_label = week_label,
    type_label = type_label,
    model = model,
    oof = oof,
    soc_roc = soc_roc,
    soc_auc = soc_auc,
    ek_roc = ek_roc,
    ek_auc = ek_auc,
    delta_auc = delta_auc,
    ci = as.numeric(rt$conf.int),
    rt = rt
  )
}

# ==============================================================================
# 6. Plot paired ROC curves and AUC differences
# ==============================================================================

# Plot paired SOC and eKare ROC curves using the LOOCV predictions returned
# by fit_and_eval(), with annotations for method-specific AUCs and the paired
# difference in AUC (ΔAUC) with its 95% confidence interval
plot_roc_compare <- function(res, palette = "jama") {
  
  # Step 1: Define the panel title and measurement-method labels
  title <- paste0(res$week_label, " ", res$type_label)
  soc_label <- "SOC"
  ek_label  <- "eKare"
  
  # Step 2: Extract ROC coordinates for SOC and eKare
  # Each pROC object contains the specificity and sensitivity values
  # used to draw the corresponding ROC curve
  roc_df <- dplyr::bind_rows(
    tibble::tibble(
      spec   = res$soc_roc$specificities,
      sens   = res$soc_roc$sensitivities,
      device = soc_label
    ),
    tibble::tibble(
      spec   = res$ek_roc$specificities,
      sens   = res$ek_roc$sensitivities,
      device = ek_label
    )
  ) %>%
    dplyr::mutate(
      device = factor(device, levels = c(ek_label, soc_label))
    )
  
  # Step 3: Create method-specific AUC annotations
  soc_auc_text   <- paste0(soc_label, " (AUC=", round(res$soc_auc, 3), ")")
  ekare_auc_text <- paste0(ek_label,  " (AUC=", round(res$ek_auc, 3), ")")
  
  # Step 4: Create the paired ΔAUC and 95% CI annotation
  # ΔAUC is defined as AUC_SOC - AUC_eKare
  ci_text <- bquote(
    Delta*AUC~"(95% CI):"~
      .(round(res$delta_auc, 3))~
      "(" * .(round(res$ci[1], 3)) * ", " * .(round(res$ci[2], 3)) * ")"
  )
  ci_text <- paste(deparse(ci_text), collapse = "")
  
  # Step 5: Construct the paired ROC plot
  p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = spec, y = sens, color = device)) +
    ggplot2::geom_path(linewidth = 1) +
    ggplot2::scale_x_reverse(limits = c(1, 0), breaks = seq(0, 1, 0.2)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    ggplot2::coord_equal() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "Specificity",
      y = "Sensitivity",
      color = "Measurement Method",
      title = title
    ) +
    ggplot2::annotate("text", x = 0.0, y = 0.18, hjust = 1, label = ekare_auc_text) +
    ggplot2::annotate("text", x = 0.0, y = 0.10, hjust = 1, label = soc_auc_text) +
    ggplot2::annotate("text", x = 0.0, y = 0.02, hjust = 1, label = ci_text, parse = TRUE)
  
  # Step 6: Apply the selected journal-style color palette
  if (palette == "jama") {
    p <- p + ggsci::scale_color_jama()
  } else if (palette == "npg") {
    p <- p + ggsci::scale_color_npg()
  } else if (palette == "aaas") {
    p <- p + ggsci::scale_color_aaas()
  }
  
  return(p)
}

# ==============================================================================
# 7. Create week-4 and week-8 complete-case analysis datasets
# ==============================================================================

# 7.1 Week-4 surrogate endpoint
d4 <- make_week_data(wide_df, week = 4)
# Verify the week-4 sample size and healing-status distribution
print(nrow(d4$len))         # 103 participants
print(table(d4$len$heal12)) # Healer 18; Nonhealer 85

# 7.2 Week-8 surrogate endpoint
d8 <- make_week_data(wide_df, week = 8)
# Verify the week-8 sample size and healing-status distribution
print(nrow(d8$len))         # 88 participants
print(table(d8$len$heal12)) # Healer 10; Nonhealer 78

# ==============================================================================
# 8. Generate Figures 3 and S2: ROC comparisons
# ==============================================================================

# Run six week-by-dimension paired analyses.
# Each analysis fits one SOC model and one eKare model
# then combines the six paired ROC panels.
main <- function(modelname, d4, d8, ctrl, save_path, fig_num = 4, width = 12,
                 height = 10) {
  
  # Step 1: Fit and plot the three week-4 models
  p4_len <- plot_roc_compare(
    fit_and_eval(d4$len, week_label = "Week 4", type_label = "Length", 
                 ctrl = ctrl, model = modelname)
    )
  p4_wid <- plot_roc_compare(
    fit_and_eval(d4$wid, week_label = "Week 4", type_label = "Width",
                 ctrl = ctrl, model = modelname)
    )
  p4_area <- plot_roc_compare(
    fit_and_eval(d4$area, week_label = "Week 4", type_label = "Area",
                 ctrl = ctrl, model = modelname)
    )
  
  # Step 2: Fit and plot the three week-8 models
  p8_len  <- plot_roc_compare(
    fit_and_eval(d8$len,  week_label = "Week 8", type_label = "Length",
                                        ctrl = ctrl, model = modelname))
  p8_wid  <- plot_roc_compare(
    fit_and_eval(d8$wid,  week_label = "Week 8", type_label = "Width",
                                        ctrl = ctrl, model = modelname))
  p8_area <- plot_roc_compare(
    fit_and_eval(d8$area, week_label = "Week 8", type_label = "Area",
                                        ctrl = ctrl, model = modelname))
  
  # Step 3: Arrange the six ROC panels in a 2 × 3 layout
  big_plot <- (p4_len | p4_wid | p4_area) /
    (p8_len | p8_wid | p8_area) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
  
  # Step 4: Construct the output filename
  out_file <- file.path(
    save_path,
    sprintf("Figure %s - %s Plot.pdf", fig_num, toupper(modelname))
  )
  
  # Step 5: Save the combined figure
  ggplot2::ggsave(
    filename = out_file,
    plot = big_plot,
    width = width,
    height = height,
    units = "in"
  )
}

# 8.1 Figure 3: Logistic regression
main(modelname = "glm", d4 = d4, d8 = d8,
     fig_num = 3, ctrl = ctrl, save_path = save_path)

# 8.2 Figure S2: Random forest
main(modelname = "rf", d4 = d4, d8 = d8,
     fig_num = "S2", ctrl = ctrl, save_path = save_path)

