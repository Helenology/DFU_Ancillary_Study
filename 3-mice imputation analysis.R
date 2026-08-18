# ==============================================================================
# 0. Packages
# ==============================================================================

library(caret)       # Fit and validate prediction models
library(pROC)        # Calculate and compare ROC curves/AUCs
library(dplyr)       # Transform and join analysis datasets
library(ggplot2)     # Create ROC plots
library(ggsci)       # Supply scientific journal-style color palettes
library(patchwork)   # Combine individual ROC plots into one figure
library(missForest)  # Support random-forest imputation methods, if selected
library(mice)        # Perform multiple imputation by chained equations

# ==============================================================================
# 1. Analysis settings
# ==============================================================================

# ------------------------------------------------------------------------------
# 1.1 Required input objects
# ------------------------------------------------------------------------------

# Prerequisites supplied by upstream scripts: `adsl`, `wide_df`, `save_path`,
# `make_week_data()`, `fit_and_eval()`, and `plot_roc_compare()`.

# ------------------------------------------------------------------------------
# 1.2 Reproducibility and cross-validation
# ------------------------------------------------------------------------------

# Set random seed for reproducibility
seed = 20260112
set.seed(seed)

# Configure leave-one-out cross-validation
ctrl <- trainControl(
  method = "LOOCV",
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final"
)

# ------------------------------------------------------------------------------
# 1.3 Imputation and model settings
# ------------------------------------------------------------------------------

# Configure the number of MICE iterations and completed datasets.
maxit <- 25      # Number of chained-equation iterations per imputation
n_imp <- 10      # Number of independently imputed datasets

# Specify the prediction models evaluated in the imputation analysis.
model_list <- c("glm", "rf")

# Require at least this many observed measurement visits for imputation eligibility.
min_visit  <- 1

# ------------------------------------------------------------------------------
# 1.4 Construct participant-level analysis datasets
# ------------------------------------------------------------------------------

# Select baseline participant characteristics used as auxiliary imputation variables.
adsl_dat <- adsl %>%
  select(SUBJECT_ID, SITE, AGE, SEX, WOUND_DAYS, VSORRES_BMI_V3) %>% #, VSORRES_WEIGHT_V3, VSORRES_HEIGHT_V4
  rename(
    site   = SITE,
    age    = AGE,
    sex    = SEX,
    # weight = VSORRES_WEIGHT_V3,
    # height = VSORRES_HEIGHT_V4,
    bmi    = VSORRES_BMI_V3
  ) %>%
  mutate(
    sex = factor(sex),
    site = factor(site),
  )


# Add baseline participant characteristics to the longitudinal wide dataset.
analysis_df <- wide_df %>%
  left_join(adsl_dat, by = "SUBJECT_ID") 

# Create the SOC-specific dataset used for imputation and subsequent modeling.
soc_wide <- analysis_df %>%
  select(
    SUBJECT_ID, heal12,
    # baseline covariates
    age, sex, bmi, WOUND_DAYS, #weight, height, 
    # soc measurements
    matches("^soc_length_week"),
    matches("^soc_width_week"),
    matches("^soc_area_week")
  ) %>%
  as.data.frame()

# Create the eKare-specific dataset used for imputation and subsequent modeling.
ekare_wide <- analysis_df %>%
  select(
    SUBJECT_ID, heal12,
    # baseline covariates
    age, sex, bmi, WOUND_DAYS, #weight, height, 
    # ekare measurements
    matches("^ekare_length_week"),
    matches("^ekare_width_week"),
    matches("^ekare_area_week")
  ) %>%
  as.data.frame()

# ------------------------------------------------------------------------------
# 1.5 Helper functions for ROC pooling
# ------------------------------------------------------------------------------

# Interpolate an ROC curve onto a shared specificity grid for averaging across imputations.
interp_roc <- function(roc_obj, spec_grid = seq(0, 1, by = 0.001)) {
  spec <- as.numeric(roc_obj$specificities)
  sens <- as.numeric(roc_obj$sensitivities)
  
  df <- data.frame(spec = spec, sens = sens)
  df <- df[!duplicated(df$spec), ]
  df <- df[order(df$spec), ]
  
  approx(x = df$spec, y = df$sens, xout = spec_grid, rule = 2)$y
}

# Pool SOC-minus-eKare AUC differences across imputations using Rubin's rules.
pool_delta_auc <- function(delta_auc_vec, delta_se_vec, conf.level = 0.95) {
  M <- length(delta_auc_vec)
  
  Qbar <- mean(delta_auc_vec)          # pooled delta AUC
  Ubar <- mean(delta_se_vec^2)         # within-imputation variance
  B    <- var(delta_auc_vec)           # between-imputation variance
  Tvar <- Ubar + (1 + 1/M) * B         # total variance
  SEpooled <- sqrt(Tvar)
  
  # Calculate the degrees of freedom for the pooled confidence interval.
  if (B < 1e-12) {
    df <- 1e6
  } else {
    df <- (M - 1) * (1 + Ubar / ((1 + 1/M) * B))^2
  }
  
  alpha <- 1 - conf.level
  crit  <- qt(1 - alpha/2, df = df)
  
  lower <- Qbar - crit * SEpooled
  upper <- Qbar + crit * SEpooled
  
  data.frame(
    pooled_delta_auc = Qbar,
    pooled_se = SEpooled,
    lower = lower,
    upper = upper,
    df = df,
    within_var = Ubar,
    between_var = B,
    total_var = Tvar
  )
}

# ==============================================================================
# 2. Imputation configuration
# ==============================================================================

# Define the common ROC grid, outcome labels, and result containers.
spec_grid <- seq(0, 1, by = 0.001)
outcome_map <- c(len  = "Length", wid  = "Width", area = "Area")
all_results <- list()

# 2.1 Configure SOC imputation variables, methods, and predictor matrix
# Impute SOC length and width only; SOC area is recalculated later as length × width.
soc_imp_vars <- grep(
  "^soc_(length|width)_week",
  names(soc_wide),
  value = TRUE
)

soc_area_vars <- grep(
  "^soc_area_week",
  names(soc_wide),
  value = TRUE
)

meth_soc <- make.method(soc_wide)
meth_soc[c("SUBJECT_ID", "heal12")] <- ""
meth_soc[soc_imp_vars] <- "pmm"
meth_soc[soc_area_vars] <- ""

# Impute missing auxiliary baseline covariates in both measurement-specific datasets.
aux_imp_vars <- c("bmi", "WOUND_DAYS")
meth_soc[aux_imp_vars] <- "pmm"

# Exclude subject ID and week-12 healing status from the predictor matrix.
pred_soc <- make.predictorMatrix(soc_wide)
pred_soc[, "SUBJECT_ID"] <- 0
pred_soc["SUBJECT_ID", ] <- 0
pred_soc[, "heal12"] <- 0
pred_soc["heal12", ] <- 0
diag(pred_soc) <- 0

# 2.2 Configure eKare imputation variables, methods, and predictor matrix
# Impute all eKare wound-measurement variables using predictive mean matching.
ek_imp_vars <- grep("^ekare_", names(ekare_wide), value = TRUE)
meth_ek <- make.method(ekare_wide)
meth_ek[c("SUBJECT_ID", "heal12")] <- ""
meth_ek[ek_imp_vars] <- "pmm"
meth_ek[aux_imp_vars] <- "pmm"

# Exclude subject ID and week-12 healing status from the predictor matrix.
pred_ek <- make.predictorMatrix(ekare_wide)
pred_ek[, "SUBJECT_ID"] <- 0
pred_ek["SUBJECT_ID", ] <- 0
pred_ek[, "heal12"] <- 0
pred_ek["heal12", ] <- 0
diag(pred_ek) <- 0
# Store week-specific analysis sample sizes from each completed imputation.
all_n_df <- list()


# ==============================================================================
# 3. Multiple imputation
# ==============================================================================

# 3.1 SOC imputation

# Count observed SOC visits with both length and width available for each participant.
soc_visit_count <-
  (!is.na(soc_wide$soc_length_week0) &
     !is.na(soc_wide$soc_width_week0)) +
  
  (!is.na(soc_wide$soc_length_week2) &
     !is.na(soc_wide$soc_width_week2)) +
  
  (!is.na(soc_wide$soc_length_week4) &
     !is.na(soc_wide$soc_width_week4)) +
  
  (!is.na(soc_wide$soc_length_week8) &
     !is.na(soc_wide$soc_width_week8)) +
  
  (!is.na(soc_wide$soc_length_week12) &
     !is.na(soc_wide$soc_width_week12))

# Identify participants who meet the minimum observed-visit requirement.
eligible_soc <- soc_visit_count >= min_visit

# Allow SOC length/width imputation only for eligible participants and missing cells.
where_soc <- matrix(
  FALSE,
  nrow = nrow(soc_wide),
  ncol = ncol(soc_wide),
  dimnames = list(NULL, names(soc_wide))
)
where_soc[eligible_soc, soc_imp_vars] <- is.na(soc_wide[eligible_soc, soc_imp_vars, drop = FALSE])

# Allow auxiliary covariate imputation regardless of measurement-visit eligibility.
where_soc[, aux_imp_vars] <-
  is.na(
    soc_wide[
      ,
      aux_imp_vars,
      drop = FALSE
    ]
  )

# Generate the requested SOC imputations using predictive mean matching.
soc_imp <- mice(
  soc_wide,
  m = n_imp,
  maxit = maxit,
  method = meth_soc,
  where = where_soc,
  predictorMatrix = pred_soc,
  printFlag = F,
  donors = 5,
  seed = seed
)

# Reshape observed SOC measurements for optional diagnostics or visualization.
soc_original_long <- soc_wide %>%
  select(
    SUBJECT_ID,
    heal12,
    all_of(soc_imp_vars)
  ) %>%
  tidyr::pivot_longer(
    cols = all_of(soc_imp_vars),
    names_to = "variable",
    values_to = "original_value"
  )


# Reshape all completed SOC imputations for optional diagnostics or visualization.
soc_imputed_long <- mice::complete(
  soc_imp,
  action = "long",
  include = FALSE
) %>%
  tidyr::pivot_longer(
    cols = all_of(soc_imp_vars),
    names_to = "variable",
    values_to = "imputed_value"
  )


# 3.2 eKare imputation

# Count observed eKare visits with complete length, width, and area for each participant.
ek_visit_count <-
  (!is.na(ekare_wide$ekare_length_week0) &
     !is.na(ekare_wide$ekare_width_week0) &
     !is.na(ekare_wide$ekare_area_week0)) +
  
  (!is.na(ekare_wide$ekare_length_week2) &
     !is.na(ekare_wide$ekare_width_week2) &
     !is.na(ekare_wide$ekare_area_week2)) +
  
  (!is.na(ekare_wide$ekare_length_week4) &
     !is.na(ekare_wide$ekare_width_week4) &
     !is.na(ekare_wide$ekare_area_week4)) +
  
  (!is.na(ekare_wide$ekare_length_week8) &
     !is.na(ekare_wide$ekare_width_week8) &
     !is.na(ekare_wide$ekare_area_week8)) +
  
  (!is.na(ekare_wide$ekare_length_week12) &
     !is.na(ekare_wide$ekare_width_week12) &
     !is.na(ekare_wide$ekare_area_week12))

# Identify participants who meet the minimum observed-visit requirement.
eligible_ek <- ek_visit_count >= min_visit

# Allow eKare measurement imputation only for eligible participants and missing cells.
where_ek <- matrix(
  FALSE,
  nrow = nrow(ekare_wide),
  ncol = ncol(ekare_wide),
  dimnames = list(NULL, names(ekare_wide))
)
where_ek[eligible_ek, ek_imp_vars] <- is.na(ekare_wide[eligible_ek, ek_imp_vars, drop = FALSE])

# Allow auxiliary covariate imputation regardless of measurement-visit eligibility.
where_ek[
  ,
  aux_imp_vars
] <- is.na(
  ekare_wide[
    ,
    aux_imp_vars,
    drop = FALSE
  ]
)

# Generate the requested eKare imputations using predictive mean matching.
ek_imp <- mice(
  ekare_wide,
  m = n_imp,
  maxit = maxit,
  method = meth_ek,
  where = where_ek,
  predictorMatrix = pred_ek,
  printFlag = F,
  donors = 5,
  seed = seed
)

# ==============================================================================
# 4. Prepare completed datasets for modeling
# ==============================================================================

# Complete each imputation, derive SOC area, and cache week-specific modeling datasets.
imp_cache <- vector("list", n_imp)

# Each cache entry contains the merged dataset plus week-4 and week-8 analysis inputs.
for (i_imp in 1:n_imp) {
  soc_wide_imp <- complete(soc_imp, i_imp)
  for (w in c(0, 2, 4, 8, 12)) {
    soc_wide_imp[[paste0("soc_area_week", w)]] <-
      soc_wide_imp[[paste0("soc_length_week", w)]] *
      soc_wide_imp[[paste0("soc_width_week", w)]]
  }
  ek_wide_imp  <- complete(ek_imp, i_imp)
  imp_df <- left_join(soc_wide_imp, ek_wide_imp, by = c("SUBJECT_ID", "heal12"))
  d4 <- make_week_data(imp_df, week = 4)
  d8 <- make_week_data(imp_df, week = 8)
  
  imp_cache[[i_imp]] <- list(
    imp_df = imp_df,
    d4 = d4,
    d8 = d8
  )
  
  # Record the week-specific area-analysis sample size for this imputation.
  all_n_df[[length(all_n_df) + 1]] <- data.frame(
    min_visit = min_visit,
    i_imp = i_imp,
    
    week = 4,
    outcome = "area",
    n_total = nrow(d4$area),
    n_healer = sum(d4$area$heal12 == "Healer", na.rm = TRUE),
    n_nonhealer = sum(d4$area$heal12 == "Nonhealer", na.rm = TRUE)
  )
  
  all_n_df[[length(all_n_df) + 1]] <- data.frame(
    min_visit = min_visit,
    i_imp = i_imp,
    
    week = 8,
    outcome = "area",
    n_total = nrow(d8$area),
    n_healer = sum(d8$area$heal12 == "Healer", na.rm = TRUE),
    n_nonhealer = sum(d8$area$heal12 == "Nonhealer", na.rm = TRUE)
  )
}

# ==============================================================================
# 5. ROC analysis and figure export
# ==============================================================================

# 5.1 Fit, evaluate, and pool ROC analyses

# Evaluate SOC and eKare prediction performance by model, assessment week, and outcome.
for(modelname in model_list){
  # Assign supplementary figure number by model type.
  fig_num <- if (modelname == "glm") "S3" else "S4"
  
  # Collect all plots
  plot_list <- list() 
  k <- 1
  
  for (week in c(4, 8)) {
    for (outcome in c("len", "wid", "area")) {
      week_label <- paste("Week", week)     # Week 4 or Week 8
      type_label <- outcome_map[[outcome]]  # Human-readable outcome label
      soc_roc_list <- vector("list", n_imp) # SOC ROC curve from each imputation
      ek_roc_list  <- vector("list", n_imp) # eKare ROC curve from each imputation
      soc_auc_vec  <- numeric(n_imp)        # SOC AUC from each imputation
      ek_auc_vec   <- numeric(n_imp)        # eKare AUC from each imputation
      delta_auc_vec <- numeric(n_imp)       # SOC-minus-eKare AUC difference
      delta_se_vec  <- numeric(n_imp)       # Standard error of the AUC difference
  
      for(i_imp in 1:n_imp){
        cat("Running analysis: model=", modelname,
            ", week=", week,
            ", outcome=", outcome,
            ", i_imp=", i_imp, "\n")
        
        # Retrieve the cached week-specific dataset and selected measurement outcome.
        d_week <- if (week == 4) imp_cache[[i_imp]]$d4 else imp_cache[[i_imp]]$d8
        dat_use <- d_week[[outcome]] # select len / wid / area
        
        # Fit and evaluate matched SOC and eKare models using LOOCV.
        res_i  <- fit_and_eval(dat_use, week_label = week_label, 
                               type_label = type_label,
                               ctrl = ctrl, model = modelname)
        # Save ROC curves, AUCs, and the paired AUC-comparison results
        soc_roc_list[[i_imp]] <- res_i$soc_roc
        ek_roc_list[[i_imp]]  <- res_i$ek_roc
        soc_auc_vec[i_imp] <- res_i$soc_auc
        ek_auc_vec[i_imp] <- res_i$ek_auc
        delta_auc_vec[i_imp] <- res_i$delta_auc
        delta_se_vec[i_imp]  <- abs(res_i$delta_auc / as.numeric(res_i$rt$statistic))
      }
  
      # Pool results across imputations for the current week and outcome.
      # Average interpolated ROC curves across the completed imputed datasets.
      sens_mat_soc <- sapply(soc_roc_list, interp_roc, spec_grid = spec_grid)
      sens_mat_ek  <- sapply(ek_roc_list, interp_roc, spec_grid = spec_grid)
      soc_roc_avg  <- data.frame(specificities = spec_grid, 
                                 sensitivities = rowMeans(sens_mat_soc, na.rm = TRUE))
      ek_roc_avg   <- data.frame(specificities = spec_grid, 
                                 sensitivities = rowMeans(sens_mat_ek, na.rm = TRUE))
    
      # Pool the SOC-minus-eKare AUC difference and its confidence interval.
      pool_res <- pool_delta_auc(delta_auc_vec, delta_se_vec)
      
      # Store pooled estimates and averaged curves in the format expected by the plotting function.
      res <- list(
        week_label = week_label, #
        type_label = type_label, #
        model = modelname, #
        soc_roc = soc_roc_avg, #
        soc_auc = mean(soc_auc_vec),
        ek_roc = ek_roc_avg,
        ek_auc = mean(ek_auc_vec),
        delta_auc = pool_res$pooled_delta_auc,
        ci = c(pool_res$lower, pool_res$upper)
      )
      # Create this outcome/week ROC comparison panel.
      p <- plot_roc_compare(res)
      plot_list[[k]] <- p
      k <- k + 1
    }
  }

  # 5.2 Assemble and export the six-panel figure
  
  # Combine the three outcomes at weeks 4 and 8 into one six-panel figure.
  big_plot <- (plot_list[[1]] | plot_list[[2]] | plot_list[[3]]) /
    (plot_list[[4]] | plot_list[[5]] | plot_list[[6]]) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
  
  out_file <- file.path(save_path,
                        sprintf("Figure %s - ROC Plot (%s, %s).pdf",
                                fig_num, modelname, "impute")
  )
  ggplot2::ggsave(
    filename = out_file,
    plot = big_plot,
    width = 12,
    height = 10,
    units = "in"
  )
  print(out_file)
}

# ==============================================================================
# 6. Export sample-size summary
# ==============================================================================

# One row is retained for each imputation and analysis week.
# Combine imputation-specific sample sizes and save them as a CSV file.
final_n_df <- bind_rows(all_n_df)
print(final_n_df)

write.csv(
  final_n_df,
  file.path(save_path, "sample_size_by_min_visit_and_imp.csv"),
  row.names = FALSE
)
