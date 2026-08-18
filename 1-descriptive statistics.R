# ==============================================================================
# 0. Packages
# ==============================================================================

library(haven)      # Import SAS datasets and format catalogs
library(dplyr)      # Manipulate and summarize data
library(tidyr)      # Reshape and complete data grids
library(ggplot2)    # Create statistical graphics
library(patchwork)  # Combine ggplot objects
library(cowplot)    # Extract ggplot legends

# ==============================================================================
# 1. Paths and analysis constants
# ==============================================================================

# Directory containing the January 2026 DFC data
data_path <- file.path(
  "/Users/helenology/Library/CloudStorage/Dropbox-UniversityofMichigan",
  "Zeng Qianhan/DFC Song Distributions",
  "Data distribution 2026JAN20-wound image"
)

# Directory for saving manuscript figures
save_path <- "/Users/helenology/Documents/GitHub/DFU_Ancillary_Study/figures"

# Data-extraction date recorded for reference
# Verified using unique(img_ekare$DATA_CUTOFF)
DATA_CUTOFF <- "Date of data extraction: 2026.01.12"

# Scheduled weeks displayed in the availability plot
availability_weeks <- c(0, 2, 4, 8, 12)

# Display order for week-12 healing status
healing_levels <- c("Healer", "Non-healer", "Missing")

# Display order for SOC/eKare matching status
matching_levels <- c("Matched", "SOC missing", "eKare missing", "Both missing")

# ==============================================================================
# 2. Import SAS datasets
# ==============================================================================

# SAS format catalog
format_file <- file.path(data_path, "SAS Formats", "formats.sas7bcat")

# Identify all SAS data files
sas_files <- list.files(data_path, pattern = "\\.sas7bdat$", 
                        full.names = TRUE, 
                        ignore.case = TRUE)

# Read all SAS datasets using the associated format catalog
sas_list <- lapply(
  sas_files,
  function(sas_file) {
    read_sas(
      data_file = sas_file,
      catalog_file = format_file
    )
  }
)

# Name each list element using its source filename
names(sas_list) <- tools::file_path_sans_ext(basename(sas_files))

# Participant-level dataset
adsl <- sas_list$adsl

# Participant-visit-level wound-measurement dataset
# Restrict the analysis to post-debridement wound assessments
img_ekare <- sas_list$img_ekare %>% filter(POST_DEBRID == 1)

# ==============================================================================
# 3. Clean participant-level data `adsl`
# ==============================================================================

# 3.1 Compare participant coverage between ADSL and IMG_EKARE
patient_adsl <- unique(adsl$SUBJECT_ID)
patient_img <- unique(img_ekare$SUBJECT_ID)
missing_in_img  <- setdiff(patient_adsl, patient_img)   # in adsl but not in img_ekare
missing_in_adsl <- setdiff(patient_img, patient_adsl)   # in img_ekare but not in adsl
missing_table <- data.frame(
  Missing_Type = c(
    rep("in ADSL but not in IMG", length(missing_in_img)),  # patients with healing status but without wound measurements
    rep("in IMG but not in ADSL", length(missing_in_adsl))  # patients with wound measurements but without healing status
  ),
  SUBJECT_ID = c(missing_in_img, missing_in_adsl)
)
print(missing_table)
print(adsl[adsl$SUBJECT_ID %in% missing_table$SUBJECT_ID, ])
print(adsl[adsl$SUBJECT_ID %in% missing_table$SUBJECT_ID, "WH_V5"])

# Exclude subjects missing in IMG
adsl <- adsl %>% filter(!SUBJECT_ID %in% missing_in_img)
print(nrow(adsl)) # Expected: 728 participants

# 3.2 Derive week-12 healing status
heal_data <- adsl %>%
  distinct(SUBJECT_ID, WH_V5) %>%
  mutate(
    heal = case_when(
      WH_V5 == 1  ~ "Healer",
      WH_V5 == 0  ~ "Non-healer",
      WH_V5 == -1 ~ "Missing"
    )
  ) %>%
  select(SUBJECT_ID, heal) %>%
  mutate(heal = factor(heal, levels = healing_levels))

print(table(heal_data$heal))
# Healer Non-healer    Missing 
# 163        361        204 

# 3.3 Add healing outcome to `img_ekare`
img_ekare <- img_ekare %>%
  left_join(heal_data, by = "SUBJECT_ID")

# ==============================================================================
# 4. Clean longitudinal wound-measurement data `img_ekare`
# ==============================================================================

# 4.1 Build EVENT_NUM <-> EVENT_NAME mapping
event_map <- img_ekare %>%
  filter(
    !is.na(EVENT_NUM),        # EVENT_NUM must be observed
    !is.na(EVENT_NAME),       # EVENT_NAME must be observed
    EVENT_NUM != "",          # exclude empty strings
    EVENT_NAME != "",         # exclude empty strings
    trimws(EVENT_NAME) != ""  # exclude whitespace-only strings
  ) %>%
  select(EVENT_NUM, EVENT_NAME) %>%
  distinct(); event_map

# 4.2 Fill missing EVENT_NAME values using EVENT_NUM
img_ekare <- img_ekare %>%
  left_join(event_map, by = "EVENT_NUM", suffix = c("", "_filled")) %>%
  mutate(
    EVENT_NAME = ifelse(
      is.na(EVENT_NAME) | trimws(EVENT_NAME) == "",
      EVENT_NAME_filled,
      EVENT_NAME
    )
  ) %>%
  select(-EVENT_NAME_filled)

# 4.3 Extract visit and week numbers from EVENT_NAME
# Normalize event names before extracting visit and scheduled-week numbers.
event_name = tolower(img_ekare$EVENT_NAME)
img_ekare$visit <- as.numeric(sub(".*visit (\\d+).*", "\\1", event_name))
img_ekare$week  <- as.numeric(sub(".*week (\\d+).*", "\\1", event_name))

length(unique(img_ekare$SUBJECT_ID)) # Expected: 728 participants
table(heal_data$heal)                # Expected: 163 healers, 361 non-healers, and 204 missing
nrow(img_ekare)                      # Expected: 2,266 records

# 4.4 Treat zero-valued baseline eKare measurements as invalid records
# Baseline wounds are open by study design; therefore, zero-valued eKare
# measurements at baseline are treated as recording errors rather than true zeros.
invalid_ekare_baseline <- with(
  img_ekare,
  week == 0 &
    (
      (!is.na(EK_L_CM)  & EK_L_CM  == 0) |
        (!is.na(EK_W_CM)  & EK_W_CM  == 0) |
        (!is.na(EK_A_CM2) & EK_A_CM2 == 0)
    )
)

img_ekare <- img_ekare %>%
  mutate(
    EK_L_CM  = ifelse(invalid_ekare_baseline, NA, EK_L_CM),
    EK_W_CM  = ifelse(invalid_ekare_baseline, NA, EK_W_CM),
    EK_A_CM2 = ifelse(invalid_ekare_baseline, NA, EK_A_CM2)
  )

# 4.5 Update SOC and eKare availability indicators based on observed measurements
img_ekare <- img_ekare %>%
  mutate(
    HAS_SOC = as.integer(
      !is.na(MEAS_L) &
        !is.na(MEAS_W) &
        !is.na(WOUND_SIZE)
    ),
    HAS_EKARE = as.integer(
      !is.na(EK_L_CM) &
        !is.na(EK_W_CM) &
        !is.na(EK_A_CM2)
    )
  )

# ==============================================================================
# 5. Figure 1: Longitudinal measurement availability
# ==============================================================================

# 5.1 Summarize SOC and eKare availability by subject and week
availability_by_week <- img_ekare %>%
  group_by(SUBJECT_ID, week) %>%
  summarise(
    has_soc = any(HAS_SOC == 1, na.rm = TRUE),
    has_ekare = any(HAS_EKARE == 1, na.rm = TRUE),
    .groups = "drop"
  )

# 5.2 Matching status per subject-week, then merge healing
plot_data <- expand_grid(
  SUBJECT_ID = heal_data$SUBJECT_ID,
  week = availability_weeks
  ) %>%
  left_join(availability_by_week, by = c("SUBJECT_ID", "week")) %>%
  left_join(heal_data, by = "SUBJECT_ID") %>%
  mutate(
    has_soc = replace_na(has_soc, FALSE),
    has_ekare = replace_na(has_ekare, FALSE),
    match = case_when(
      has_soc & has_ekare ~ "Matched",
      !has_soc & has_ekare ~ "SOC missing",
      has_soc & !has_ekare ~ "eKare missing",
      TRUE ~ "Both missing"
    ),
    match = factor(match, levels = matching_levels),
    week = factor(week, levels = availability_weeks),
    heal = factor(heal, levels = healing_levels)
  )

# 5.3 Participant-level measurement availability
participant_availability <- plot_data %>%
  group_by(SUBJECT_ID) %>%
  summarise(
    has_any_soc   = any(has_soc),
    has_any_ekare = any(has_ekare),
    .groups = "drop"
  )

availability_summary <- participant_availability %>%
  summarise(
    total_n = n(),
    
    soc_n   = sum(has_any_soc),
    soc_pct = round(100 * mean(has_any_soc), 1),
    
    ekare_n   = sum(has_any_ekare),
    ekare_pct = round(100 * mean(has_any_ekare), 1)
  )

availability_summary
# # A tibble: 1 × 5
# total_n soc_n soc_pct ekare_n ekare_pct
# <int> <int>   <dbl>   <int>     <dbl>
#   1     728   715    98.2     304      41.8

# 5.4 Order participants by (healing status, SUBJECT_ID) and split into two panels
id_order <- heal_data %>%
  arrange(heal, SUBJECT_ID) %>%
  mutate(
    id_idx = row_number(),
    panel = ifelse(id_idx <= ceiling(max(id_idx)/2), "Left", "Right")
    ) %>%
  select(SUBJECT_ID, id_idx, panel)

plot_data_split <- plot_data %>% left_join(id_order, by = "SUBJECT_ID")

# 5.5 Define the panel plotting function
make_swimmer_panel <- function(df_panel, show_y_text = TRUE) {
  
  # Ensure stable y-order within each panel
  y_levels <- df_panel %>%
    distinct(SUBJECT_ID, id_idx) %>%
    arrange(desc(id_idx)) %>%
    pull(SUBJECT_ID)
  
  df_panel <- df_panel %>%
    mutate(SUBJECT_ID = factor(SUBJECT_ID, levels = y_levels))
  
  # (i) Swimmer tiles (match status)
  p1 <- df_panel %>%
    ggplot(aes(x = week, y = SUBJECT_ID)) +
    geom_tile(aes(fill = match)) +
    theme_bw() +
    xlab("") +
    scale_x_discrete(expand = c(0, 0),
                     labels = function(x) paste0("Week ", x)) +
    scale_y_discrete(expand = c(0, 0)) +
    theme(
      # legend.position = "none",
      panel.grid = element_blank(),
      axis.title.y = element_text(face = "bold", size = 14, color = "black"),
      axis.text.y  = if (show_y_text) element_text(size = 6, color = "black") else element_blank(),
      axis.ticks.y = if (show_y_text) element_line() else element_blank()
    ) +
    scale_fill_manual(
      name = "Matching Status",
      values = c(
        "Matched" = "deepskyblue2",
        "SOC missing" = "black",
        "eKare missing" = "orange",
        "Both missing" = "grey90"
      ),
      limits = matching_levels,
      breaks = matching_levels,
      drop = FALSE
    ) +
    labs(y = "Patient ID") #fill = "Matching Status",
  
  # (ii) Right-side healing status strip
  p2 <- df_panel %>%
    distinct(SUBJECT_ID, heal) %>%
    mutate(heal = factor(heal, levels = healing_levels)) %>%
    ggplot(aes(x = "Healing\nstatus", y = SUBJECT_ID)) +
    geom_point(aes(color = heal), size = 2) +
    theme_bw() +
    xlab("") +
    scale_x_discrete(expand = c(-0.5, -0.5)) +
    theme(
      # legend.position = "none",
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    ) +
    scale_color_manual(
      name   = "Healing status",
      values = c("Healer" = "green3", "Non-healer" = "red", "Missing" = "grey60"),
      limits = healing_levels,
      breaks = healing_levels,
      drop   = FALSE,
      guide = "none"
    ) +
    # scale_shape_manual(values = c("Healer" = 16, "Non-healer" = 16, "Missing" = 16)) +
    labs(y = "") # , color = "Healing status", shape = "Healing status"
  
  # (iii) Combine p1 + spacer + p2
  p1 + plot_spacer() + p2 +
    plot_layout(widths = c(18, 0.2, 2))
}

# 5.6 Build the left and right panels
p_left  <- make_swimmer_panel(filter(plot_data_split, panel == "Left"),  show_y_text = TRUE)
p_right <- make_swimmer_panel(filter(plot_data_split, panel == "Right"), show_y_text = TRUE) #+ guides(color = "none") 

# 5.7 Create the healing-status legend
legend_heal_df <- data.frame(
  x = 1:3, y = 1,
  heal = factor(c("Healer", "Non-healer", "Missing"), levels = healing_levels)
)
p_heal_legend <- ggplot(legend_heal_df, aes(x = x, y = y, color = heal)) +
  geom_point(size = 4) +
  scale_color_manual(
    name = "Healing status",
    values = c("Healer" = "green3", "Non-healer" = "red", "Missing" = "grey60"),
    limits = healing_levels,
    breaks = healing_levels,
    drop = FALSE
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(face = "bold", size = 24, color = "black"),
    legend.text  = element_text(face = "bold", size = 24, color = "black")
  ) +
  guides(color = guide_legend(nrow = 1, byrow = TRUE))

heal_legend_only <- cowplot::get_legend(p_heal_legend)

# 5.8 Combine the panels, legends, and annotations
p_final <- (p_left | p_right) +       # combine into left and right panels
  plot_layout(guides = "collect") +   # only one legend
  plot_annotation(
    title = "",
    caption = NULL
  ) &
  theme(
    # Global legend
    legend.position = "bottom",
    legend.box = "vertical",
    
    # Axis titles and tick labels (important for readability in multi-panel figures)
    axis.title.x = element_text(size = 22, face = "bold"),
    axis.title.y = element_text(size = 22, face = "bold"),
    
    # Figure title/subtitle/caption
    plot.title    = element_text(face = "bold", size = 28, color = "black"),
    plot.subtitle = element_text(size = 24, color = "black"),
    plot.caption  = element_text(size = 24, color = "black", hjust = 0),
    
    # Legend text
    legend.text  = element_text(face = "bold", size = 24, color = "black"),
    legend.title = element_text(face = "bold", size = 24, color = "black")
  ) &
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

p_final <- p_final / patchwork::wrap_elements(heal_legend_only) +
  plot_layout(heights = c(20, 1.2))

# 5.9 Save Figure 1
ggsave(
  filename = file.path(save_path, "Figure 1 - Swimmer Plot (Order by heal).pdf"),
  plot = p_final,
  width = 20,
  height = 24,
  units = "in"
)

# ==============================================================================
# 6. Figures 2 and S1: Longitudinal wound-size trajectories
# ==============================================================================

# 6.1 Define a helper function to prepare endpoint-specific long-format data
make_week_long <- function(df, soc_col, ekare_col,
                           week_levels = c(0, 4),
                           week_labels = c("Baseline", "Week 4"),
                           complete_only = TRUE
                           ) {
  # Step 0: Restrict analysis window to the desired weeks only
  df <- df %>% filter(week %in% week_levels)
  
  # Keep only participants who have both SOC and eKare measurements
  # at every week in week_levels (e.g., both week 0 and week 4)
  if (complete_only) {
    df <- df %>%
      group_by(SUBJECT_ID) %>%
      filter(n_distinct(week[HAS_SOC == 1 & HAS_EKARE == 1]) == length(week_levels)) %>%
      ungroup()
  }
  
  df %>%
    # Step 1: select useful columns
    select(SUBJECT_ID, week, heal, {{ soc_col }}, {{ ekare_col }}) %>%
    
    # Step 2: wide -> long format
    pivot_longer(
      cols = c({{ soc_col }}, {{ ekare_col }}),
      names_to = "Device",
      values_to = "value"
    ) %>%
    
    # Step 3: clean labels for plotting
    mutate(
      # Map column names to human-readable device labels
      Device = recode(
        Device,
        !!as_label(enquo(soc_col))   := "SOC",
        !!as_label(enquo(ekare_col)) := "eKare"
      ),
      
      # Turn numeric week into an ordered factor for the x-axis
      week = factor(week, levels = week_levels, labels = week_labels),
      
      # Ensure heal is treated as an ordered factor
      heal = factor(
        heal,
        levels = c("Non-healer", "Healer"),
        labels = c("Non-healer", "Healer")
      )
    )
}

# 6.2 Define a single-metric spaghetti-plot function
spaghetti_plot <- function(df, ylab = NULL, ylim = NULL) {
  p <- ggplot(
    df,
    aes(
      x = week,
      y = log1p(value),
      group = interaction(SUBJECT_ID, Device)
    )
  ) +
    geom_line(linetype = "dotted", alpha = 0.5) +
    geom_point(alpha = 0.9) +
    # Mean log1p-transformed wound size within each
    # healing-status-by-device panel.
    stat_summary(
      aes(group = Device),
      fun = function(x) mean(x, na.rm = TRUE),
      geom = "line",
      linewidth = 1,
      color = "#008B65FF"
    ) +
    facet_grid(heal ~ Device) +
    theme_bw() +
    labs(x = NULL, y = ylab) +
    theme(legend.position = "bottom")
  
  if (!is.null(ylim)) {
    p <- p + scale_y_continuous(limits = ylim)
  }
  return(p)
}

# 6.3 Define a wrapper to build the three-panel trajectory figure
make_spaghetti <- function(img_df, complete_only = TRUE,
                            week_levels = c(0, 4),
                            week_labels = c("Baseline", "Week 4")) {
  
  # Step 1: Construct tidy datasets for each wound metric
  len_week  <- make_week_long(img_df, MEAS_L, EK_L_CM,
                               week_levels = week_levels,
                               week_labels = week_labels,
                               complete_only = complete_only)
  
  wid_week  <- make_week_long(img_df, MEAS_W, EK_W_CM,
                               week_levels = week_levels,
                               week_labels = week_labels,
                               complete_only = complete_only)
  
  area_week <- make_week_long(img_df, WOUND_SIZE, EK_A_CM2,
                               week_levels = week_levels,
                               week_labels = week_labels,
                               complete_only = complete_only)
  
  # Compute global y-limits after log transform
  get_log_range <- function(df) {
    rng <- range(log1p(df$value), na.rm = TRUE)
    return(rng)
  }
  ylim_global <- range(
    get_log_range(len_week),
    get_log_range(wid_week),
    get_log_range(area_week),
    na.rm = TRUE
  )
  
  # Step 2: Generate spaghetti plots for each metric
  p_len  <- spaghetti_plot(len_week,  ylab = "log(1 + wound length)",   ylim = ylim_global)
  p_wid  <- spaghetti_plot(wid_week,  ylab = "log(1 + wound width)",    ylim = ylim_global)
  p_area <- spaghetti_plot(area_week, ylab = "log(1 + wound area )", ylim = ylim_global)
  
  # Step 3: Combine into one multi-panel figure
  final_fig <- p_len + p_wid + p_area +
    plot_annotation(
      tag_levels = "A",
      caption = NULL
    ) &
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      axis.title.x = element_text(size = 22, face = "bold"),
      axis.title.y = element_text(size = 22, face = "bold"),
      axis.text.x  = element_text(size = 20),
      axis.text.y  = element_text(size = 20),
      plot.title    = element_text(face = "bold", size = 28, color = "black"),
      plot.subtitle = element_text(size = 24, color = "black"),
      plot.caption  = element_text(size = 24, color = "black", hjust = 0),
      legend.text  = element_text(face = "bold", size = 24, color = "black"),
      legend.title = element_text(face = "bold", size = 24, color = "black"),
      strip.text = element_text(face = "bold", size = 24, color = "black")
    )
  
  # Step 4: Sample size (unique patients)
  n_id <- length(unique(len_week$SUBJECT_ID))
  
  list(fig = final_fig, n_id = n_id)
}

# 6.4 Restrict trajectory plots to participants with known healing status.
#   - heal ∈ {Healer, Non-healer} -> 524 participants
img_df <- img_ekare %>% filter(heal %in% c("Healer", "Non-healer")) 

# 6.5 Figure 2: Week-4 surrogate endpoint
complete_week4 <- make_spaghetti(img_df, complete_only = TRUE, 
                                 week_levels = c(0, 4),
                                 week_labels = c("Baseline", "Week 4"))
complete_week4$n_id # 103 participants

ggsave(
  filename = file.path(save_path, "Figure 2 - Week 4 Spaghetti Plot.pdf"),
  plot = complete_week4$fig,
  width = 24, height = 15, units = "in"
)

# 6.6 Figure S1: Week-8 surrogate endpoint
complete_week8 <- make_spaghetti(img_df, complete_only = TRUE, 
                                 week_levels = c(0, 8),
                                 week_labels = c("Baseline", "Week 8"))
complete_week8$n_id # 88 participants

ggsave(
  filename = file.path(save_path, "Figure S1 - Week 8 Spaghetti Plot.pdf"),
  plot = complete_week8$fig,
  width = 24, height = 15, units = "in"
)

