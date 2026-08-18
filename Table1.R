# ==============================================================================
# TABLE 1: PARTICIPANT CHARACTERISTICS AND MEASUREMENT AVAILABILITY
# ==============================================================================


# ==============================================================================
# 0. Packages
# ==============================================================================

library(haven)       # Import SAS datasets and format catalogs
library(dplyr)       # Data manipulation
library(tidyr)       # Data reshaping
library(table1)      # Generate Table 1
library(flextable)   # Format Table 1 for Word
library(officer)     # Create and save Word documents

# Fixed seed for reproducible Monte Carlo P values
seed <- 20260112
set.seed(seed)

# ==============================================================================
# 1. Paths and analysis constants
# ==============================================================================

# Directory containing the January 2026 DFC data
data_path <- file.path(
  "/Users/helenology/Library/CloudStorage/Dropbox-UniversityofMichigan",
  "Zeng Qianhan/DFC Song Distributions",
  "Data distribution 2026JAN20-wound image"
)

# Directory where the Word document will be saved.
# Replace getwd() with another directory when needed.
save_path <- getwd()

# Full path of the Table 1 Word document.
table1_docx_path <- file.path(save_path, "Table1.docx")

# Display order for healing-status columns
#
# Unicode superscript b is included directly in the Missing column heading.
table1_healing_levels <- c(
  "Healed",
  "Not healed",
  "Missingᵇ"
)


# ==============================================================================
# 2. Helper functions
# ==============================================================================

# Convert a SAS-labelled variable to its displayed labels.
# If the variable is already an ordinary R object, convert it to character.
to_label_character <- function(x) {
  if (
    inherits(x, "haven_labelled") ||
    inherits(x, "labelled")
  ) {
    as.character(
      haven::as_factor(
        x,
        levels = "labels"
      )
    )
  } else {
    as.character(x)
  }
}


# Convert a numeric or labelled numeric variable to ordinary numeric values.
# This also handles ordinary R factors containing numeric text.
to_numeric_value <- function(x) {
  if (is.factor(x)) {
    suppressWarnings(
      as.numeric(
        as.character(x)
      )
    )
  } else {
    as.numeric(x)
  }
}


# Return the mean when at least one value is observed;
# otherwise return NA rather than NaN.
mean_or_na <- function(x) {
  if (all(is.na(x))) {
    NA_real_
  } else {
    mean(
      x,
      na.rm = TRUE
    )
  }
}


# Check whether a categorical variable contains unexpected labels.
check_factor_levels <- function(x, allowed_levels, variable_name) {
  
  observed_levels <- unique(
    x[!is.na(x)]
  )
  
  unexpected_levels <- setdiff(
    observed_levels,
    allowed_levels
  )
  
  if (length(unexpected_levels) > 0) {
    stop(
      paste0(
        variable_name,
        " contains unexpected value(s): ",
        paste(
          unexpected_levels,
          collapse = ", "
        )
      )
    )
  }
}


# Extract a number following a keyword such as "visit" or "week".
extract_event_number <- function(x, keyword) {
  
  x <- tolower(
    as.character(x)
  )
  
  search_pattern <- paste0(
    keyword,
    "\\s*\\d+"
  )
  
  replacement_pattern <- paste0(
    ".*",
    keyword,
    "\\s*(\\d+).*"
  )
  
  matched <- !is.na(x) &
    grepl(
      search_pattern,
      x
    )
  
  result <- rep(
    NA_real_,
    length(x)
  )
  
  result[matched] <- suppressWarnings(
    as.numeric(
      sub(
        replacement_pattern,
        "\\1",
        x[matched]
      )
    )
  )
  
  result
}


# ==============================================================================
# 3. Import SAS datasets
# ==============================================================================

# SAS format catalog
format_file <- file.path(
  data_path,
  "SAS Formats",
  "formats.sas7bcat"
)


# Identify SAS datasets
sas_files <- list.files(
  path = data_path,
  pattern = "\\.sas7bdat$",
  full.names = TRUE,
  ignore.case = TRUE
)


# Read all SAS datasets using the associated format catalog
sas_list <- lapply(
  sas_files,
  function(sas_file) {
    haven::read_sas(
      data_file = sas_file,
      catalog_file = format_file
    )
  }
)


# Use lowercase source filenames as list names
names(sas_list) <- tolower(
  tools::file_path_sans_ext(
    basename(sas_files)
  )
)


# Participant-level dataset
adsl <- sas_list[["adsl"]]


# Participant-visit-level wound dataset
img_ekare_raw <- sas_list[["img_ekare"]]


# ==============================================================================
# 4. Restrict IMG_EKARE to post-debridement measurements
# ==============================================================================

# POST_DEBRID imported directly from SAS is normally numeric:
#
#   0 = No
#   1 = Yes
#
# The character branch is retained so that the script also works if the
# variable is subsequently imported from a CSV file.

img_ekare <- img_ekare_raw %>%
  filter(
    POST_DEBRID == 1
  )
  

# Initial dimensions after post-debridement restriction
dim(img_ekare)


# ==============================================================================
# 5. Define the source cohort
# ==============================================================================

patient_adsl <- unique(
  adsl$SUBJECT_ID
)

patient_img <- unique(
  img_ekare$SUBJECT_ID
)


# Participants present in ADSL but absent from IMG_EKARE
missing_in_img <- setdiff(
  patient_adsl,
  patient_img
)


# Participants present in IMG_EKARE but absent from ADSL
missing_in_adsl <- setdiff(
  patient_img,
  patient_adsl
)


# Display unmatched participants
missing_table <- bind_rows(
  tibble(
    Missing_Type = "in ADSL but not in IMG_EKARE",
    SUBJECT_ID = missing_in_img
  ),
  tibble(
    Missing_Type = "in IMG_EKARE but not in ADSL",
    SUBJECT_ID = missing_in_adsl
  )
)

print(missing_table)


# Display ADSL information for unmatched participants
if (nrow(missing_table) > 0) {
  print(
    adsl %>%
      filter(
        SUBJECT_ID %in% missing_table$SUBJECT_ID
      )
  )
}


# Retain participants represented in both datasets
analysis_subjects <- intersect(
  patient_adsl,
  patient_img
)

adsl <- adsl %>%
  filter(
    SUBJECT_ID %in% analysis_subjects
  )

img_ekare <- img_ekare %>%
  filter(
    SUBJECT_ID %in% analysis_subjects
  )


# Expected for the current manuscript dataset: 728
message(
  "Number of analysis participants: ",
  nrow(adsl)
)


# ==============================================================================
# 6. Create healing-status variable
# ==============================================================================

adsl <- adsl %>%
  mutate(
    healing_code = to_numeric_value(WH_V5),
    
    healing_group = case_when(
      healing_code == 1  ~ "Healed",
      healing_code == 0  ~ "Not healed",
      healing_code == -1 ~ "Missingᵇ",
      TRUE               ~ NA_character_
    ),
    
    healing_group = factor(
      healing_group,
      levels = table1_healing_levels
    )
  ) %>%
  select(
    -healing_code
  )


# Healing-status QC
print(
  table(
    adsl$healing_group,
    useNA = "ifany"
  )
)

# Expected:
#
#     Healed   Not healed   Missingᵇ
#        163          361         204


# ==============================================================================
# 7. Clean visit information in IMG_EKARE
# ==============================================================================

# 7.1 Build EVENT_NUM <-> EVENT_NAME mapping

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


# 7.2 Fill missing EVENT_NAME values using EVENT_NUM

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

# 4.2 Impute missing EVENT_NAME using EVENT_NUM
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

# 7.3 Extract visit and week numbers

img_ekare <- img_ekare %>%
  mutate(
    visit = extract_event_number(
      EVENT_NAME,
      keyword = "visit"
    ),
    
    week = extract_event_number(
      EVENT_NAME,
      keyword = "week"
    )
  )


# Visit-level QC
message(
  "Number of unique IMG_EKARE participants: ",
  dplyr::n_distinct(img_ekare$SUBJECT_ID)
)

message(
  "Number of post-debridement participant-visits: ",
  nrow(img_ekare)
)

# Expected:
#
# Participants: 728
# Visits:       2,266


print(
  img_ekare %>%
    count(
      week,
      name = "n_records"
    ) %>%
    arrange(week)
)


# ==============================================================================
# 8. Clean invalid baseline eKare measurements
# ==============================================================================

# Baseline wounds are open by study design.
#
# Therefore, a baseline eKare record is treated as invalid when any of
# length, width, or area is recorded as zero.

invalid_ekare_baseline <- with(
  img_ekare,
  !is.na(week) &
    week == 0 &
    (
      (!is.na(EK_L_CM)  & EK_L_CM  == 0) |
        (!is.na(EK_W_CM)  & EK_W_CM  == 0) |
        (!is.na(EK_A_CM2) & EK_A_CM2 == 0)
    )
)


message(
  "Number of invalid baseline eKare records: ",
  sum(
    invalid_ekare_baseline,
    na.rm = TRUE
  )
)


# Display affected records before replacing values
invalid_baseline_records <- img_ekare %>%
  filter(
    invalid_ekare_baseline
  ) %>%
  select(
    SUBJECT_ID,
    EVENT_NAME,
    week,
    EK_L_CM,
    EK_W_CM,
    EK_A_CM2,
    HAS_EKARE
  )

print(invalid_baseline_records)


# Replace all three eKare dimensions with missing values for affected records
img_ekare <- img_ekare %>%
  mutate(
    EK_L_CM = replace(
      EK_L_CM,
      invalid_ekare_baseline,
      NA_real_
    ),
    
    EK_W_CM = replace(
      EK_W_CM,
      invalid_ekare_baseline,
      NA_real_
    ),
    
    EK_A_CM2 = replace(
      EK_A_CM2,
      invalid_ekare_baseline,
      NA_real_
    )
  )


# ==============================================================================
# 9. Recalculate SOC and eKare availability indicators
# ==============================================================================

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


# Availability
print(
  img_ekare %>%
    summarise(
      total_records = n(),
      records_with_SOC = sum(
        HAS_SOC == 1,
        na.rm = TRUE
      ),
      records_with_eKare = sum(
        HAS_EKARE == 1,
        na.rm = TRUE
      )
    )
)


# ==============================================================================
# 10. Construct participant-level wound variables
# ==============================================================================

image_ekare_soc <- img_ekare %>%
  group_by(
    SUBJECT_ID
  ) %>%
  summarise(
    # Total number of post-debridement records
    n_visit = n(),
    
    # Number of records with complete eKare measurements
    n_ekare = sum(
      HAS_EKARE == 1,
      na.rm = TRUE
    ),
    
    # Number of records with complete SOC measurements
    n_SOC = sum(
      HAS_SOC == 1,
      na.rm = TRUE
    ),
    
    # Mean eKare wound area over available visits
    eka_cm2 = mean_or_na(
      EK_A_CM2
    ),
    
    # Mean SOC wound area over available visits
    wound_size = mean_or_na(
      WOUND_SIZE
    ),
    
    .groups = "drop"
  )


# ==============================================================================
# 11. Participant-level measurement availability
# ==============================================================================

availability_summary <- image_ekare_soc %>%
  summarise(
    total_n = n(),
    
    soc_n = sum(
      n_SOC > 0
    ),
    
    soc_pct = round(
      100 * mean(n_SOC > 0),
      digits = 1
    ),
    
    ekare_n = sum(
      n_ekare > 0
    ),
    
    ekare_pct = round(
      100 * mean(n_ekare > 0),
      digits = 1
    )
  )

print(availability_summary)

# Expected:
#
# total_n   = 728
# soc_n     = 715
# soc_pct   = 98.2
# ekare_n   = 304
# ekare_pct = 41.8


# ==============================================================================
# 12. Construct the final Table 1 dataset
# ==============================================================================

table1_data <- adsl %>%
  mutate(
    # Convert labelled numeric variables to ordinary numeric variables
    AGE = to_numeric_value(AGE),
    WOUND_DAYS_numeric = to_numeric_value(WOUND_DAYS),
    
    # Convert the stored sign convention to positive wound duration
    WOUND_WEEKS = ceiling(
      (-WOUND_DAYS_numeric) / 7
    ),
    
    # Prevent "-0.0" from appearing in the table
    WOUND_WEEKS = if_else(
      !is.na(WOUND_WEEKS) &
        WOUND_WEEKS == 0,
      0,
      WOUND_WEEKS
    ),
    
    # Convert SAS-labelled categorical values to displayed text
    AGECAT_character = trimws(
      to_label_character(AGECAT)
    ),
    
    SEX_character = trimws(
      to_label_character(SEX)
    ),
    
    ETHNICITY_character = trimws(
      to_label_character(ETHNICITY)
    ),
    
    RACE_character = trimws(
      to_label_character(RACE)
    )
  ) %>%
  left_join(
    image_ekare_soc,
    by = "SUBJECT_ID"
  )


# ------------------------------------------------------------------------------
# 12.1 Harmonize category wording with the manuscript
# ------------------------------------------------------------------------------

table1_data <- table1_data %>%
  mutate(
    ETHNICITY_character = recode(
      ETHNICITY_character,
      "Hispanic or Latino/a/x" = "Hispanic or Latino",
      "Non-Hispanic or Latino/a/x" = "Not Hispanic or Latino",
      "Unknown or Not Reported" = "Unknown or not reported"
    )
  )

# ------------------------------------------------------------------------------
# 12.2 Define category display order
# ------------------------------------------------------------------------------

age_group_levels <- c(
  "18 to 34 years",
  "35 to 54 years",
  "55 to 74 years",
  "75 years or older"
)

sex_levels <- c(
  "Female",
  "Male"
)

ethnicity_levels <- c(
  "Hispanic or Latino",
  "Not Hispanic or Latino",
  "Unknown or not reported"
)

race_levels <- c(
  "American Indian or Alaska Native",
  "Asian",
  "Black or African American",
  "More than one race",
  "Native Hawaiian or Other Pacific Islander",
  "White",
  "Unknown or not reported"
)


# Stop rather than silently converting an unexpected category to missing
check_factor_levels(
  table1_data$AGECAT_character,
  allowed_levels = c(
    "<18 years",
    age_group_levels
  ),
  variable_name = "AGECAT"
)

check_factor_levels(
  table1_data$SEX_character,
  allowed_levels = sex_levels,
  variable_name = "SEX"
)

check_factor_levels(
  table1_data$ETHNICITY_character,
  allowed_levels = ethnicity_levels,
  variable_name = "ETHNICITY"
)

check_factor_levels(
  table1_data$RACE_character,
  allowed_levels = race_levels,
  variable_name = "RACE"
)


# Convert the cleaned character variables to ordered factors
table1_data <- table1_data %>%
  mutate(
    AGECAT = factor(
      AGECAT_character,
      levels = age_group_levels
    ),
    
    SEX = factor(
      SEX_character,
      levels = sex_levels
    ),
    
    ETHNICITY = factor(
      ETHNICITY_character,
      levels = ethnicity_levels
    ),
    
    RACE = factor(
      RACE_character,
      levels = race_levels
    )
  ) %>%
  select(
    -WOUND_DAYS_numeric,
    -AGECAT_character,
    -SEX_character,
    -ETHNICITY_character,
    -RACE_character
  )


# Final dataset checks
message(
  "Number of rows in table1_data: ",
  nrow(table1_data)
)

print(
  table(
    table1_data$healing_group,
    useNA = "ifany"
  )
)


# ==============================================================================
# 13. Table rendering functions
# ==============================================================================

# Replace exact zero, including negative zero, with ordinary positive zero
clean_zero <- function(x) {
  ifelse(
    !is.na(x) &
      x == 0,
    0,
    x
  )
}


# ------------------------------------------------------------------------------
# 13.1 Table-cell renderers
# ------------------------------------------------------------------------------

# The latest manuscript displays N only for wound duration and the two
# wound-area variables. A separate Missing row is displayed only for wound
# duration. Age and the three measurement-count variables display summary
# statistics without an N row.
continuous_variables_with_n <- c(
  "WOUND_WEEKS",
  "wound_size",
  "eka_cm2"
)

continuous_variables_with_missing_row <- c(
  "WOUND_WEEKS"
)


# Render a continuous variable using one decimal place throughout.
render_cont <- function(x, show_n = FALSE) {
  
  s <- table1::stats.default(x)
  
  mean_value <- clean_zero(
    s$MEAN
  )
  
  sd_value <- clean_zero(
    s$SD
  )
  
  median_value <- clean_zero(
    s$MEDIAN
  )
  
  min_value <- clean_zero(
    s$MIN
  )
  
  max_value <- clean_zero(
    s$MAX
  )
  
  c(
    "",
    
    if (show_n) {
      c(
        "N" = as.character(s$N)
      )
    } else {
      NULL
    },
    
    "Mean (SD)" = sprintf(
      "%.1f (%.1f)",
      mean_value,
      sd_value
    ),
    
    "Median" = sprintf(
      "%.1f",
      median_value
    ),
    
    "Min, Max" = sprintf(
      "%.1f, %.1f",
      min_value,
      max_value
    )
  )
}


# Render all Table 1 variables using the row structure shown in the manuscript.
# Categorical percentages use non-missing observations as the denominator.
render_table1 <- function(
  x,
  name,
  missing = any(is.na(x)),
  ...
) {
  
  if (
    is.numeric(x) &&
    !is.factor(x)
  ) {
    rendered <- render_cont(
      x,
      show_n = name %in% continuous_variables_with_n
    )
  } else {
    rendered <- table1::render.categorical.default(
      x,
      na.is.category = FALSE
    )
  }
  
  if (
    isTRUE(missing) &&
    name %in% continuous_variables_with_missing_row
  ) {
    rendered <- c(
      rendered,
      table1::render.missing.default(x)
    )
  }
  
  rendered
}


# ------------------------------------------------------------------------------
# 13.2 P-value function
# ------------------------------------------------------------------------------

# P values compare only Healed versus Not healed.
#
# Missing healing-status participants and the Overall column are excluded.
#
# Continuous variables:
#   Welch's two-sample t-test
#
# Categorical variables:
#   Chi-square test with Monte Carlo simulation

pvalue <- function(x, ...) {
  
  # Remove Overall and Missing healing-status columns
  if (!is.null(names(x))) {
    x <- x[
      !names(x) %in% c(
        "Overall",
        "Missing",
        "Missingᵇ"
      )
    ]
  }
  
  
  # Exactly two groups are required:
  # Healed and Not healed
  if (length(x) != 2) {
    return(
      c("", "")
    )
  }
  
  
  # Determine variable type before combining strata
  is_continuous <- is.numeric(x[[1]]) &&
    !is.factor(x[[1]])
  
  
  y <- do.call(
    c,
    x
  )
  
  g <- factor(
    rep(
      seq_along(x),
      times = lengths(x)
    )
  )
  
  
  # Exclude variable-specific missing observations
  keep <- !is.na(y) &
    !is.na(g)
  
  y <- y[keep]
  
  g <- droplevels(
    g[keep]
  )
  
  
  p <- NA_real_
  
  
  # Welch's t-test for continuous variables
  if (is_continuous) {
    
    if (
      length(y) > 0 &&
      nlevels(g) == 2
    ) {
      p <- tryCatch(
        stats::t.test(
          y ~ g
        )$p.value,
        error = function(e) {
          NA_real_
        }
      )
    }
    
  } else {
    
    # Chi-square test with Monte Carlo simulation
    y <- droplevels(
      as.factor(y)
    )
    
    contingency_table <- table(
      y,
      g
    )
    
    
    # Remove empty rows and columns
    contingency_table <- contingency_table[
      rowSums(contingency_table) > 0,
      colSums(contingency_table) > 0,
      drop = FALSE
    ]
    
    
    if (
      nrow(contingency_table) > 1 &&
      ncol(contingency_table) == 2
    ) {
      p <- tryCatch(
        suppressWarnings(
          stats::chisq.test(
            contingency_table,
            simulate.p.value = TRUE,
            B = 2000
          )$p.value
        ),
        error = function(e) {
          NA_real_
        }
      )
    }
  }
  
  
  # Format P values
  p_str <- if (is.na(p)) {
    
    ""
    
  } else if (p < 0.01) {
    
    "<0.01"
    
  } else {
    
    sprintf(
      "%.2f",
      p
    )
  }
  
  
  # IMPORTANT:
  #
  # Putting p_str first places the P value on the variable-label row:
  #
  #   Age (years)                    p value
  #       N
  #       Mean (SD)
  #
  # rather than placing it beside N.
  c(
    p_str,
    ""
  )
}


# ==============================================================================
# 14. Variable labels
# ==============================================================================

label(table1_data$AGE) <-
  "Age (years)"

label(table1_data$AGECAT) <-
  "Age group"

label(table1_data$SEX) <-
  "Sex"

label(table1_data$ETHNICITY) <-
  "Ethnicity"

label(table1_data$RACE) <-
  "Race"

label(table1_data$WOUND_WEEKS) <-
  "Wound duration, weeks"

label(table1_data$n_visit) <-
  "Number of visits"

label(table1_data$n_ekare) <-
  "Number of eKare measurements"

label(table1_data$n_SOC) <-
  "Number of SOC measurements"

label(table1_data$wound_size) <-
  "SOC wound area (cm²)"

label(table1_data$eka_cm2) <-
  "eKare wound area (cm²)"


# ==============================================================================
# 15. Generate Table 1
# ==============================================================================

# Reset the seed immediately before generating the table so that the
# Monte Carlo P values are reproducible.
set.seed(20260112)


table1_final <- table1::table1(
  ~ AGE +
    AGECAT +
    SEX +
    ETHNICITY +
    RACE +
    WOUND_WEEKS +
    n_visit +
    n_ekare +
    n_SOC +
    wound_size +
    eka_cm2
  | healing_group,
  
  data = table1_data,
  
  render = render_table1,
  
  extra.col = list(
    `P valueᵃ` = pvalue
  ),
  
  rowlabelhead = "Characteristic",
  
  overall = "Overall",
  
  droplevels = TRUE
)


# Display Table 1 in R/RStudio
table1_final


# ==============================================================================
# 16. Convert Table 1 to flextable
# ==============================================================================

ft_table1 <- table1::t1flex(
  table1_final
)


# The expected table has six columns:
#
# 1. Characteristic
# 2. Healed
# 3. Not healed
# 4. Missing
# 5. Overall
# 6. P value

if (flextable::ncol_keys(ft_table1) != 6) {
  stop(
    paste0(
      "Unexpected number of flextable columns: ",
      flextable::ncol_keys(ft_table1),
      ". Expected 6 columns."
    )
  )
}


# ==============================================================================
# 17. Format Table 1 for Word
# ==============================================================================

# Do not use autofit().
#
# A fixed layout allows the specified column widths to control the total
# width of the table.

ft_table1 <- ft_table1 %>%
  
  flextable::set_table_properties(
    layout = "fixed",
    align = "center",
    opts_word = list(
      split = FALSE,
      keep_with_next = FALSE,
      repeat_headers = TRUE
    ),
    word_title = paste0(
      "Table 1 Participant characteristics and measurement availability ",
      "according to week-12 healing status."
    ),
    word_description = paste0(
      "Participant characteristics and SOC and eKare measurement ",
      "availability by week-12 healing status."
    )
  ) %>%
  
  # Times New Roman throughout
  flextable::font(
    fontname = "Times New Roman",
    part = "all"
  ) %>%
  
  # Compact manuscript font size
  flextable::fontsize(
    size = 9,
    part = "all"
  ) %>%
  
  # Keep N and other statistical labels in roman type
  flextable::italic(
    italic = FALSE,
    part = "all"
  ) %>%
  
  # Reduce excess white space
  flextable::padding(
    padding = 1.5,
    part = "all"
  ) %>%
  
  # Left-align row labels
  flextable::align(
    j = 1,
    align = "left",
    part = "all"
  ) %>%
  
  # Center numerical columns
  flextable::align(
    j = 2:6,
    align = "center",
    part = "all"
  ) %>%
  
  flextable::valign(
    valign = "center",
    part = "all"
  )


# Fixed column widths, in inches
#
# Total width:
#   2.3 + (0.90 × 4) + 0.5 = 6.40 inches

ft_table1 <- flextable::width(
  ft_table1,
  j = 1,
  width = 2.3
)

ft_table1 <- flextable::width(
  ft_table1,
  j = 2:5,
  width = 0.90
)

ft_table1 <- flextable::width(
  ft_table1,
  j = 6,
  width = 0.5
)


# Make only the letter P italic in the final column heading.
# The P-value numbers themselves remain non-italic.
ft_table1 <- flextable::compose(
  ft_table1,
  i = 1,
  j = 6,
  part = "header",
  value = flextable::as_paragraph(
    flextable::as_i("P"),
    flextable::as_chunk(" value"),
    flextable::as_sup("a")
  )
)


# Display formatted flextable in RStudio
ft_table1


# ==============================================================================
# 18. Create the Word document
# ==============================================================================

doc <- officer::read_docx()


# Text formatting properties
title_number_style <- officer::fp_text_lite(
  font.family = "Times New Roman",
  font.size = 10,
  bold = TRUE
)

title_text_style <- officer::fp_text_lite(
  font.family = "Times New Roman",
  font.size = 10
)

note_label_style <- officer::fp_text_lite(
  font.family = "Times New Roman",
  font.size = 8.5,
  bold = TRUE
)

note_text_style <- officer::fp_text_lite(
  font.family = "Times New Roman",
  font.size = 8.5
)

note_italic_style <- officer::fp_text_lite(
  font.family = "Times New Roman",
  font.size = 8.5,
  italic = TRUE
)

superscript_style <- officer::fp_text_lite(
  font.family = "Times New Roman",
  font.size = 7.5,
  vertical.align = "superscript"
)


# ------------------------------------------------------------------------------
# 18.1 Add table title above the table
# ------------------------------------------------------------------------------

doc <- officer::body_add_fpar(
  doc,
  value = officer::fpar(
    officer::ftext(
      "Table 1 ",
      prop = title_number_style
    ),
    
    officer::ftext(
      paste0(
        "Participant characteristics and measurement availability ",
        "according to week-12 healing status."
      ),
      prop = title_text_style
    ),
    
    fp_p = officer::fp_par(
      text.align = "left",
      padding.bottom = 4
    )
  )
)


# ------------------------------------------------------------------------------
# 18.2 Add the flextable
# ------------------------------------------------------------------------------

doc <- flextable::body_add_flextable(
  doc,
  value = ft_table1,
  align = "center"
)


# ------------------------------------------------------------------------------
# 18.3 Add general table note below the table
# ------------------------------------------------------------------------------

doc <- officer::body_add_fpar(
  doc,
  value = officer::fpar(
    officer::ftext(
      "Note: ",
      prop = note_label_style
    ),
    
    officer::ftext(
      paste0(
        "Values are presented as n (%) unless otherwise indicated. ",
        "Percentages are calculated within columns using non-missing ",
        "observations as the denominator."
      ),
      prop = note_text_style
    ),
    
    fp_p = officer::fp_par(
      text.align = "left",
      padding.top = 4,
      padding.bottom = 1
    )
  )
)


# ------------------------------------------------------------------------------
# 18.4 Add footnote a below the table
# ------------------------------------------------------------------------------

doc <- officer::body_add_fpar(
  doc,
  value = officer::fpar(
    officer::ftext(
      "a",
      prop = superscript_style
    ),
    
    officer::ftext(
      " ",
      prop = note_text_style
    ),
    
    # Italicize only the letter P, as in the manuscript.
    officer::ftext(
      "P",
      prop = note_italic_style
    ),
    
    officer::ftext(
      paste0(
        " values compare healed and not-healed participants. For continuous ",
        "variables, Welch’s two-sample t-test was used to test differences ",
        "in means; for categorical variables, the chi-square test with Monte ",
        "Carlo simulation was used to test differences in distributions. ",
        "Participants with missing week-12 healing status and variable-specific ",
        "missing values were excluded from these comparisons."
      ),
      prop = note_text_style
    ),
    
    fp_p = officer::fp_par(
      text.align = "left",
      padding.bottom = 1
    )
  )
)


# ------------------------------------------------------------------------------
# 18.5 Add footnote b below the table
# ------------------------------------------------------------------------------

doc <- officer::body_add_fpar(
  doc,
  value = officer::fpar(
    officer::ftext(
      "b",
      prop = superscript_style
    ),
    
    officer::ftext(
      paste0(
        " Missing denotes participants with missing healing-status outcome ",
        "at week 12."
      ),
      prop = note_text_style
    ),
    
    fp_p = officer::fp_par(
      text.align = "left"
    )
  )
)


# ==============================================================================
# 19. Set portrait page size and margins
# ==============================================================================

page_properties <- officer::prop_section(
  page_size = officer::page_size(
    orient = "portrait"
  ),
  
  page_margins = officer::page_mar(
    top = 0.65,
    bottom = 0.65,
    left = 0.65,
    right = 0.65,
    header = 0.30,
    footer = 0.30
  ),
  
  type = "continuous"
)


# Apply section settings after all content has been added
doc <- officer::body_set_default_section(
  doc,
  value = page_properties
)


# ==============================================================================
# 20. Save Table 1 as a Word document
# ==============================================================================

print(
  doc,
  target = table1_docx_path
)


message(
  "Table 1 was saved to: ",
  normalizePath(
    table1_docx_path,
    mustWork = FALSE
  )
)
