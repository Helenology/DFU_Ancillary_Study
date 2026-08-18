# DFU Ancillary Study

R code and manuscript figures for the diabetic foot ulcer (DFU) ancillary study. The analyses compare post-debridement wound measurements from standard of care (SOC) and eKare, using week-12 healing status as the outcome.

## Repository contents

```text
DFU_Ancillary_Study/
├── 1-descriptive statistics.R  # Data import, cleaning, availability, and trajectory figures
├── 2-complete analysis.R       # Predictive models and ROC-comparison figures
├── 3-mice imputation analysis.R # Multiple-imputation ROC analyses
├── Table1.R                     # Participant-characteristics and availability table
├── figures/                    # Generated figures
└── README.md
```

## Run the analysis

Update `data_path` in the R scripts to an authorized directory containing `adsl`, `img_ekare`, and `SAS Formats/formats.sas7bcat`.

Run these scripts in the same R session:

1. `1-descriptive statistics.R` - data preparation; Figures 1, 2, and S1.
2. `2-complete analysis.R` - complete-case logistic-regression and random-forest ROC analyses; Figures 3 and S2.
3. `3-mice imputation analysis.R` - multiple-imputation sensitivity analysis; Figures S3 and S4 plus `sample_size_by_min_visit_and_imp.csv`.

Run `Table1.R` separately to create `Table1.docx` in the working directory.

## Requirements

```r
install.packages(c(
  "haven", "dplyr", "tidyr", "ggplot2", "patchwork", "cowplot",
  "caret", "pROC", "ggsci", "ranger", "missForest", "mice",
  "table1", "flextable", "officer"
))
```

## Outputs

- Figures 1, 2, and S1: measurement availability and wound trajectories.
- Figures 3 and S2: complete-case ROC comparisons for SOC versus eKare.
- Figures S3 and S4: multiple-imputation ROC comparisons.
- `Table1.docx`: participant characteristics and measurement availability by week-12 healing status.


