# ------------------------------
# Project configuration template
# Copy/edit before running scripts
# ------------------------------

PROJECT_ROOT <- normalizePath(".", winslash = "/", mustWork = FALSE)
RAW_DATA_DIR <- file.path(PROJECT_ROOT, "data_raw")
OUTPUT_DIR   <- file.path(PROJECT_ROOT, "outputs")
DERIVED_DIR  <- file.path(OUTPUT_DIR, "derived")
FIG_DIR      <- file.path(OUTPUT_DIR, "figures")
TAB_DIR      <- file.path(OUTPUT_DIR, "tables")
SENS_DIR     <- file.path(OUTPUT_DIR, "sensitivity")

SEER_CSV     <- file.path(RAW_DATA_DIR, "export.csv")
SEED         <- 20250105

ADJ_COVARS <- c("age", "sex", "race", "grade", "stage", "T_grp", "N_grp", "dx_year", "site")

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DERIVED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SENS_DIR, recursive = TRUE, showWarnings = FALSE)
