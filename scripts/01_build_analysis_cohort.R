#!/usr/bin/env Rscript

source("scripts/00_config_template.R")

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

set.seed(SEED)
options(stringsAsFactors = FALSE)

if (!file.exists(SEER_CSV)) {
  stop("SEER CSV not found: ", SEER_CSV)
}

message("Reading: ", SEER_CSV)
dat0 <- data.table::fread(SEER_CSV, data.table = FALSE, encoding = "UTF-8")

# Build a single analysis dataset used by downstream scripts
# Exposure = ACT (SEER chemotherapy recode Yes vs No/Unknown)
# Outcome = OS and competing-risk cancer-specific death

dat <- dat0 %>%
  dplyr::transmute(
    surv_m_raw   = `Survival months`,
    vital_raw    = `Vital status recode (study cutoff used)`,
    cs_raw       = `SEER cause-specific death classification`,
    other_raw    = `SEER other cause of death classification`,
    dx_year_raw  = `Year of diagnosis`,
    ln_exam_raw  = `Regional nodes examined (1988+)`,
    ln_pos_raw   = `Regional nodes positive (1988+)`,
    chemo_raw    = `Chemotherapy recode (yes, no/unk)`,
    surg_raw     = `RX Summ--Surg Prim Site (1998+)`,
    T_raw        = `Derived AJCC T, 7th ed (2010-2015)`,
    N_raw        = `Derived AJCC N, 7th ed (2010-2015)`,
    stage_raw    = `Derived AJCC Stage Group, 7th ed (2010-2015)`,
    grade_raw    = `Grade Recode (thru 2017)`,
    age_raw      = `Age recode with <1 year olds and 90+`,
    sex_raw      = `Sex`,
    race_raw     = `Race recode (White, Black, Other)`,
    site_raw     = `Primary Site - labeled`
  ) %>%
  dplyr::mutate(
    surv_m  = suppressWarnings(as.numeric(surv_m_raw)),
    dx_year = suppressWarnings(as.integer(dx_year_raw)),
    ln_exam = suppressWarnings(as.integer(ln_exam_raw)),
    ln_pos  = suppressWarnings(as.integer(ln_pos_raw)),
    surg    = suppressWarnings(as.integer(surg_raw)),
    ln_exam_valid = dplyr::case_when(
      is.na(ln_exam) ~ NA_integer_,
      ln_exam %in% c(98L, 99L) ~ NA_integer_,
      TRUE ~ ln_exam
    ),
    ACT_group = dplyr::case_when(
      chemo_raw == "Yes" ~ "ACT",
      chemo_raw == "No/Unknown" ~ "No_ACT",
      TRUE ~ NA_character_
    ),
    ACT_bin = factor(ACT_group, levels = c("No_ACT", "ACT")),
    is_cancer_death = (cs_raw == "Dead (attributable to this cancer dx)"),
    is_other_death  = (other_raw == "Dead (attributable to causes other than this cancer dx)"),
    cr_event = dplyr::case_when(
      is_cancer_death ~ 1L,
      is_other_death  ~ 2L,
      vital_raw == "Alive" ~ 0L,
      TRUE ~ NA_integer_
    ),
    os_event = dplyr::case_when(
      grepl("^Dead", vital_raw, ignore.case = TRUE) ~ 1L,
      vital_raw == "Alive" ~ 0L,
      TRUE ~ NA_integer_
    ),
    LNgrp15 = factor(ifelse(ln_exam_valid >= 15, ">=15", "<15"), levels = c("<15", ">=15")),
    T_grp = factor(dplyr::case_when(
      grepl("^T1", T_raw) ~ "T1",
      grepl("^T2", T_raw) ~ "T2",
      grepl("^T3", T_raw) ~ "T3",
      grepl("^T4", T_raw) ~ "T4",
      TRUE ~ NA_character_
    ), levels = c("T1", "T2", "T3", "T4")),
    N_grp = factor(dplyr::case_when(
      grepl("^N0", N_raw) ~ "N0",
      grepl("^N1", N_raw) ~ "N1",
      grepl("^N2", N_raw) ~ "N2",
      grepl("^N3", N_raw) ~ "N3",
      TRUE ~ NA_character_
    ), levels = c("N0", "N1", "N2", "N3")),
    age   = factor(age_raw),
    sex   = factor(sex_raw),
    race  = factor(race_raw),
    grade = factor(grade_raw),
    stage = factor(stage_raw),
    site  = factor(site_raw)
  ) %>%
  dplyr::filter(!is.na(surv_m), surv_m > 0) %>%
  dplyr::filter(!is.na(ln_exam_valid), ln_exam_valid >= 1, ln_exam_valid <= 90) %>%
  dplyr::filter(!is.na(cr_event), cr_event %in% c(0L, 1L, 2L)) %>%
  dplyr::filter(!is.na(ACT_group), ACT_group %in% c("No_ACT", "ACT")) %>%
  dplyr::filter(!(surg %in% c(0L, 99L))) %>%
  droplevels()

# Adjusted complete-case dataset
d_core <- dat[, unique(c("surv_m", "os_event", "cr_event", "ACT_bin", "ACT_group", "LNgrp15", "ln_exam_valid", ADJ_COVARS)), drop = FALSE]
d_core <- d_core[stats::complete.cases(d_core), , drop = FALSE]
d_core <- droplevels(d_core)

saveRDS(dat, file.path(DERIVED_DIR, "dat_analysis.rds"))
saveRDS(d_core, file.path(DERIVED_DIR, "dat_core_complete_case.rds"))

message("Saved:\n- ", file.path(DERIVED_DIR, "dat_analysis.rds"), "\n- ", file.path(DERIVED_DIR, "dat_core_complete_case.rds"))
message("Analysis cohort N = ", nrow(dat))
print(table(dat$ACT_group, useNA = "ifany"))
print(table(dat$LNgrp15, useNA = "ifany"))
print(table(dat$cr_event, useNA = "ifany"))
