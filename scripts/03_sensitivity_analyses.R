#!/usr/bin/env Rscript

source("scripts/00_config_template.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(survival)
  library(cmprsk)
  library(cobalt)
  library(tableone)
  library(survey)
  library(splines)
})

set.seed(SEED)

dat <- readRDS(file.path(DERIVED_DIR, "dat_analysis.rds"))
d_core <- readRDS(file.path(DERIVED_DIR, "dat_core_complete_case.rds"))
d_psm <- readRDS(file.path(DERIVED_DIR, "psm_matched_data.rds"))
psm <- readRDS(file.path(DERIVED_DIR, "psm_object.rds"))

fmt_p <- function(p) {
  if (length(p) != 1 || is.na(p) || !is.finite(p)) return("NA")
  if (p < 0.001) return("<0.001")
  sprintf("%.3g", p)
}

# Love plot
p_love <- cobalt::love.plot(
  cobalt::bal.tab(psm, un = TRUE, disp.means = FALSE),
  abs = TRUE, stat = "mean.diffs", thresholds = c(m = 0.1),
  var.order = "unadjusted", sample.names = c("Unmatched", "Matched")
)
ggsave(file.path(SENS_DIR, "LovePlot_PSM.pdf"), p_love, width = 7, height = 4.5)

# Event/follow-up summary
events_followup_table <- function(d) {
  d %>%
    group_by(LNgrp15, ACT_bin) %>%
    summarise(
      N = n(),
      cancer_death = sum(cr_event == 1),
      other_death  = sum(cr_event == 2),
      censored     = sum(cr_event == 0),
      med_fu_m     = median(surv_m),
      q1_fu_m      = quantile(surv_m, 0.25),
      q3_fu_m      = quantile(surv_m, 0.75),
      .groups = "drop"
    )
}

utils::write.csv(events_followup_table(dat), file.path(SENS_DIR, "EventFollowup_prePSM.csv"), row.names = FALSE)
utils::write.csv(events_followup_table(d_psm), file.path(SENS_DIR, "EventFollowup_postPSM.csv"), row.names = FALSE)

# IPTW weighted Cox / CSS cause-specific Cox
ps_model <- glm(stats::as.formula(paste0("ACT_bin ~ ", paste(ADJ_COVARS[ADJ_COVARS %in% names(d_core)], collapse = " + "))),
                family = binomial(), data = d_core)
ps <- stats::predict(ps_model, type = "response")
tx <- as.integer(d_core$ACT_bin == "ACT")
p_treat <- mean(tx == 1)
wt <- ifelse(tx == 1, p_treat / ps, (1 - p_treat) / (1 - ps))
q <- quantile(wt, probs = c(0.01, 0.99), na.rm = TRUE)
wt <- pmin(pmax(wt, q[1]), q[2])
d_core$wt <- wt

fml_int <- stats::as.formula(paste0("survival::Surv(surv_m, os_event) ~ ACT_bin * LNgrp15 + ", paste(ADJ_COVARS[ADJ_COVARS %in% names(d_core)], collapse = " + ")))
os_iptw <- survival::coxph(fml_int, data = d_core, weights = wt, robust = TRUE)
saveRDS(summary(os_iptw), file.path(SENS_DIR, "IPTW_OS_summary.rds"))

# Cancer-specific cause-specific Cox for weighted sensitivity analysis
d_core$event1 <- as.integer(d_core$cr_event == 1)
css_iptw <- survival::coxph(stats::update(fml_int, survival::Surv(surv_m, event1) ~ .), data = d_core, weights = wt, robust = TRUE)
saveRDS(summary(css_iptw), file.path(SENS_DIR, "IPTW_CSS_summary.rds"))

# LN continuous spline (OS)
cox_spline <- survival::coxph(
  stats::as.formula(paste0("survival::Surv(surv_m, os_event) ~ ACT_bin + splines::ns(ln_exam_valid, df = 4) + ", paste(ADJ_COVARS[ADJ_COVARS %in% names(d_core)], collapse = " + "))),
  data = d_core
)
saveRDS(summary(cox_spline), file.path(SENS_DIR, "LNcontinuous_spline_OS_Cox_summary.rds"))

# Low-risk exclusion (example definition aligned with manuscript logic)
low_risk <- with(d_core, stage %in% c("IA", "IB") | (T_grp %in% c("T1", "T2") & N_grp == "N0"))
d_lr <- droplevels(d_core[!low_risk, , drop = FALSE])

os_lr <- survival::coxph(stats::as.formula("survival::Surv(surv_m, os_event) ~ ACT_bin * LNgrp15 + age + sex + race + grade + stage + T_grp + N_grp + dx_year + site"), data = d_lr)
d_lr$event1 <- as.integer(d_lr$cr_event == 1)
css_lr <- survival::coxph(stats::as.formula("survival::Surv(surv_m, event1) ~ ACT_bin * LNgrp15 + age + sex + race + grade + stage + T_grp + N_grp + dx_year + site"), data = d_lr)
saveRDS(summary(os_lr), file.path(SENS_DIR, "LowRiskExclusion_OS_summary.rds"))
saveRDS(summary(css_lr), file.path(SENS_DIR, "LowRiskExclusion_CSS_summary.rds"))

# Landmark analyses (3 and 6 months)
run_landmark <- function(d, landmark_m, tag) {
  d2 <- d %>% filter(surv_m >= landmark_m)
  d2$event1 <- as.integer(d2$cr_event == 1)
  fit <- survival::coxph(stats::as.formula("survival::Surv(surv_m, event1) ~ ACT_bin * LNgrp15 + age + sex + race + grade + stage + T_grp + N_grp + dx_year + site"), data = d2)
  saveRDS(summary(fit), file.path(SENS_DIR, paste0("Landmark_", tag, "_", landmark_m, "m_CSS_summary.rds")))
}
run_landmark(d_core, 3, "overall")
run_landmark(d_core, 6, "overall")

message("Sensitivity analyses complete.")
