#!/usr/bin/env Rscript

source("scripts/00_config_template.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cmprsk)
  library(survival)
  library(MatchIt)
})

set.seed(SEED)

safe_factor <- function(x, levels = NULL) {
  if (is.null(levels)) return(as.factor(x))
  factor(x, levels = levels)
}

fmt_p <- function(p) {
  if (length(p) != 1 || is.na(p) || !is.finite(p)) return("p=NA")
  if (p < 0.001) return("p<0.001")
  sprintf("p=%.3g", p)
}

wald_p_1d <- function(beta, var) {
  if (is.na(beta) || is.na(var) || !is.finite(var) || var <= 0) return(NA_real_)
  z <- beta / sqrt(var)
  2 * stats::pnorm(-abs(z))
}

fit_fg_interaction_safe <- function(d, adj_rhs = NULL) {
  need0 <- c("surv_m", "cr_event", "ACT_bin", "LNgrp15")
  d2 <- d
  if (!is.null(adj_rhs) && nchar(adj_rhs) > 0) {
    v <- all.vars(stats::as.formula(paste0("~", adj_rhs)))
    v <- v[v %in% names(d2)]
    need <- unique(c(need0, v))
  } else {
    need <- need0
  }
  d2 <- d2[stats::complete.cases(d2[, need, drop = FALSE]), , drop = FALSE]
  d2$ACT_bin <- safe_factor(d2$ACT_bin, c("No_ACT", "ACT"))
  d2$LNgrp15 <- safe_factor(d2$LNgrp15, c("<15", ">=15"))

  rhs <- if (!is.null(adj_rhs) && nchar(adj_rhs) > 0) paste0("ACT_bin * LNgrp15 + ", adj_rhs) else "ACT_bin * LNgrp15"
  X <- stats::model.matrix(stats::as.formula(paste0("~", rhs)), data = d2)
  if ("(Intercept)" %in% colnames(X)) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  keep_var <- apply(X, 2, function(v) stats::var(v) > 0)
  X <- X[, keep_var, drop = FALSE]
  if (ncol(X) > 0) {
    q <- base::qr(X)
    if (q$rank < ncol(X)) X <- X[, q$pivot[seq_len(q$rank)], drop = FALSE]
  }

  cmprsk::crr(ftime = d2$surv_m, fstatus = d2$cr_event, cov1 = X, failcode = 1, cencode = 0)
}

extract_by_strata_fg <- function(fit) {
  b <- fit$coef
  V <- fit$var
  if (is.null(dimnames(V))) dimnames(V) <- list(names(b), names(b))
  term_main <- "ACT_binACT"
  term_int  <- "ACT_binACT:LNgrp15>=15"
  stopifnot(term_main %in% names(b), term_int %in% names(b))

  beta0 <- b[term_main]; var0 <- V[term_main, term_main]
  betaI <- b[term_int];  varI <- V[term_int, term_int]
  cov01 <- V[term_main, term_int]
  beta1 <- beta0 + betaI
  var1  <- var0 + varI + 2 * cov01

  se0 <- sqrt(var0); se1 <- sqrt(var1)

  data.frame(
    LN = c("<15", ">=15"),
    sHR = exp(c(beta0, beta1)),
    LCL = exp(c(beta0 - 1.96 * se0, beta1 - 1.96 * se1)),
    UCL = exp(c(beta0 + 1.96 * se0, beta1 + 1.96 * se1)),
    p = c(wald_p_1d(beta0, var0), wald_p_1d(beta1, var1)),
    p_int = wald_p_1d(betaI, varI),
    stringsAsFactors = FALSE
  )
}

plot_forest <- function(df, out_pdf, title) {
  df$LN <- factor(df$LN, levels = c("<15", ">=15"))
  df$y <- ifelse(df$LN == "<15", 2, 1)
  xmax <- max(df$UCL, na.rm = TRUE)
  x_p  <- xmax * 1.25
  xlim_r <- xmax * 1.35
  df$p_lab <- vapply(df$p, fmt_p, character(1))

  p <- ggplot(df, aes(x = sHR, y = y)) +
    geom_vline(xintercept = 1, linetype = 2, linewidth = 0.6) +
    geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.12, linewidth = 0.7) +
    geom_point(size = 2.4) +
    geom_text(aes(x = x_p, label = p_lab), hjust = 0, size = 4) +
    scale_x_log10(limits = c(min(df$LCL, na.rm = TRUE) * 0.9, xlim_r)) +
    scale_y_continuous(breaks = c(1, 2), labels = c(">=15", "<15")) +
    labs(x = "sHR (log scale)", y = NULL, title = title,
         subtitle = paste0("Interaction ", fmt_p(df$p_int[1]))) +
    theme_bw(base_size = 13) +
    theme(plot.margin = margin(5.5, 40, 5.5, 5.5))

  ggsave(out_pdf, p, width = 9.2, height = 3.6)
}

plot_cif_by_ln <- function(d, ln_level, out_pdf, title_prefix = "CIF") {
  dd <- d %>% filter(LNgrp15 == ln_level)
  dd$ACT_bin <- safe_factor(dd$ACT_bin, c("No_ACT", "ACT"))
  ci <- cmprsk::cuminc(ftime = dd$surv_m, fstatus = dd$cr_event, group = dd$ACT_bin)

  grab <- function(g, ev) {
    nm <- paste0(g, " ", ev)
    if (!nm %in% names(ci)) return(NULL)
    data.frame(
      time = ci[[nm]]$time,
      est  = ci[[nm]]$est,
      ACT  = g,
      event = ifelse(ev == 1, "Cancer death", "Other death"),
      stringsAsFactors = FALSE
    )
  }

  df <- do.call(rbind, list(grab("No_ACT", 1), grab("ACT", 1), grab("No_ACT", 2), grab("ACT", 2)))
  df$ACT <- factor(df$ACT, levels = c("No_ACT", "ACT"))
  df$event <- factor(df$event, levels = c("Cancer death", "Other death"))

  p1 <- if (!is.null(ci$Tests) && "1" %in% rownames(ci$Tests)) ci$Tests["1", "pv"] else NA_real_
  p2 <- if (!is.null(ci$Tests) && "2" %in% rownames(ci$Tests)) ci$Tests["2", "pv"] else NA_real_

  p <- ggplot(df, aes(x = time, y = est, linetype = ACT, color = event)) +
    geom_step(linewidth = 0.8) +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = paste0(title_prefix, " (LN ", ln_level, ")"),
      subtitle = paste0("Gray test: cancer ", fmt_p(p1), "; other ", fmt_p(p2)),
      x = "Months after diagnosis",
      y = "Cumulative incidence"
    ) +
    theme_bw(base_size = 13) +
    theme(legend.position = "top", legend.box = "vertical", legend.title = element_blank())

  ggsave(out_pdf, p, width = 8.8, height = 5.2)
}

# Load data
dat <- readRDS(file.path(DERIVED_DIR, "dat_analysis.rds"))
d_core <- readRDS(file.path(DERIVED_DIR, "dat_core_complete_case.rds"))

# PSM
ps_formula <- stats::as.formula(paste0("ACT_bin ~ ", paste(ADJ_COVARS[ADJ_COVARS %in% names(d_core)], collapse = " + ")))
psm <- MatchIt::matchit(ps_formula, data = d_core, method = "nearest", ratio = 1, caliper = 0.2)
d_psm <- MatchIt::match.data(psm)
saveRDS(psm, file.path(DERIVED_DIR, "psm_object.rds"))
saveRDS(d_psm, file.path(DERIVED_DIR, "psm_matched_data.rds"))

# CIFs
plot_cif_by_ln(dat, "<15", file.path(FIG_DIR, "Fig2A_CIF_LNlt15_unadjusted.pdf"), "Unadjusted CIF")
plot_cif_by_ln(dat, ">=15", file.path(FIG_DIR, "Fig2B_CIF_LNge15_unadjusted.pdf"), "Unadjusted CIF")
plot_cif_by_ln(d_psm, "<15", file.path(FIG_DIR, "Fig2C_CIF_LNlt15_psm.pdf"), "PSM-matched CIF")
plot_cif_by_ln(d_psm, ">=15", file.path(FIG_DIR, "Fig2D_CIF_LNge15_psm.pdf"), "PSM-matched CIF")

# Forests: 4-model framework
adj_rhs <- paste(ADJ_COVARS[ADJ_COVARS %in% names(d_core)], collapse = " + ")
fg1 <- fit_fg_interaction_safe(dat, NULL)
fg2 <- fit_fg_interaction_safe(d_core, adj_rhs)
fg3 <- fit_fg_interaction_safe(d_psm, NULL)
fg4 <- fit_fg_interaction_safe(d_psm, adj_rhs)

plot_forest(extract_by_strata_fg(fg1), file.path(FIG_DIR, "Fig3A_Forest_unadjusted_full.pdf"), "ACT effect on cancer-specific death (unadjusted)")
plot_forest(extract_by_strata_fg(fg2), file.path(FIG_DIR, "Fig3B_Forest_adjusted_full.pdf"), "ACT effect on cancer-specific death (adjusted)")
plot_forest(extract_by_strata_fg(fg3), file.path(FIG_DIR, "Fig3C_Forest_unadjusted_psm.pdf"), "ACT effect on cancer-specific death (PSM)")
plot_forest(extract_by_strata_fg(fg4), file.path(FIG_DIR, "Fig3D_Forest_adjusted_psm.pdf"), "ACT effect on cancer-specific death (PSM + adjusted)")

message("Primary analysis complete.")
