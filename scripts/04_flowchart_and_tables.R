#!/usr/bin/env Rscript

source("scripts/00_config_template.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tableone)
  library(DiagrammeR)
  library(DiagrammeRsvg)
  library(rsvg)
})

fmt_n <- function(x) format(x, big.mark = ",")

make_table1_tableone <- function(dat, trt_var, vars) {
  d <- dat %>% dplyr::select(dplyr::all_of(c(trt_var, vars))) %>% droplevels()
  factorVars <- names(d)[sapply(d, function(x) is.character(x) || is.factor(x))]
  factorVars <- base::setdiff(factorVars, trt_var)
  tab <- tableone::CreateTableOne(vars = vars, strata = trt_var, data = d, factorVars = factorVars, test = FALSE, addOverall = TRUE)
  out <- print(tab, smd = TRUE, quote = FALSE, noSpaces = TRUE, printToggle = FALSE)
  out_df <- as.data.frame(out)
  out_df$Variable <- rownames(out_df)
  rownames(out_df) <- NULL
  out_df[, c("Variable", base::setdiff(colnames(out_df), "Variable"))]
}

dat <- readRDS(file.path(DERIVED_DIR, "dat_analysis.rds"))
d_core <- readRDS(file.path(DERIVED_DIR, "dat_core_complete_case.rds"))
d_psm <- readRDS(file.path(DERIVED_DIR, "psm_matched_data.rds"))

# Study flowchart
flow_nodes <- list(
  A = sprintf("SEER malignant-case database\\n(N = %s)", fmt_n(4793660)),
  B = sprintf("Eligible gastric cancer patients after initial screening\\n(N = %s)", fmt_n(2818)),
  C = sprintf("Primary analytical cohort\\n(N = %s)", fmt_n(nrow(dat))),
  D = sprintf("Propensity score–matched cohort\\n(N = %s)", fmt_n(nrow(d_psm)))
)

g <- DiagrammeR::grViz(sprintf('
digraph studyflow {
  graph [layout = dot, rankdir = TB]
  node  [shape = box, style = filled, fillcolor = "#F7F7F7", fontname = Helvetica]
  A [label = "%s"]
  B [label = "%s"]
  C [label = "%s"]
  D [label = "%s"]
  A -> B
  B -> C
  C -> D
}
', flow_nodes$A, flow_nodes$B, flow_nodes$C, flow_nodes$D))
svg_txt <- DiagrammeRsvg::export_svg(g)
rsvg::rsvg_pdf(charToRaw(svg_txt), file = file.path(FIG_DIR, "StudyFlowchart.pdf"), width = 6, height = 8)
writeLines(svg_txt, file.path(FIG_DIR, "StudyFlowchart.svg"))

# Baseline tables
vars_tbl <- c("age", "sex", "race", "site", "T_grp", "N_grp", "stage", "grade", "LNgrp15", "ln_exam_valid")
vars_tbl <- vars_tbl[vars_tbl %in% names(d_core)]

tab1_pre  <- make_table1_tableone(d_core, "ACT_bin", vars_tbl)
tab1_post <- make_table1_tableone(d_psm,  "ACT_bin", vars_tbl)

utils::write.csv(tab1_pre, file.path(TAB_DIR, "Table1_prePSM.csv"), row.names = FALSE)
utils::write.csv(tab1_post, file.path(TAB_DIR, "Table1_postPSM.csv"), row.names = FALSE)

message("Flowchart and baseline tables exported.")
