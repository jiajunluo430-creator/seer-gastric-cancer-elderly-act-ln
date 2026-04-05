# SEER Gastric Cancer (Older Adults) Analysis Pipeline

This repository contains a cleaned, GitHub-ready version of the analysis code used for the manuscript:

**Adjuvant chemotherapy and lymph node examination interact to shape survival in older adults (≥75 years) with resected gastric cancer: a SEER-based propensity score–matched and competing-risk analysis**

## Overview

The pipeline was reconstructed and organized from exploratory R scripts into a small set of reproducible analysis scripts.

### Main outputs
- Cohort construction from SEER export
- Baseline tables before and after propensity score matching (PSM)
- Study flowchart
- CIF plots for cancer-specific death and other-cause death
- Fine–Gray interaction forest plots
- Sensitivity analyses: IPTW, low-risk exclusion, landmark, and LN continuous spline

## Repository structure

```text
seer_gc_github_repo/
├── README.md
├── .gitignore
├── data_raw/
│   └── README.md
├── outputs/
│   └── .gitkeep
├── docs/
│   └── package_list.txt
└── scripts/
    ├── 00_config_template.R
    ├── 01_build_analysis_cohort.R
    ├── 02_primary_analysis.R
    ├── 03_sensitivity_analyses.R
    └── 04_flowchart_and_tables.R
```

## Required input

Place your SEER export CSV in `data_raw/` and update the path in `scripts/00_config_template.R`.

The scripts assume the CSV contains the following SEER columns (exact export names):
- `Survival months`
- `Vital status recode (study cutoff used)`
- `SEER cause-specific death classification`
- `SEER other cause of death classification`
- `Year of diagnosis`
- `Regional nodes examined (1988+)`
- `Regional nodes positive (1988+)`
- `Chemotherapy recode (yes, no/unk)`
- `RX Summ--Surg Prim Site (1998+)`
- `Derived AJCC T, 7th ed (2010-2015)`
- `Derived AJCC N, 7th ed (2010-2015)`
- `Derived AJCC Stage Group, 7th ed (2010-2015)`
- `Grade Recode (thru 2017)`
- `Age recode with <1 year olds and 90+`
- `Sex`
- `Race recode (White, Black, Other)`
- `Primary Site - labeled`

## Recommended run order

1. `scripts/01_build_analysis_cohort.R`
2. `scripts/02_primary_analysis.R`
3. `scripts/03_sensitivity_analyses.R`
4. `scripts/04_flowchart_and_tables.R`

## Notes

- Treatment is coded as `ACT` versus `No_ACT`, based on the SEER chemotherapy recode.
- Cancer-specific death is modeled using Fine–Gray subdistribution hazards models in the primary interaction analyses.
- This repository contains a cleaned version of the core gastric cancer analysis code only. Earlier unrelated exploratory scripts were intentionally excluded.

## Suggested citation / transparency statement

If you upload this repository to GitHub, you can cite it in the response letter as:

> A cleaned and annotated version of the analysis code is available in a public GitHub repository to support transparency and reproducibility.

