# VIBE Study: Statistical & Microbiome Analysis Pipeline

[![R Version](https://img.shields.io/badge/R-v4.4.1-blue.svg)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This repository contains the statistical processing scripts, computational workflows, and analytical code for the **VIBE Study** manuscript (submitted to *npj Breast Cancer*). 

The pipeline processes longitudinal clinical, patient-reported outcome (PRO), dietary, metabolomic, and gut microbiome profiling data across multiple post-chemotherapy timepoints (Baseline, EndChemo, 3M, 6M, 12M, 18M, and 24M).

---

## 📌 Study & Analytical Overview

Given the moderate cohort size and non-Gaussian distributions inherent to high-dimensional longitudinal multi-omics data, the analyses in this repository prioritize robust, non-parametric, and bias-reduced statistical methods:

* **Longitudinal Dietary Modeling:** Generalized Estimating Equations (GEEs) configured with an **independent working correlation structure** and robust Huber-White ("sandwich") standard errors to ensure numerical stability and prevent over-parameterization across 28 dietary variables.
* **Clinical & Microbiome GLMs:** Firth’s penalized likelihood (`logistf`) and bias-reduction methods (`brglmFit`) to address separation and small-sample bias in sparse features.
* **Permutation-Based Metabolic Flux:** Pairwise butyrate flux differences ($\Delta_{\text{flux}} = \text{Butyrate}_{\text{fatigue}} - \text{Butyrate}_{\text{non-fatigue}}$) evaluated via intra-timepoint permutations and two-tailed, one-sample Wilcoxon signed-rank tests.
* **Multiple Testing Correction:** False Discovery Rate (FDR) adjustments applied across hypothesis tests ($P_{\text{FDR}} < 0.05$).

---

## 📁 Repository Structure

```text
.
├── R/
│   ├── 01_data_preprocessing.R     # Data cleaning, normalization, and filtering
│   ├── 02_gee_dietary_models.R     # GEE modeling for time-series dietary variables
│   ├── 03_penalized_glms.R         # Firth's logistic regressions (logistf / brglm2)
│   ├── 04_butyrate_flux_perm.R     # Permutation testing for butyrate production flux
│   └── 05_visualization.R          # Publication-ready ggplot2 figures and boxplots
├── data/
│   └── README.md                   # Data dictionary & access instructions
├── outputs/
│   ├── figures/                    # High-resolution generated manuscript figures
│   └── tables/                     # Summary statistic tables and FDR outputs
├── VIBE_Analysis_Pipeline.Rproj    # RStudio project configuration
├── LICENSE                         # MIT License
└── README.md                       # Repository documentation
