# The Surviving Through Breast Cancer (VIBE) study

[![R Version](https://img.shields.io/badge/R-v4.4.1-blue.svg)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This repository contains the scripts of statistical analyses and visualization code for the **VIBE Study** manuscript. In this study, 16 women were tracked through chemotherapy and for two years afterwards, with patient-reported symptoms, clinical chemistries, plasma proteomics, metabolomics, and gut microbiome profiles collected across eight visits (Baseline, EndChemo, 3M, 6M, 12M, 18M, and 24M) from a pre-treatment baseline. 

---

## 📁 Repository Structure

```text
.
├── MetaPhlAn.nf                                     # Metagenomics data processing pipeline. Outputs taxonomic abundances.
├── rscript_VIBE-Figure2-3B-3C-4B_SuppFig2A-2B.R     # Statistical analyses for identifying post-treatment
                                                       side effects (Fig2), trajectories of % weigh change
                                                       (Fig3B) and fatigue/nonFatigue   groups (Fig4B),
                                                       and the relationship of endocrine treatment length
                                                       with weight gains, age, and baseline weight  
├── rscript_VIBE-Figure3A-4A.R                       # Clinical/Dietary associations with weight gain and
                                                       fatigue. Forest plot visualization (Fig3A,4A)
├── rscript_VIBE-Figure4C-4D-4E.R                    # Volcano plot of Fatigue's omics signature (Fig4C).
                                                       Trajectories of INHBB and RAB37 in VIBE (Fig4D,4E)
├── rscript_VIBE-GEEassociation-Fatigue-Omics.R      # Fatigue's omics signature predicted using GEE
├── rscript_VIBE-SuppFig1.R                          # Suppl.Fig1
├── rscript_VIBE-fatigue-microbiome.R                # Predicting microbiome associated with fatigue group
├── rscript_VIBE-SuppFig3_deltaButyrate-permutation_fatigue-vs-nonFatigue.R
                                                     # Analysis of butyrate production rates (MCMM)
├── rscript_UKBproteomics-INHBB-RAB37_fatigue-vs-nonFatigue.R
                                                     # Statistical analysis of INHBB and RAB37 in UKB
├── Vibe_butyrate_predictions.ipynb                  # Prediction of microbiome SCFA predictions using Metaphlan species abundance and MICOM
├── LICENSE                                          # MIT License
└── README.md                                        # Repository documentation
