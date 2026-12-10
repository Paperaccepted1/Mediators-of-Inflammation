# Platelet count trajectories and sepsis-associated AKI: analysis code

Code for "Platelet Count Trajectories During the First Week of ICU Admission and Sepsis-Associated Acute Kidney Injury: A Retrospective Cohort Study".

Run the scripts in order from this folder (R 4.6.1; flexmix 2.3.20, mice, logistf, survival, cmprsk, pROC, sandwich, tidyverse, patchwork, flextable, officer).

| Script | Content | Output |
|---|---|---|
| 01_data_extraction_MIMIC-IV.R | Cohort and variables from MIMIC-IV v3.1 (PostgreSQL, MIMIC-IV derived tables) | MIMIC-IV_extraction.RData |
| 02_data_extraction_MIMIC-III.R | Cohort and variables from MIMIC-III CareVue (PostgreSQL, MIMIC-III derived tables) | MIMIC-III_extraction.RData |
| 03_analysis_dataset_and_imputation.R | AKI definitions, analysis dataset, multiple imputation | analysis_data.RData |
| 04_cohort_characteristics.R | Patient flow, Table 1, Supplementary Tables 1-2, Supplementary Figure 1 | .docx tables, .pdf panels |
| 05_trajectory_subtypes.R | Group-based trajectory modelling, Figure 2, Table 2, Supplementary Tables 3-4 | trajectory_subtypes.RData |
| 06_trajectory_and_AKI.R | Figures 3-4, Supplementary Table 5 | AKI_models.RData |
| 07_trajectory_and_mortality.R | Figure 5, Supplementary Table 6 | mortality_models.RData |
| 08_subgroup_and_sensitivity_analyses.R | Supplementary Tables 7-8 | sensitivity_trajectory_models.RData |

Scripts 01-02 require credentialed access to MIMIC-IV and MIMIC-III through PhysioNet and a local PostgreSQL installation of both databases. Each figure panel is saved as a separate PDF (for example, Figure 2B.pdf).
