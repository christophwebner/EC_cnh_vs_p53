# EC_cnh_vs_p53

Code for the manuscript "Copy-number-high endometrial carcinomas without *TP53* mutation show low estrogen-response and high *L1CAM* gene expression" (Ebner et al.). The analysis uses only public data from cBioPortal: TCGA-UCEC PanCancer Atlas and CPTAC-UCEC. No patient data of our own are used.

The repository contains only analyses that are reported in the paper or its supplementary data. It contains code only. Data and results are not included. Running the scripts downloads the public data and writes all results to `03_results`.

## Groups

After exclusion of *POLE*-mutated and mismatch repair-deficient tumors (published subtypes), tumors are grouped by the published copy-number cluster and *TP53* status (nonsynonymous or splice-site mutation or deep deletion):

- A: CN-high-TP53wt (copy-number-high, *TP53* wild type)
- B: CN-high-TP53mut (copy-number-high, *TP53* mutated)
- C: CN-low-TP53mut (copy-number-low, *TP53* mutated)
- D: CN-low-TP53wt (copy-number-low, *TP53* wild type)

A and D together are the sequencing-defined NSMP tumors (sNSMP). The scripts use the letters, the paper and the supplementary tables use the full names.

## Running the analysis

Start from the project folder (the RStudio project sets it). One command runs everything in order:

```
Rscript 02_scripts/00_run_all.R                  # download the data and run all analyses
Rscript 02_scripts/00_run_all.R --no-download    # rerun the analyses on data that were already downloaded
```

Scripts 01, 03 and 04 need internet access to cBioPortal. The single scripts in running order:

```
Rscript 02_scripts/01_download_cbioportal.R      # download TCGA-UCEC PanCancer Atlas, CPTAC-UCEC and TCGA stage
Rscript 02_scripts/02_build_analysis_table.R     # analysis table with groups A to D
Rscript 02_scripts/03_download_hallmark_rna.R    # Hallmark estrogen response genes
Rscript 02_scripts/04_download_l1cam_rna.R       # L1CAM
Rscript 02_scripts/05_clinical_survival.R        # Table 1, survival, age, Supplementary Figures S2 to S4
Rscript 02_scripts/06_case_flow.R                # case flow numbers for Figure 1
Rscript 02_scripts/07_effect_sizes_mutations.R   # effect sizes, models, mutations, Table 2
Rscript 02_scripts/08_figures.R                  # Figures 1 to 4, Supplementary Figures S1 and S5
Rscript 02_scripts/09_supplementary_tables.R     # Supplementary Tables S1 to S15 as one Excel file
```

R packages: httr, jsonlite, dplyr, tidyr, ggplot2, survival, scales, msigdbr, openxlsx. The results in the paper were produced with R 4.6.1 on macOS and httr 1.4.9, jsonlite 2.0.0, dplyr 1.2.1, tidyr 1.3.2, ggplot2 4.0.3, survival 3.8.6, scales 1.4.0, msigdbr 26.1.1 and openxlsx 4.2.9. `00_run_all.R` writes the versions of each run to `03_results/logs/package_versions.txt`, and scripts 01 and 02 write the R session information to the same folder. The bootstrap intervals use a fixed seed (`set.seed(20261205)` in script 07).

## Data

The repository contains no patient-level data. Script 01 downloads the data from the cBioPortal REST API: the studies `ucec_tcga_pan_can_atlas_2018` and `ucec_cptac_2020`, and `ucec_tcga` for the FIGO stage of TCGA patients. Scripts 03 and 04 download additional RNA data for the same samples. The data for the paper were downloaded on 7 December 2026. cBioPortal studies can be updated, so a new download may differ slightly from the published results.

## Where each result comes from

| Paper item | Script | File written to `03_results` |
|---|---|---|
| Figure 1 | 06, 08 | `tables/case_flow.csv`, `figures/Figure1_case_flow.pdf` |
| Figure 2 | 07, 08 | `tables/effect_sizes_A_vs_B_D.csv`, `figures/Figure2_effect_sizes.pdf` |
| Figure 3 | 08 | `figures/Figure3_A_patient_level.pdf` |
| Figure 4 | 05, 08 | `tables/survival_cox_TCGA.csv`, `figures/Figure4_survival_KM.pdf` |
| Table 1 | 05 | `tables/table1_baseline_A_B_C_D.csv` |
| Table 2 | 07 | `tables/mutations_amplifications_by_group.csv` |
| Supplementary Figures S1 and S5 | 08 | `figures/FigureS1_ER_PR_L1CAM_by_group.pdf`, `figures/FigureS5_scores_A_between_B_and_D.pdf` |
| Supplementary Figures S2 to S4 | 05 | `figures/FigureS2_genome_instability.pdf`, `figures/FigureS3_p53_target_genes.pdf`, `figures/FigureS4_clinical_composition.pdf` |
| Supplementary Tables S1 to S15 | 09 | `supplementary/Supplementary_Tables_S1_to_S15.xlsx`, built from the CSV files below |
| Supplementary Table S1 | 07 | `tables/effect_sizes_A_vs_B_D.csv`, `tables/rna_protein_correlation.csv` |
| Supplementary Table S2 | 07 | `tables/effect_sizes_A_vs_B_D_endometrioid.csv` |
| Supplementary Table S3 | 07 | `tables/A_feature_count.csv`, `tables/A_patient_features.csv` |
| Supplementary Table S4 | 07 | `tables/effect_sizes_sensitivity.csv` |
| Supplementary Table S5 | 07 | `tables/effect_adjusted_grade_histology.csv`, `tables/effect_adjusted_with_age.csv` |
| Supplementary Table S6 | 07 | `tables/feature_prevalence_by_group.csv` |
| Supplementary Table S7 | 05 | `tables/survival_cox_TCGA.csv` |
| Supplementary Table S8 | 07 | `tables/scores_by_group_A_to_D.csv`, `tables/effect_sizes_group_C.csv` |
| Supplementary Table S9 | 07 | `tables/nsmp_overlap_A_D.csv`, `tables/nsmp_overlap_fisher.csv` |
| Supplementary Table S10 | 05 | `tables/age_cn_tp53.csv` |
| Supplementary Table S11 | 07 | `tables/mutations_or_fdr.csv`, `tables/mutations_drivers_endometrioid.csv` |
| Supplementary Table S12 | 07 | `tables/cn_tp53_interaction.csv` |
| Supplementary Table S13 | 07 | `tables/tp53_variants_B_C.csv`, `tables/tp53_sensitivity.csv` |
| Supplementary Table S14 | 05 | `tables/survival_followup_TCGA.csv`, `tables/survival_ph_check_TCGA.csv` |
| Supplementary Table S15 | 07 | `tables/descriptive_continuous_by_group.csv` |

`tables/p53_target_genes_median_z.csv` holds the values shown in Supplementary Figure S3.

## Folder structure

```
01_data/raw/            API downloads per study, written only by script 01
01_data/processed/      analysis tables (.rds)
01_data/metadata/       clinical attribute names per study, Hallmark gene lists
02_scripts/             R scripts, numbered in running order, 00_run_all.R runs all of them
03_results/tables/      results as CSV files (written by the scripts)
03_results/figures/     figures as PDF files (written by the scripts)
03_results/supplementary/  Supplementary Tables S1 to S15 as Excel file (written by script 09)
03_results/logs/        R and package versions, R session information
```

Data and results are not part of the repository. Script 01 downloads the data again, and the other scripts write all results to `03_results`.

## License and citation

The code is released under the MIT License (see `LICENSE`). If you use it, please cite the article (see `CITATION.cff`).
