#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 00_run_all.R
# Runs the complete analysis in order, each script in its own R session.
#
#   Rscript 02_scripts/00_run_all.R                  # download the data from cBioPortal and run all analyses
#   Rscript 02_scripts/00_run_all.R --no-download    # rerun the analyses on data that were already downloaded
#
# Start from the project folder (the RStudio project sets it). Scripts 01, 03 and 04 need internet access.
# ------------------------------------------------------------------------------

download <- !("--no-download" %in% commandArgs(trailingOnly = TRUE))

scripts <- c(
  "01_download_cbioportal.R",     # TCGA-UCEC PanCancer Atlas, CPTAC-UCEC and TCGA stage from cBioPortal
  "02_build_analysis_table.R",    # analysis table with groups A to D
  "03_download_hallmark_rna.R",   # Hallmark estrogen response genes
  "04_download_l1cam_rna.R",      # L1CAM
  "05_clinical_survival.R",       # Table 1, survival, age, Supplementary Figures S2 to S4
  "06_case_flow.R",               # numbers for Figure 1
  "07_effect_sizes_mutations.R",  # effect sizes, models, mutations, Table 2
  "08_figures.R",                 # Figures 1 to 4, Supplementary Figures S1 and S5
  "09_supplementary_tables.R")    # Supplementary Tables S1 to S15 as one Excel file
if (!download) scripts <- setdiff(scripts, c("01_download_cbioportal.R", "03_download_hallmark_rna.R", "04_download_l1cam_rna.R"))

if (!dir.exists("02_scripts")) stop("Please start from the project folder (the folder that contains 02_scripts).")
rscript <- file.path(R.home("bin"), "Rscript")
for (s in scripts) {
  message("\n==== ", s, " ====")
  status <- system2(rscript, file.path("02_scripts", s))
  if (!identical(status, 0L)) stop(s, " failed (exit status ", status, ")")
}
# R and package versions of this run
pkgs <- c("httr", "jsonlite", "dplyr", "tidyr", "ggplot2", "survival", "scales", "msigdbr", "openxlsx")
ver <- vapply(pkgs, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) "not installed"), "")
dir.create("03_results/logs", showWarnings = FALSE, recursive = TRUE)
writeLines(c(R.version.string, paste("Platform:", R.version$platform), paste("Date:", format(Sys.Date())), "",
             paste0(pkgs, " ", ver)), "03_results/logs/package_versions.txt")
message("\nAll scripts finished. Results are in 03_results.")
