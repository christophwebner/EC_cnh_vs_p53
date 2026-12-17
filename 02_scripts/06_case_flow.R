#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 06_case_flow.R
# Numbers for the case flow (Figure 1): from all TCGA and CPTAC patients to groups A to D.
# All numbers are computed from ec_analysis_table.rds, nothing is entered by hand.
# Output: 03_results/tables/case_flow.csv (the figure itself is drawn in script 08)
#
# Run from the project folder: Rscript 02_scripts/06_case_flow.R
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr) })
DIR_PROC <- "01_data/processed"; DIR_TAB <- "03_results/tables"
dir.create(DIR_TAB, recursive = TRUE, showWarnings = FALSE)

e <- readRDS(file.path(DIR_PROC, "ec_analysis_table.rds"))

n_all     <- nrow(e)
n_tcga    <- sum(e$cohort == "ucec_tcga_pan_can_atlas_2018"); n_cptac <- sum(e$cohort == "ucec_cptac_2020")
n_E       <- sum(e$grp == "E", na.rm = TRUE)
n_na      <- sum(is.na(e$grp))
n_no_tp53 <- sum(is.na(e$grp) & is.na(e$tp53_alt))
n_no_cn   <- sum(is.na(e$grp) & !is.na(e$tp53_alt))
gn <- table(factor(e$grp, levels = c("A", "B", "C", "D")))
n_grp <- sum(gn)
stopifnot(n_all == n_E + n_na + n_grp)

write.csv(data.frame(step = c("TCGA and CPTAC total", "TCGA", "CPTAC", "POLE/MMRd (E)", "no TP53 data", "no CN cluster", "in groups A to D", names(gn)),
                     n = c(n_all, n_tcga, n_cptac, n_E, n_no_tp53, n_no_cn, n_grp, as.integer(gn))),
          file.path(DIR_TAB, "case_flow.csv"), row.names = FALSE)
message("06 done. Case flow: ", n_all, " in total, ", n_E, " POLE/MMRd, ", n_na, " unassignable, ", n_grp, " in groups A to D.")
