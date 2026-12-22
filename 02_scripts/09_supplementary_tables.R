#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 09_supplementary_tables.R
# Supplementary Tables S1 to S15 as one Excel file, one sheet per table, with title, caption,
# readable column names, written-out group names and notes.
# Reads only the CSV files in 03_results/tables (scripts 05 and 07), no new analysis.
# Output: 03_results/supplementary/Supplementary_Tables_S1_to_S15.xlsx
#
# Run from the project folder: Rscript 02_scripts/09_supplementary_tables.R
# ------------------------------------------------------------------------------

suppressPackageStartupMessages(library(openxlsx))

DIR_TAB <- "03_results/tables"
DIR_SUP <- "03_results/supplementary"
dir.create(DIR_SUP, showWarnings = FALSE, recursive = TRUE)
OUT <- file.path(DIR_SUP, "Supplementary_Tables_S1_to_S15.xlsx")

rd <- function(f) {
  p <- file.path(DIR_TAB, f)
  if (!file.exists(p)) stop(p, " is missing. Run scripts 05 and 07 first.")
  read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
}

# ---- Names ------------------------------------------------------------------------
GRP <- c(A = "CN-high-TP53wt", B = "CN-high-TP53mut", C = "CN-low-TP53mut", D = "CN-low-TP53wt")
VAR <- c(er_prog = "Hormone receptor score",
         hallmark_early = "Hallmark estrogen response early", hallmark_late = "Hallmark estrogen response late",
         p53_target = "p53 target gene score", p53_target_without_MDM2 = "p53 target gene score without MDM2",
         prolif = "Proliferation score", prolif_without_CCNE1 = "Proliferation score without CCNE1",
         z_rna_ESR1 = "ESR1 (z)", z_rna_PGR = "PGR (z)", z_rna_GREB1 = "GREB1 (z)", z_rna_XBP1 = "XBP1 (z)",
         z_rna_CA12 = "CA12 (z)", z_rna_L1CAM = "L1CAM (z)", z_prot_ESR1 = "ER protein (z)", z_prot_PGR = "PR protein (z)")
COHORT <- c(ucec_tcga_pan_can_atlas_2018 = "TCGA", ucec_cptac_2020 = "CPTAC")

recode_vec <- function(x, map) { i <- !is.na(x) & x %in% names(map); x[i] <- unname(map[x[i]]); x }
cap1 <- function(x) ifelse(is.na(x), x, paste0(toupper(substr(x, 1, 1)), substring(x, 2)))
grp_name <- function(x) recode_vec(x, GRP)
var_name <- function(x) recode_vec(x, VAR)
comp_name <- function(x) vapply(strsplit(x, " vs ", fixed = TRUE), function(p)
  if (length(p) == 2 && all(p %in% names(GRP))) paste(GRP[p[1]], "vs", GRP[p[2]]) else paste(p, collapse = " vs "), "")

# Common steps for all tables: readable values in the usual columns, then new column names
tidy <- function(d, cols) {
  if ("variable" %in% names(d)) d$variable <- var_name(d$variable)
  if ("comparison" %in% names(d)) d$comparison <- comp_name(d$comparison)
  if ("grp" %in% names(d)) d$grp <- grp_name(d$grp)
  if ("cohort" %in% names(d)) d$cohort <- recode_vec(d$cohort, COHORT)
  for (j in names(d)) if (is.logical(d[[j]])) d[[j]] <- ifelse(d[[j]], "yes", "no")
  for (j in intersect(c("subset", "model", "scenario", "class"), names(d))) d[[j]] <- cap1(d[[j]])
  miss <- setdiff(names(cols), names(d)); if (length(miss)) stop("Columns not found: ", paste(miss, collapse = ", "))
  d <- d[, names(cols), drop = FALSE]; names(d) <- unname(cols); d
}

EFF_COLS <- c(variable = "Variable", comparison = "Comparison (group 1 vs group 2)", n_A = "n, group 1", n_ref = "n, group 2",
              median_A = "Median, group 1", median_ref = "Median, group 2", hodges_lehmann = "Hodges-Lehmann estimate",
              hl_ci_low = "95% CI, lower", hl_ci_high = "95% CI, upper", cliffs_delta = "Cliff's delta",
              delta_ci_low = "95% bootstrap interval, lower", delta_ci_high = "95% bootstrap interval, upper", p_wilcoxon = "p (Wilcoxon)")
EFF_NOTE <- paste("Scores and single genes are z-scores within cohort. Hodges-Lehmann estimate: median of all pairwise differences",
                  "between group 1 and group 2, with 95% CI from the Wilcoxon rank-sum test. Cliff's delta: probability that a value",
                  "in group 1 is higher than a value in group 2 minus the reverse probability, with 95% percentile bootstrap interval",
                  "(2000 resamples). p values are not adjusted for multiple testing.")
GROUP_NOTE <- paste("CN-high and CN-low, copy-number-high and copy-number-low. TP53wt, no TP53 mutation or deep deletion.",
                    "TP53mut, TP53 mutation or deep deletion. sNSMP, sequencing-defined NSMP (CN-high-TP53wt and CN-low-TP53wt).",
                    "CI, confidence interval.")
FEAT_NOTE <- paste("Features: hormone receptor score below the threshold, p53 target gene score below the threshold, mutation in PTEN,",
                   "CTNNB1, PIK3CA, ARID1A or KRAS, and high-level amplification of CCNE1, ERBB2, MYC, MDM2 or MDM4. Each threshold",
                   "is the midpoint between the medians of CN-high-TP53mut and CN-low-TP53wt tumors.")

eff <- function(f) tidy(rd(f), EFF_COLS)
eff_sub <- function(f) tidy(rd(f), c(subset = "Subset", EFF_COLS))

# ---- Tables -------------------------------------------------------------------------
tabs <- list()

tabs$S1 <- list(
  caption = paste("Effect sizes for CN-high-TP53wt versus CN-high-TP53mut, CN-high-TP53wt versus CN-low-TP53wt and, as reference,",
                  "CN-high-TP53mut versus CN-low-TP53wt tumors (all tumors), and Spearman correlation of RNA and protein for ER and PR."),
  blocks = list(
    "A. Effect sizes" = eff("effect_sizes_A_vs_B_D.csv"),
    "B. Correlation of RNA and protein, all four groups" = tidy(rd("rna_protein_correlation.csv"),
      c(protein = "Protein", gene = "Gene", n = "n", spearman_rho = "Spearman rho", p = "p"))),
  note = EFF_NOTE)

tabs$S2 <- list(
  caption = "Effect sizes as in Supplementary Table S1, restricted to endometrioid tumors (CN-high-TP53wt n = 16).",
  blocks = list(" " = tidy(rd("effect_sizes_A_vs_B_D_endometrioid.csv"), EFF_COLS)),
  note = EFF_NOTE)

pf <- rd("A_patient_features.csv")
tabs$S3 <- list(
  caption = "Number of features per CN-high-TP53wt tumor and the features of each tumor.",
  blocks = list(
    "A. Number of features per tumor (no tumor had none or all four)" = tidy(rd("A_feature_count.csv"),
      c(n_feat = "Number of features", n = "Tumors, n", percent = "Tumors, %")),
    "B. Features of each tumor" = tidy(pf, c(cohort = "Cohort", patient_id = "Patient", er_prog = "Hormone receptor score",
      p53_target = "p53 target gene score", prolif = "Proliferation score", f_er_low = "Low hormone receptor score",
      f_p53_low = "Low p53 target gene score", f_pi3k_etc = "PTEN, CTNNB1, PIK3CA, ARID1A or KRAS mutation",
      f_amp = "High-level amplification", n_feat = "Number of features"))),
  note = FEAT_NOTE)

tabs$S4 <- list(
  caption = paste("Sensitivity analyses: effect sizes in endometrioid tumors, high-grade tumors, endometrioid grade 3 tumors",
                  "and in the TCGA cohort alone."),
  blocks = list(" " = eff_sub("effect_sizes_sensitivity.csv")),
  note = EFF_NOTE)

tabs$S5 <- list(
  caption = paste("Linear models for CN-high-TP53wt versus CN-low-TP53wt and CN-high-TP53wt versus CN-high-TP53mut tumors,",
                  "adjusted for grade, histology and cohort, and additionally for age."),
  blocks = list(
    "A. Adjusted for cohort only and for grade, histology and cohort" = tidy(rd("effect_adjusted_grade_histology.csv"),
      c(variable = "Variable", comparison = "Comparison (group 1 vs group 2)", n_A = "n, group 1", n_ref = "n, group 2",
        difference_cohort_only = "Difference, adjusted for cohort", ci0_low = "95% CI, lower", ci0_high = "95% CI, upper",
        difference = "Difference, adjusted for grade, histology and cohort", ci_low = "95% CI, lower", ci_high = "95% CI, upper",
        p = "p")),
    "B. Adjusted for grade, histology and cohort, without and with age" = tidy(rd("effect_adjusted_with_age.csv"),
      c(variable = "Variable", comparison = "Comparison (group 1 vs group 2)", n_A = "n, group 1", n_ref = "n, group 2",
        without_age = "Difference without age", ci_low = "95% CI, lower", ci_high = "95% CI, upper",
        with_age = "Difference with age", ci_low_age = "95% CI, lower", ci_high_age = "95% CI, upper", p_with_age = "p with age"))),
  note = paste("Difference: coefficient for group 1 versus group 2 in a linear model on the z-scores. Grade: high versus low.",
               "Histology: endometrioid, serous or other. Cohort: TCGA or CPTAC."))

tabs$S6 <- list(
  caption = "Share of tumors with each of the four features in all groups, using the same thresholds.",
  blocks = list(" " = tidy(rd("feature_prevalence_by_group.csv"),
    c(grp = "Group", n = "n", pct_low_hormone = "Low hormone receptor score, %", pct_low_p53 = "Low p53 target gene score, %",
      pct_pi3k_ctnnb1_arid1a_kras_pten = "PTEN, CTNNB1, PIK3CA, ARID1A or KRAS mutation, %",
      pct_amp = "High-level amplification, %", pct_at_least_one = "At least one feature, %", pct_at_least_two = "At least two features, %"))),
  note = FEAT_NOTE)

tabs$S7 <- list(
  caption = paste("Cox models for overall and progression-free survival in TCGA: unadjusted, adjusted for age, grade and",
                  "stage III or IV, and in high-grade tumors only."),
  blocks = list(" " = tidy(rd("survival_cox_TCGA.csv"),
    c(endpoint = "Endpoint", comparison = "Comparison (group 1 vs group 2)", model = "Model", n = "Patients, n",
      events = "Events, n", events_group1 = "Events in group 1, n", HR = "Hazard ratio", lo = "95% CI, lower", hi = "95% CI, upper"))),
  note = "Hazard ratio for group 1 with group 2 as reference. OS, overall survival. PFS, progression-free survival.")

sbg <- rd("scores_by_group_A_to_D.csv"); sbg$variable <- var_name(sbg$variable)
names(sbg) <- c("Variable", unname(GRP[names(sbg)[-1]]))
tabs$S8 <- list(
  caption = paste("All scores by group including CN-low-TP53mut tumors, and effect sizes of CN-low-TP53mut versus",
                  "CN-high-TP53mut and CN-low-TP53wt tumors."),
  blocks = list("A. Median (interquartile range), n" = sbg,
                "B. Effect sizes of CN-low-TP53mut tumors" = eff("effect_sizes_group_C.csv")),
  note = paste("Descriptive only, CN-low-TP53mut n = 11.", EFF_NOTE))

tabs$S9 <- list(
  caption = paste("Share of copy-number-high tumors among sNSMP tumors (CN-high-TP53wt and CN-low-TP53wt) by grade and",
                  "hormone receptor score, and Fisher's exact test comparing tumors with high grade or a low hormone receptor",
                  "score with all others."),
  blocks = list(
    "A. Share of CN-high-TP53wt tumors" = tidy(transform(rd("nsmp_overlap_A_D.csv"), subset = sub(" (A+D)", "", subset, fixed = TRUE)),
      c(subset = "sNSMP subset", n = "sNSMP tumors, n", n_A = "CN-high-TP53wt, n", pct_A = "CN-high-TP53wt, %", n_D = "CN-low-TP53wt, n")),
    "B. Fisher's exact test" = tidy(rd("nsmp_overlap_fisher.csv"),
      c(comparison = "Comparison", A_risk = "CN-high-TP53wt in high grade or low score, n", n_risk = "High grade or low score, n",
        A_rest = "CN-high-TP53wt in the other tumors, n", n_rest = "Other tumors, n", odds_ratio = "Odds ratio",
        ci_low = "95% CI, lower", ci_high = "95% CI, upper", p = "p"))),
  note = paste("Low hormone receptor score and low ER protein: below the midpoint between the medians of CN-high-TP53mut and",
               "CN-low-TP53wt tumors for the hormone receptor score and the ER protein z-score, respectively."))

tabs$S10 <- list(
  caption = "Age by copy-number and TP53 status, with a linear model including both and cohort.",
  blocks = list(" " = tidy(transform(rd("age_cn_tp53.csv"), comparison = recode_vec(comparison, c(
      "CN-high (A+B) vs CN-low (C+D)" = "CN-high vs CN-low", "TP53 mutated (B+C) vs wild type (A+D)" = "TP53 mutated vs TP53 wild type"))),
    c(comparison = "Comparison", group1 = "Age, group 1, years: median (IQR), n", group2 = "Age, group 2, years: median (IQR), n",
      p_wilcoxon = "p (Wilcoxon)", difference_years_lm_adjusted = "Difference in years, linear model",
      ci_low = "95% CI, lower", ci_high = "95% CI, upper", p_lm = "p (linear model)"))),
  note = "Linear model: age on copy-number status, TP53 status and cohort. IQR, interquartile range.")

tabs$S11 <- list(
  caption = paste("Mutations: odds ratios with 95% CI and Benjamini-Hochberg q values for Table 2, hotspot or truncating",
                  "variants of KRAS, CTNNB1, PTEN and ARID1A, and endometrioid-only comparisons."),
  blocks = list(
    "A. Odds ratios for Table 2" = tidy(rd("mutations_or_fdr.csv"),
      c(feature = "Feature", comparison = "Comparison (group 1 vs group 2)", OR = "Odds ratio", ci_low = "95% CI, lower",
        ci_high = "95% CI, upper", p = "p (Fisher)", q_BH = "q (Benjamini-Hochberg)")),
    "B. Hotspot or truncating variants, all tumors and endometrioid tumors" = tidy(rd("mutations_drivers_endometrioid.csv"),
      c(gene = "Gene", A_all = "CN-high-TP53wt, any mutation, n", A_driver = "CN-high-TP53wt, hotspot or truncating", B_driver = "CN-high-TP53mut, hotspot or truncating",
        D_driver = "CN-low-TP53wt, hotspot or truncating", p_driver_A_vs_B = "p, CN-high-TP53wt vs CN-high-TP53mut",
        p_driver_A_vs_D = "p, CN-high-TP53wt vs CN-low-TP53wt", endometrioid_A = "Endometrioid, CN-high-TP53wt",
        endometrioid_B = "Endometrioid, CN-high-TP53mut", endometrioid_D = "Endometrioid, CN-low-TP53wt",
        p_endometrioid_A_vs_B = "p, endometrioid, CN-high-TP53wt vs CN-high-TP53mut",
        p_endometrioid_A_vs_D = "p, endometrioid, CN-high-TP53wt vs CN-low-TP53wt"))),
  note = paste("q values over all 26 tests of Table 2. An odds ratio is infinite when no tumor in group 2 had the feature.",
               "Hotspot or truncating: KRAS codons 12, 13, 59, 61, 117 and 146, CTNNB1 missense or in-frame variants in codons",
               "32 to 45, PTEN and ARID1A nonsense, frameshift or splice-site variants. Counts are tumors with such a variant",
               "out of all tumors in the group. p values from Fisher's exact test."))

tabs$S12 <- list(
  caption = paste("Model across all four groups with copy-number-high status, TP53 mutation and their interaction, adjusted for",
                  "grade, histology and cohort."),
  blocks = list(" " = {
    d <- rd("cn_tp53_interaction.csv")
    d$term <- recode_vec(d$term, c(cn_high = "CN-high", tp53_mut = "TP53 mutated", "cn_high:tp53_mut" = "Interaction CN-high by TP53 mutated"))
    tidy(d, c(variable = "Variable", term = "Term", n = "n", estimate = "Coefficient", ci_low = "95% CI, lower",
              ci_high = "95% CI, upper", p = "p")) }),
  note = paste("Linear model on the z-scores. A positive interaction means that the effect of CN-high status is weaker in",
               "TP53-mutated tumors or the effect of TP53 mutation is weaker in CN-high tumors."))

tpv <- rd("tp53_variants_B_C.csv"); tpv$tp53_type <- gsub("_", " ", tpv$tp53_type); tpv$tp53_vaf_max <- round(tpv$tp53_vaf_max, 2)
tabs$S13 <- list(
  caption = paste("TP53 variants in CN-high-TP53mut and CN-low-TP53mut tumors by class, and sensitivity analysis moving or",
                  "excluding the four tumors with uncertain variants."),
  blocks = list(
    "A. TP53 variants" = tidy(tpv, c(sample_id = "Sample", cohort = "Cohort", grp = "Group", tp53_type = "Variant type",
      tp53_change = "Protein change", tp53_vaf_max = "Variant allele frequency (highest)", cna_TP53 = "TP53 copy-number call",
      tp53_hd = "Deep deletion", class = "Class")),
    "B. Sensitivity analysis" = tidy(transform(rd("tp53_sensitivity.csv"), scenario = recode_vec(scenario, c(
      "uncertain B moved to A" = "uncertain CN-high-TP53mut tumors moved to CN-high-TP53wt",
      "uncertain excluded" = "uncertain tumors excluded"))), c(scenario = "Scenario", variable = "Variable",
      comparison = "Comparison (group 1 vs group 2)", n_A = "n, group 1", cliffs_delta = "Cliff's delta",
      adjusted = "Difference, adjusted for grade, histology and cohort", ci_low = "95% CI, lower", ci_high = "95% CI, upper"))),
  note = paste("DNA-binding domain: codons 94 to 292. Uncertain: missense variant outside the DNA-binding domain or splice-region",
               "variant. TP53 copy-number call: discrete cBioPortal call (-2 deep deletion, -1 shallow deletion, 0 no change). Scenarios: as published,",
               "uncertain CN-high-TP53mut tumors moved to CN-high-TP53wt, uncertain tumors excluded."))

tabs$S14 <- list(
  caption = paste("Patients, events and median follow-up (reverse Kaplan-Meier) for overall and progression-free survival in TCGA,",
                  "and tests of the proportional hazards assumption (Schoenfeld residuals) for all Cox models."),
  blocks = list(
    "A. Patients, events and follow-up" = tidy(rd("survival_followup_TCGA.csv"),
      c(grp = "Group", n = "Patients, n", os_available = "OS available, n", os_events = "OS events, n",
        pfs_available = "PFS available, n", pfs_events = "PFS events, n", median_followup_months = "Median follow-up, months")),
    "B. Proportional hazards assumption" = tidy(rd("survival_ph_check_TCGA.csv"),
      c(endpoint = "Endpoint", comparison = "Comparison (group 1 vs group 2)", model = "Model",
        p_group = "p, group term", p_global = "p, global"))),
  note = "OS, overall survival. PFS, progression-free survival. A small p value indicates non-proportional hazards.")

tabs$S15 <- list(
  caption = paste("Descriptive statistics (n, mean, standard deviation, median, interquartile range, minimum and maximum)",
                  "of all continuous variables by group."),
  blocks = list(" " = tidy(rd("descriptive_continuous_by_group.csv"),
    c(variable = "Variable", grp = "Group", n = "n", mean = "Mean", sd = "SD", median = "Median", q25 = "25th percentile",
      q75 = "75th percentile", min = "Minimum", max = "Maximum"))),
  note = "SD, standard deviation.")

# ---- Excel file ---------------------------------------------------------------------
wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = "Arial")
st_title <- createStyle(textDecoration = "bold", fontSize = 11)
st_wrap  <- createStyle(wrapText = TRUE, valign = "top")
st_block <- createStyle(textDecoration = "bold")
st_head  <- createStyle(textDecoration = "bold", wrapText = TRUE, valign = "bottom", border = "bottom")
st_note  <- createStyle(fontSize = 9, wrapText = TRUE, valign = "top")

# Contents sheet
addWorksheet(wb, "Contents")
writeData(wb, "Contents", "Supplementary Tables S1 to S15", startRow = 1)
addStyle(wb, "Contents", st_title, rows = 1, cols = 1)
toc <- data.frame(Table = paste0("Supplementary Table ", names(tabs)), Content = vapply(tabs, `[[`, "", "caption"))
writeData(wb, "Contents", toc, startRow = 3, headerStyle = st_head)
addStyle(wb, "Contents", st_wrap, rows = 4:(3 + nrow(toc)), cols = 2, gridExpand = TRUE)
writeData(wb, "Contents", paste("Groups.", GROUP_NOTE), startRow = 5 + nrow(toc))
addStyle(wb, "Contents", st_note, rows = 5 + nrow(toc), cols = 1)
mergeCells(wb, "Contents", cols = 1:2, rows = 5 + nrow(toc)); setRowHeights(wb, "Contents", 5 + nrow(toc), 40)
setColWidths(wb, "Contents", 1:2, c(24, 110))

for (id in names(tabs)) {
  t <- tabs[[id]]; sh <- paste("Table", id); ncol_max <- max(vapply(t$blocks, ncol, 1L))
  addWorksheet(wb, sh)
  writeData(wb, sh, paste0("Supplementary Table ", id), startRow = 1); addStyle(wb, sh, st_title, rows = 1, cols = 1)
  writeData(wb, sh, t$caption, startRow = 2); mergeCells(wb, sh, cols = 1:max(ncol_max, 6), rows = 2)
  addStyle(wb, sh, st_wrap, rows = 2, cols = 1); setRowHeights(wb, sh, 2, 15 * ceiling(nchar(t$caption) / 120))
  r <- 4; any_small <- FALSE
  for (b in names(t$blocks)) {
    d <- t$blocks[[b]]
    if (nzchar(trimws(b))) { writeData(wb, sh, b, startRow = r); addStyle(wb, sh, st_block, rows = r, cols = 1); r <- r + 1 }
    inf <- lapply(d, function(x) if (is.numeric(x)) which(is.infinite(x)) else integer(0))
    for (j in which(lengths(inf) > 0)) d[[j]][inf[[j]]] <- NA
    # p values below 1e-16 are written as "< 1e-16": asymptotic p values in this range are not precise,
    # and wilcox.test() in R 4.6 can return them as 0
    small <- lapply(seq_along(d), function(j)
      if (is.numeric(d[[j]]) && grepl("^p( |$|\\()", names(d)[j])) which(d[[j]] < 1e-16) else integer(0))
    for (j in which(lengths(small) > 0)) d[[j]][small[[j]]] <- NA
    writeData(wb, sh, d, startRow = r, headerStyle = st_head, keepNA = FALSE)
    for (j in which(lengths(inf) > 0)) for (i in inf[[j]]) writeData(wb, sh, "infinite", startCol = j, startRow = r + i)
    for (j in which(lengths(small) > 0)) for (i in small[[j]]) writeData(wb, sh, "< 1e-16", startCol = j, startRow = r + i)
    if (any(lengths(small) > 0)) any_small <- TRUE
    setRowHeights(wb, sh, r, 15 * max(1, ceiling(max(nchar(names(d))) / 18)))
    r <- r + nrow(d) + 2
  }
  note <- paste(c(t$note, if (any_small) "p values below 1e-16 are shown as < 1e-16.", GROUP_NOTE), collapse = " ")
  writeData(wb, sh, note, startRow = r); mergeCells(wb, sh, cols = 1:max(ncol_max, 6), rows = r)
  addStyle(wb, sh, st_note, rows = r, cols = 1); setRowHeights(wb, sh, r, 13 * ceiling(nchar(note) / 110))
  setColWidths(wb, sh, 1:ncol_max, c(34, rep(16, ncol_max - 1)))
  freezePane(wb, sh, firstActiveRow = 4)
}
saveWorkbook(wb, OUT, overwrite = TRUE)
message("09 done: ", OUT, " (", length(tabs), " tables)")
