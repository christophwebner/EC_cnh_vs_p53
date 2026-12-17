#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 07_effect_sizes_mutations.R
# Effect sizes, adjusted models, sensitivity analyses, mutations and amplifications.
#   Section 1   Effect sizes (median, Hodges-Lehmann estimate with 95% CI, Cliff's delta with 95% bootstrap interval)
#               for A vs B, A vs D and B vs D (reference), in all tumors and in endometrioid tumors (Supplementary Tables S1, S2)
#   Section 1c  Sensitivity analyses: high grade only, endometrioid grade 3, TCGA only (Supplementary Table S4)
#   Section 1d  Linear models adjusted for grade, histology and cohort (Supplementary Table S5)
#   Section 2   Mutations and high-level amplifications by group (Table 2)
#   Section 3   Features of individual CN-high-TP53wt tumors and the same features in all groups (Supplementary Tables S3, S6)
#   Section 6   Scores by group including group C, group C vs B and D (Supplementary Table S8),
#               share of CN-high tumors among sNSMP tumors (A and D) by grade and hormone receptor score (Supplementary Table S9)
#   Section 7   Models additionally adjusted for age (Supplementary Table S5), model across all four groups with interaction
#               (Supplementary Table S12), TP53 variant classes and sensitivity analysis (Supplementary Table S13),
#               odds ratios with FDR and driver mutations (Supplementary Table S11)
#   Section 8   Descriptive statistics of all continuous variables (Supplementary Table S15)
#   Section 9   Correlation of RNA and protein (Supplementary Table S1)
# A "low" hormone receptor or p53 target score is a value below the midpoint between the medians of groups B and D.
# Uses 01_data/processed/hallmark_rna.rds (script 03) and extra_rna.rds (script 04) if available.
#
# Run from the project folder: Rscript 02_scripts/07_effect_sizes_mutations.R
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(grid) })
DIR_PROC <- "01_data/processed"; DIR_TAB <- "03_results/tables"; DIR_FIG <- "03_results/figures"
for (dd_ in c(DIR_TAB, DIR_FIG)) dir.create(dd_, recursive = TRUE, showWarnings = FALSE)
set.seed(20261205)

d <- readRDS(file.path(DIR_PROC, "ec_analysis_table.rds"))

ER_GENES     <- c("ESR1", "PGR", "GREB1", "XBP1", "CA12")
PROLIF_GENES <- c("MKI67", "PCNA", "MCM2", "MCM6", "TOP2A", "CCNB1", "CCNE1", "E2F1", "AURKA", "BUB1", "CDK1", "PLK1")
P53_TARGETS  <- c("CDKN1A", "MDM2", "BAX", "GADD45A", "PLK3", "SESN1", "ZMAT3", "TP53I3", "DDB2", "BTG2", "XPC", "FAS", "TNFRSF10B", "RRM2B")

zs <- function(v) { if (sum(!is.na(v)) < 3) return(rep(NA_real_, length(v))); s <- sd(v, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(NA_real_, length(v))); (v - mean(v, na.rm = TRUE)) / s }
gene_score <- function(df, genes, prefix = "rna_", min_genes = 2) {
  cols <- intersect(paste0(prefix, genes), names(df)); if (length(cols) < min_genes) return(rep(NA_real_, nrow(df)))
  z <- sapply(cols, function(cc) ave(df[[cc]], df$cohort, FUN = zs)); if (is.null(dim(z))) z <- matrix(z, ncol = 1)
  o <- rowMeans(z, na.rm = TRUE); o[rowSums(!is.na(z)) < min_genes] <- NA; o }

for (cc in c("cna_MDM2", "cna_MDM4", "cna_CCNE1", "cna_ERBB2", "cna_MYC")) if (!cc %in% names(d)) d[[cc]] <- NA_real_
d <- d %>% mutate(
  er_prog = gene_score(., ER_GENES), prolif = gene_score(., PROLIF_GENES), p53_target = gene_score(., P53_TARGETS),
  prolif_without_CCNE1 = gene_score(., setdiff(PROLIF_GENES, "CCNE1")), p53_target_without_MDM2 = gene_score(., setdiff(P53_TARGETS, "MDM2")))

# Fixed log2 rule as in script 02 (TCGA RSEM linear, CPTAC already log2)
LOG2_COHORTS <- "ucec_tcga_pan_can_atlas_2018"
check_scale <- function(x) {
  mx <- x %>% group_by(cohort) %>% summarise(mx = max(value, na.rm = TRUE), .groups = "drop")
  bad <- with(mx, (cohort %in% LOG2_COHORTS) != (mx > 50))
  if (any(bad)) stop("Unexpected RNA scale in: ", paste(mx$cohort[bad], collapse = ", ")) }

# ---- Hallmark gene sets (only if script 03 has run) -----------------------------
hm_file <- file.path(DIR_PROC, "hallmark_rna.rds"); has_hm <- file.exists(hm_file)
if (has_hm) {
  hm <- readRDS(hm_file); gl <- read.csv("01_data/metadata/hallmark_gene_lists.csv")
  # log2 as in script 02: fixed rule per cohort, stop if the scale is unexpected
  check_scale(hm)
  hm <- hm %>% mutate(value = ifelse(cohort %in% LOG2_COHORTS, log2(pmax(value, 0) + 1), value))
  hm <- hm %>% group_by(cohort, gene) %>% mutate(z = zs(value)) %>% ungroup()
  sc <- function(set) {
    g <- gl$gene[gl$set == set]
    hm %>% filter(gene %in% g, !is.na(z)) %>% group_by(sample_id) %>% summarise(s = mean(z), n_genes = n(), .groups = "drop")
  }
  e1 <- sc("HALLMARK_ESTROGEN_RESPONSE_EARLY"); e2 <- sc("HALLMARK_ESTROGEN_RESPONSE_LATE")
  d <- d %>% left_join(e1 %>% rename(hallmark_early = s, hm_early_n = n_genes), by = "sample_id") %>%
             left_join(e2 %>% rename(hallmark_late = s, hm_late_n = n_genes), by = "sample_id")
  message("Hallmark: genes early ", length(unique(gl$gene[gl$set == "HALLMARK_ESTROGEN_RESPONSE_EARLY"])),
          ", late ", length(unique(gl$gene[gl$set == "HALLMARK_ESTROGEN_RESPONSE_LATE"])))
} else message("Hallmark skipped (01_data/processed/hallmark_rna.rds missing, run script 03 first).")

# ---- L1CAM (only if script 04 has run): log2 as above, z-score within cohort ----------------
ex_file <- file.path(DIR_PROC, "extra_rna.rds"); has_ex <- file.exists(ex_file)
if (has_ex) {
  ex <- readRDS(ex_file)
  check_scale(ex)
  ex <- ex %>% mutate(value = ifelse(cohort %in% LOG2_COHORTS, log2(pmax(value, 0) + 1), value)) %>%
    group_by(cohort, gene) %>% mutate(z = zs(value)) %>% ungroup()
  exw <- ex %>% select(sample_id, gene, z) %>% distinct(sample_id, gene, .keep_all = TRUE) %>%
    pivot_wider(names_from = gene, values_from = z, names_prefix = "z_rna_")
  d <- d %>% left_join(exw, by = "sample_id")
  message("Additional genes: ", paste(unique(ex$gene), collapse = ", "))
} else message("Additional genes skipped (01_data/processed/extra_rna.rds missing, run script 04 first).")

dd <- d %>% filter(grp %in% c("A", "B", "C", "D")) %>% mutate(grp = droplevels(factor(grp)))

# Check: no value used in features, scores, tables or models is missing in groups A to D.
# If one is missing, the script stops instead of silently counting missing values as "absent".
need <- c("mut_TP53", "cna_TP53", "tmb", "histology",
          paste0("mut_", c("PTEN", "PIK3CA", "PIK3R1", "CTNNB1", "ARID1A", "KRAS", "PPP2R1A", "FBXW7")),
          paste0("cna_", c("CCNE1", "ERBB2", "MYC", "MDM2", "MDM4")),
          paste0("rna_", c(ER_GENES, PROLIF_GENES, P53_TARGETS)),
          if (has_hm) c("hallmark_early", "hallmark_late"), if (has_ex) "z_rna_L1CAM")
if (length(setdiff(need, names(dd)))) stop("Missing columns: ", paste(setdiff(need, names(dd)), collapse = ", "))
na_cnt <- sapply(need, function(v) sum(is.na(dd[[v]])))
if (any(na_cnt > 0)) stop("Missing values in groups A to D: ", paste(names(na_cnt)[na_cnt > 0], na_cnt[na_cnt > 0], sep = " = ", collapse = ", "))
if (any(is.na(dd$grade_high[dd$grp %in% c("A", "D")]))) stop("Grade missing in group A or D (sNSMP analysis)")

# ---- 1. Effect sizes ----------------------------------------------------------
cliff <- function(x, y) { x <- x[!is.na(x)]; y <- y[!is.na(y)]; if (!length(x) || !length(y)) return(NA_real_)
  r <- rank(c(x, y)); (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y)) * 2 - 1 }
cliff_ci <- function(x, y, B = 2000) { x <- x[!is.na(x)]; y <- y[!is.na(y)]; if (length(x) < 3 || length(y) < 3) return(c(NA, NA))
  b <- replicate(B, cliff(sample(x, replace = TRUE), sample(y, replace = TRUE))); quantile(b, c(.025, .975), na.rm = TRUE) }
effect <- function(var, ref, x_grp = "A") {
  x <- dd[[var]][dd$grp == x_grp]; y <- dd[[var]][dd$grp == ref]; x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (length(x) < 3 || length(y) < 3) return(NULL)
  w <- suppressWarnings(wilcox.test(x, y, conf.int = TRUE, exact = FALSE)); ci <- cliff_ci(x, y)
  data.frame(variable = var, comparison = paste0(x_grp, " vs ", ref), n_A = length(x), n_ref = length(y),
             median_A = round(median(x), 2), median_ref = round(median(y), 2),
             hodges_lehmann = round(unname(w$estimate), 2), hl_ci_low = round(w$conf.int[1], 2), hl_ci_high = round(w$conf.int[2], 2),
             cliffs_delta = round(cliff(x, y), 2), delta_ci_low = round(ci[1], 2), delta_ci_high = round(ci[2], 2), p_wilcoxon = signif(w$p.value, 2))
}
vars <- c("er_prog", "z_rna_ESR1", "z_rna_PGR", "z_rna_GREB1", "z_rna_XBP1", "z_rna_CA12", "prolif", "p53_target",
          "prolif_without_CCNE1", "p53_target_without_MDM2",
          if (has_hm) c("hallmark_early", "hallmark_late"),
          "z_prot_ESR1", "z_prot_PGR", if (has_ex) "z_rna_L1CAM")
vars <- vars[vars %in% names(dd)]
# A vs B, A vs D and, as a reference, B vs D (shows how well a score separates the two reference groups)
ef <- bind_rows(lapply(vars, function(v) bind_rows(effect(v, "B"), effect(v, "D"), effect(v, "D", x_grp = "B"))))
write.csv(ef, file.path(DIR_TAB, "effect_sizes_A_vs_B_D.csv"), row.names = FALSE)
# the same analysis in endometrioid tumors only
dd_all <- dd; dd <- dd_all %>% filter(endometrioid %in% TRUE)
ef2 <- bind_rows(lapply(vars, function(v) bind_rows(effect(v, "B"), effect(v, "D")))); ef2$subset <- "endometrioid only"
write.csv(ef2, file.path(DIR_TAB, "effect_sizes_A_vs_B_D_endometrioid.csv"), row.names = FALSE)

# ---- 1c. Sensitivity analyses: grade and cohort ----------------------------------------
# Is A vs D only high grade vs low grade?
subsets <- list(
  "high grade only"       = quote(grade_high %in% TRUE),
  "endometrioid grade 3"  = quote(endometrioid %in% TRUE & grade_high %in% TRUE),
  "TCGA only"             = quote(cohort == "ucec_tcga_pan_can_atlas_2018"))
sens_vars <- intersect(c("er_prog", "z_rna_ESR1", "z_rna_PGR", "hallmark_early", "hallmark_late", "p53_target", "prolif",
                        "z_prot_ESR1", "z_prot_PGR", "z_rna_L1CAM"), vars)
ef3 <- bind_rows(lapply(names(subsets), function(nm) {
  dd <<- dd_all %>% filter(!!subsets[[nm]])
  r <- bind_rows(lapply(sens_vars, function(v) bind_rows(effect(v, "B"), effect(v, "D"))))
  if (nrow(r)) r$subset <- nm
  r }))
dd <- dd_all
write.csv(bind_rows(ef2, ef3), file.path(DIR_TAB, "effect_sizes_sensitivity.csv"), row.names = FALSE)
print(ef3 %>% filter(variable %in% c("er_prog", "hallmark_early")) %>%
        select(subset, variable, comparison, n_A, n_ref, cliffs_delta, delta_ci_low, delta_ci_high))

# ---- 1d. Adjusted models -----------------------------------------------------------------
# Linear model on the z-scores: group plus grade, histology (endometrioid, serous, other) and cohort.
# Exploratory, group A has only 25 tumors.
dd <- dd %>% mutate(hist3 = factor(case_when(serous %in% TRUE ~ "serous", endometrioid %in% TRUE ~ "endometrioid", TRUE ~ "other"),
                                   levels = c("endometrioid", "serous", "other")))
adj <- bind_rows(lapply(intersect(c("er_prog", "hallmark_early", "hallmark_late", "p53_target", "prolif",
                                    "z_prot_ESR1", "z_prot_PGR", "z_rna_L1CAM"), vars), function(v)
  bind_rows(lapply(c("D", "B"), function(ref) {
    x <- dd %>% filter(grp %in% c("A", ref), !is.na(.data[[v]]), !is.na(grade_high)) %>% mutate(grpA = as.integer(grp == "A"))
    fo <- as.formula(paste(v, "~ grpA + grade_high + hist3 + cohort"))
    m <- lm(fo, data = x); ci <- confint(m)["grpA", ]
    m0 <- lm(as.formula(paste(v, "~ grpA + cohort")), data = x); ci0 <- confint(m0)["grpA", ]
    data.frame(variable = v, comparison = paste0("A vs ", ref), n_A = sum(x$grpA), n_ref = sum(!x$grpA),
               difference_cohort_only = round(coef(m0)["grpA"], 2), ci0_low = round(ci0[1], 2), ci0_high = round(ci0[2], 2),
               adjusted_for = "grade, histology, cohort",
               difference = round(coef(m)["grpA"], 2), ci_low = round(ci[1], 2), ci_high = round(ci[2], 2),
               p = signif(summary(m)$coefficients["grpA", 4], 2))
  }))))
write.csv(adj, file.path(DIR_TAB, "effect_adjusted_grade_histology.csv"), row.names = FALSE)
print(adj)

# ---- 2. Mutations and amplifications by group ---------------------------------------
mut_genes <- c("PTEN", "PIK3CA", "CTNNB1", "ARID1A", "KRAS", "PIK3R1", "PPP2R1A", "FBXW7")
amp_genes <- c("CCNE1", "ERBB2", "MYC", "MDM2", "MDM4")
feat <- dd %>% select(grp, cohort)
for (g in mut_genes) feat[[paste0("Mutation ", g)]] <- dd[[paste0("mut_", g)]]
for (g in amp_genes) { cv <- dd[[paste0("cna_", g)]]; feat[[paste0("Amplification ", g)]] <- ifelse(is.na(cv), NA, cv >= 2) }
fl <- feat %>% pivot_longer(-c(grp, cohort), names_to = "feature", values_to = "v") %>% filter(!is.na(v))
tab <- fl %>% group_by(feature, grp) %>% summarise(n = n(), n_pos = sum(v), pct = round(100 * mean(v), 1), .groups = "drop")
fp <- function(m, g2) { a <- fl %>% filter(feature == m, grp == "A"); b <- fl %>% filter(feature == m, grp == g2)
  if (!nrow(a) || !nrow(b)) return(NA_real_)
  signif(fisher.test(matrix(c(sum(a$v), sum(!a$v), sum(b$v), sum(!b$v)), 2))$p.value, 2) }
ms <- unique(tab$feature)
tw <- tab %>% mutate(cell = sprintf("%d/%d (%s%%)", n_pos, n, pct)) %>% select(feature, grp, cell) %>% pivot_wider(names_from = grp, values_from = cell)
tw$p_A_vs_B <- sapply(tw$feature, fp, g2 = "B"); tw$p_A_vs_D <- sapply(tw$feature, fp, g2 = "D")
write.csv(tw, file.path(DIR_TAB, "mutations_amplifications_by_group.csv"), row.names = FALSE)

# ---- 3. Features of individual tumors in group A -------------------------------------
ec <- dd
mid <- function(var) { b <- median(ec[[var]][ec$grp == "B"], na.rm = TRUE); dv <- median(ec[[var]][ec$grp == "D"], na.rm = TRUE); (b + dv) / 2 }
cut_p53 <- mid("p53_target"); cut_er <- mid("er_prog")
A <- dd %>% filter(grp == "A") %>% mutate(
  f_er_low = er_prog < cut_er, f_p53_low = p53_target < cut_p53,
  f_pi3k_etc = mut_PTEN | mut_CTNNB1 | mut_PIK3CA | mut_ARID1A | mut_KRAS,
  f_amp = cna_CCNE1 >= 2 | cna_ERBB2 >= 2 | cna_MYC >= 2 | cna_MDM2 >= 2 | cna_MDM4 >= 2,
  n_feat = f_er_low + f_p53_low + f_pi3k_etc + f_amp)
cnt <- A %>% count(n_feat) %>% mutate(percent = round(100 * n / sum(n), 1))
write.csv(cnt, file.path(DIR_TAB, "A_feature_count.csv"), row.names = FALSE)
write.csv(A %>% select(cohort, patient_id, er_prog, p53_target, prolif, starts_with("f_"), n_feat), file.path(DIR_TAB, "A_patient_features.csv"), row.names = FALSE)
message("Thresholds: hormone receptor score ", round(cut_er, 2), ", p53 target gene score ", round(cut_p53, 2))
print(cnt)

# ---- 3b. The same features in all groups ------------------------------------------
# The threshold lies midway between B and D. This reference is needed to interpret the counts in group A.
allf <- dd %>% mutate(
  f_er_low = er_prog < cut_er, f_p53_low = p53_target < cut_p53,
  f_pi3k_etc = mut_PTEN | mut_CTNNB1 | mut_PIK3CA | mut_ARID1A | mut_KRAS,
  f_amp = cna_CCNE1 >= 2 | cna_ERBB2 >= 2 | cna_MYC >= 2 | cna_MDM2 >= 2 | cna_MDM4 >= 2,
  n_feat = f_er_low + f_p53_low + f_pi3k_etc + f_amp)
prev <- allf %>% group_by(grp) %>% summarise(n = n(),
  pct_low_hormone = round(100 * mean(f_er_low, na.rm = TRUE)), pct_low_p53 = round(100 * mean(f_p53_low, na.rm = TRUE)),
  pct_pi3k_ctnnb1_arid1a_kras_pten = round(100 * mean(f_pi3k_etc)), pct_amp = round(100 * mean(f_amp)),
  pct_at_least_one = round(100 * mean(n_feat >= 1)), pct_at_least_two = round(100 * mean(n_feat >= 2)), .groups = "drop")
write.csv(prev, file.path(DIR_TAB, "feature_prevalence_by_group.csv"), row.names = FALSE)
print(prev)

# ---- 4. Heatmap: see script 08 (Figure3_A_patient_level.pdf) ----

# ---- 6. Scores by group, group C and sNSMP overlap -------------------------------------
dd <- dd_all
# 6a. All scores by group, including group C (median and IQR)
q <- function(x) { x <- x[!is.na(x)]; if (!length(x)) return(NA_character_)
  sprintf("%.2f (%.2f to %.2f), %d", median(x), quantile(x, .25), quantile(x, .75), length(x)) }
sbg <- bind_rows(lapply(vars, function(v) { r <- dd %>% group_by(grp) %>% summarise(w = q(.data[[v]]), .groups = "drop")
  data.frame(variable = v, t(setNames(r$w, as.character(r$grp))), check.names = FALSE) }))
write.csv(sbg, file.path(DIR_TAB, "scores_by_group_A_to_D.csv"), row.names = FALSE)
# 6b. Group C (n = 11) vs B and D, descriptive
efc <- bind_rows(lapply(vars, function(v) bind_rows(effect(v, "B", x_grp = "C"), effect(v, "D", x_grp = "C"))))
write.csv(efc, file.path(DIR_TAB, "effect_sizes_group_C.csv"), row.names = FALSE)
# 6c. Overlap with sNSMP risk groups: A and D are TP53 wild type, POLE wild type and MMR proficient, that is sequencing-defined NSMP.
#     Which share of sNSMP tumors with a low hormone receptor score or high grade is copy-number-high (A)?
cut_prot <- mid("z_prot_ESR1")
ns <- dd %>% filter(grp %in% c("A", "D")) %>% mutate(cnh = grp == "A",
  er_low_rna = er_prog < cut_er, er_low_prot = z_prot_ESR1 < cut_prot, hg = grade_high %in% TRUE)
ov <- function(lbl, keep) { x <- ns %>% filter(keep); data.frame(subset = lbl, n = nrow(x), n_A = sum(x$cnh),
  pct_A = round(100 * mean(x$cnh), 1), n_D = sum(!x$cnh)) }
ovt <- bind_rows(
  ov("all sNSMP (A+D)", rep(TRUE, nrow(ns))),
  ov("low hormone receptor score", ns$er_low_rna %in% TRUE),
  ov("low ER protein", ns$er_low_prot %in% TRUE),
  ov("high grade", ns$hg),
  ov("high grade and low hormone receptor score", ns$hg & ns$er_low_rna %in% TRUE),
  ov("high grade or low hormone receptor score", ns$hg | ns$er_low_rna %in% TRUE),
  ov("low grade and hormone receptor score not low", !ns$hg & ns$er_low_rna %in% FALSE))
write.csv(ovt, file.path(DIR_TAB, "nsmp_overlap_A_D.csv"), row.names = FALSE)
print(ovt)
# Share of A among sNSMP tumors with high grade or a low hormone receptor score vs the rest (Fisher)
hr <- ns$hg | ns$er_low_rna %in% TRUE; lr <- !ns$hg & ns$er_low_rna %in% FALSE
ft <- fisher.test(matrix(c(sum(ns$cnh & hr), sum(!ns$cnh & hr), sum(ns$cnh & lr), sum(!ns$cnh & lr)), 2, byrow = TRUE))
nsf <- data.frame(comparison = "high grade or low hormone receptor score vs low grade and hormone receptor score not low",
                  A_risk = sum(ns$cnh & hr), n_risk = sum(hr), A_rest = sum(ns$cnh & lr), n_rest = sum(lr),
                  odds_ratio = round(unname(ft$estimate), 1), ci_low = round(ft$conf.int[1], 1), ci_high = round(ft$conf.int[2], 1),
                  p = signif(ft$p.value, 2))
write.csv(nsf, file.path(DIR_TAB, "nsmp_overlap_fisher.csv"), row.names = FALSE)
print(nsf)


# ---- 7. Further models, TP53 variants and mutations ---------------------------------------
dd <- dd_all %>% mutate(hist3 = factor(case_when(serous %in% TRUE ~ "serous", endometrioid %in% TRUE ~ "endometrioid", TRUE ~ "other"),
                                       levels = c("endometrioid", "serous", "other")))
adj_vars <- intersect(c("er_prog", "hallmark_early", "hallmark_late", "p53_target", "prolif", "z_rna_L1CAM"), vars)
ci_row <- function(m, term) { ci <- unname(confint(m)[term, ]); c(est = unname(coef(m)[term]), lo = ci[1], hi = ci[2], p = summary(m)$coefficients[term, 4]) }

# 7a. Additionally adjusted for age
adj_age <- bind_rows(lapply(adj_vars, function(v) bind_rows(lapply(c("D", "B"), function(ref) {
  x <- dd %>% filter(grp %in% c("A", ref), !is.na(.data[[v]]), !is.na(grade_high), !is.na(age)) %>% mutate(grpA = as.integer(grp == "A"))
  r1 <- ci_row(lm(as.formula(paste(v, "~ grpA + grade_high + hist3 + cohort")), data = x), "grpA")
  r2 <- ci_row(lm(as.formula(paste(v, "~ grpA + grade_high + hist3 + cohort + age")), data = x), "grpA")
  data.frame(variable = v, comparison = paste0("A vs ", ref), n_A = sum(x$grpA), n_ref = sum(!x$grpA),
             without_age = round(r1["est"], 2), ci_low = round(r1["lo"], 2), ci_high = round(r1["hi"], 2),
             with_age = round(r2["est"], 2), ci_low_age = round(r2["lo"], 2), ci_high_age = round(r2["hi"], 2), p_with_age = signif(r2["p"], 2))
}))))
write.csv(adj_age, file.path(DIR_TAB, "effect_adjusted_with_age.csv"), row.names = FALSE)
print(adj_age)

# 7b. Model across groups A to D: CN-high, TP53 mutated and their interaction, adjusted for grade, histology and cohort
x22 <- dd %>% filter(grp %in% c("A", "B", "C", "D"), !is.na(grade_high)) %>% mutate(cn_high = as.integer(grp %in% c("A", "B")), tp53_mut = as.integer(grp %in% c("B", "C")))
int_tab <- bind_rows(lapply(adj_vars, function(v) {
  m <- lm(as.formula(paste(v, "~ cn_high * tp53_mut + grade_high + hist3 + cohort")), data = x22 %>% filter(!is.na(.data[[v]])))
  bind_rows(lapply(c("cn_high", "tp53_mut", "cn_high:tp53_mut"), function(t) { r <- ci_row(m, t)
    data.frame(variable = v, term = t, n = nobs(m), estimate = round(r["est"], 2), ci_low = round(r["lo"], 2), ci_high = round(r["hi"], 2), p = signif(r["p"], 2)) }))
}))
write.csv(int_tab, file.path(DIR_TAB, "cn_tp53_interaction.csv"), row.names = FALSE)
print(int_tab)

# 7c. TP53 variants in B and C. Classes: deep deletion, truncating or splice site, missense or in-frame in the DNA-binding domain
#     (codons 94 to 292, Joerger and Fersht 2008), otherwise uncertain
pos_aa <- function(pc) suppressWarnings(as.integer(sub("^[A-Z*]?([0-9]+).*$", "\\1", sub("^p\\.", "", pc))))
tp_class <- function(type, change, hd) {
  t <- unlist(strsplit(ifelse(is.na(type), "", type), "[;,|]")); p <- pos_aa(unlist(strsplit(ifelse(is.na(change), "", change), "[;,|]")))
  if (any(grepl("Nonsense|Frame_Shift|Splice_Site|Translation_Start|Nonstop", t))) return("truncating or splice site")
  if (any(grepl("Missense|In_Frame", t) & !is.na(p) & p >= 94 & p <= 292)) return("missense or in-frame in DNA-binding domain")
  if (isTRUE(hd) && !any(nzchar(t))) return("deep deletion")
  "uncertain (outside DNA-binding domain or splice region)" }
tpv <- dd %>% filter(grp %in% c("B", "C")) %>% select(sample_id, cohort, grp, tp53_type, tp53_change, tp53_vaf_max, cna_TP53, tp53_hd) %>%
  mutate(class = mapply(tp_class, tp53_type, tp53_change, tp53_hd),
         tp53_change = ifelse(!is.na(tp53_change) & grepl("^[A-Z*][0-9]", tp53_change) & !grepl("splice", tp53_change), paste0("p.", tp53_change), tp53_change))  # short HGVS notation
write.csv(tpv, file.path(DIR_TAB, "tp53_variants_B_C.csv"), row.names = FALSE)
print(table(tpv$class, tpv$grp))
uncertain <- tpv$sample_id[grepl("^uncertain", tpv$class)]
cliffd <- function(x, y) { x <- x[!is.na(x)]; y <- y[!is.na(y)]; mean(sign(outer(x, y, "-"))) }
sens_tp <- bind_rows(lapply(list("as published" = "keep", "uncertain B moved to A" = "move", "uncertain excluded" = "drop"), function(mode) {
  z <- dd %>% filter(grp %in% c("A", "B", "D")) %>% mutate(g2 = as.character(grp))
  if (mode == "move") z$g2[z$sample_id %in% uncertain & z$g2 == "B"] <- "A"
  if (mode == "drop") z <- z %>% filter(!sample_id %in% uncertain)
  bind_rows(lapply(c("er_prog", "z_rna_L1CAM"), function(v) bind_rows(lapply(c("D", "B"), function(ref) {
    x <- z %>% filter(g2 %in% c("A", ref), !is.na(.data[[v]]), !is.na(grade_high)) %>% mutate(grpA = as.integer(g2 == "A"))
    r <- ci_row(lm(as.formula(paste(v, "~ grpA + grade_high + hist3 + cohort")), data = x), "grpA")
    data.frame(mode = mode, variable = v, comparison = paste0("A vs ", ref), n_A = sum(x$grpA),
               cliffs_delta = round(cliffd(x[[v]][x$grpA == 1], x[[v]][x$grpA == 0]), 2),
               adjusted = round(r["est"], 2), ci_low = round(r["lo"], 2), ci_high = round(r["hi"], 2)) }))))
}), .id = "scenario")
write.csv(sens_tp, file.path(DIR_TAB, "tp53_sensitivity.csv"), row.names = FALSE)
print(sens_tp)

# 7d. Mutations: odds ratios with 95% CI, Benjamini-Hochberg FDR over all 26 tests of Table 2,
#     driver filter (KRAS, CTNNB1, PTEN, ARID1A), endometrioid tumors only
fp_full <- function(m, g2) { a <- fl %>% filter(feature == m, grp == "A"); b <- fl %>% filter(feature == m, grp == g2)
  ft <- fisher.test(matrix(c(sum(a$v), sum(!a$v), sum(b$v), sum(!b$v)), 2)); c(or = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value) }
or_tab <- bind_rows(lapply(ms, function(m) bind_rows(lapply(c("B", "D"), function(g2) { r <- fp_full(m, g2)
  data.frame(feature = m, comparison = paste0("A vs ", g2), OR = signif(r["or"], 3), ci_low = signif(r["lo"], 3), ci_high = signif(r["hi"], 3), p = r["p"]) }))))
or_tab$q_BH <- p.adjust(or_tab$p, method = "BH")
raw_mut <- bind_rows(lapply(c("ucec_tcga_pan_can_atlas_2018", "ucec_cptac_2020"), function(st) {
  f <- file.path("01_data/raw", paste0(st, "_raw.rds")); if (file.exists(f)) readRDS(f)$mutations else NULL }))
drv <- raw_mut %>% filter(gene %in% c("KRAS", "CTNNB1", "PTEN", "ARID1A"), nonsyn %in% TRUE) %>% mutate(p = pos_aa(proteinChange),
  driver = case_when(gene == "KRAS" ~ p %in% c(12, 13, 59, 61, 117, 146),
                      gene == "CTNNB1" ~ !is.na(p) & p >= 32 & p <= 45 & grepl("Missense|In_Frame", mutationType),
                      gene %in% c("PTEN", "ARID1A") ~ grepl("Nonsense|Frame_Shift|Splice_Site", mutationType))) %>%
  group_by(sampleId, gene) %>% summarise(driver = any(driver), .groups = "drop")
drv_tab <- bind_rows(lapply(c("KRAS", "CTNNB1", "PTEN", "ARID1A"), function(g) {
  z <- dd %>% mutate(mut = .data[[paste0("mut_", g)]], driver = sample_id %in% drv$sampleId[drv$gene == g & drv$driver])
  cnt <- function(x) sprintf("%d/%d", sum(x$driver), nrow(x))
  pe <- function(x, g2) { a <- x %>% filter(grp == "A"); b <- x %>% filter(grp == g2)
    signif(fisher.test(matrix(c(sum(a$driver), sum(!a$driver), sum(b$driver), sum(!b$driver)), 2))$p.value, 2) }
  ze <- z %>% filter(endometrioid %in% TRUE)
  data.frame(gene = g, A_all = sum(z$mut[z$grp == "A"]), A_driver = cnt(z %>% filter(grp == "A")), B_driver = cnt(z %>% filter(grp == "B")),
             D_driver = cnt(z %>% filter(grp == "D")), p_driver_A_vs_B = pe(z, "B"), p_driver_A_vs_D = pe(z, "D"),
             endometrioid_A = cnt(ze %>% filter(grp == "A")), endometrioid_B = cnt(ze %>% filter(grp == "B")), endometrioid_D = cnt(ze %>% filter(grp == "D")),
             p_endometrioid_A_vs_B = pe(ze, "B"), p_endometrioid_A_vs_D = pe(ze, "D")) }))
write.csv(or_tab %>% mutate(p = signif(p, 2), q_BH = signif(q_BH, 2)), file.path(DIR_TAB, "mutations_or_fdr.csv"), row.names = FALSE)
write.csv(drv_tab, file.path(DIR_TAB, "mutations_drivers_endometrioid.csv"), row.names = FALSE)
print(or_tab %>% filter(q_BH < 0.1 | p < 0.05)); print(drv_tab)
message("07 section 7 done")

# ---- 8. Descriptive statistics of all continuous variables (Supplementary Table S15) ----------------
f_pan <- file.path("01_data/raw", "ucec_tcga_pan_can_atlas_2018_raw.rds")
if (!"aneuploidy" %in% names(dd_all) && file.exists(f_pan)) {
  sc <- readRDS(f_pan)$sample_clinical
  if ("ANEUPLOIDY_SCORE" %in% names(sc)) dd_all <- dd_all %>% left_join(sc %>% transmute(sample_id = sampleId,
    aneuploidy = suppressWarnings(as.numeric(ANEUPLOIDY_SCORE))), by = "sample_id")
}
desc_vars <- c(age = "Age (years)", fga = "Fraction genome altered", aneuploidy = "Aneuploidy score (TCGA only)",
               tmb = "Tumor mutational burden (mutations per Mb)", er_prog = "Hormone receptor score",
               z_rna_ESR1 = "ESR1 (z)", z_rna_PGR = "PGR (z)", z_rna_GREB1 = "GREB1 (z)", z_rna_XBP1 = "XBP1 (z)", z_rna_CA12 = "CA12 (z)",
               hallmark_early = "Hallmark estrogen response early", hallmark_late = "Hallmark estrogen response late",
               z_prot_ESR1 = "ER protein (z)", z_prot_PGR = "PR protein (z)", z_rna_L1CAM = "L1CAM (z)",
               p53_target = "p53 target gene score", prolif = "Proliferation score")
desc_vars <- desc_vars[names(desc_vars) %in% names(dd_all)]
desc_tab <- bind_rows(lapply(names(desc_vars), function(v) dd_all %>% filter(!is.na(.data[[v]])) %>% group_by(grp) %>%
  summarise(variable = desc_vars[[v]], n = n(), mean = round(mean(.data[[v]]), 2), sd = round(sd(.data[[v]]), 2),
            median = round(median(.data[[v]]), 2), q25 = round(quantile(.data[[v]], .25), 2), q75 = round(quantile(.data[[v]], .75), 2),
            min = round(min(.data[[v]]), 2), max = round(max(.data[[v]]), 2),
            .groups = "drop"))) %>% select(variable, grp, everything())
write.csv(desc_tab, file.path(DIR_TAB, "descriptive_continuous_by_group.csv"), row.names = FALSE)
message("07 section 8 done: ", nrow(desc_tab), " rows")

# ---- 9. Correlation of RNA and protein (Supplementary Table S1) ---------------------------
# Spearman correlation over all tumors in groups A to D with RNA and protein, z-scores within cohort
rp <- bind_rows(lapply(c("ESR1", "PGR"), function(g) {
  x <- dd_all %>% filter(!is.na(.data[[paste0("z_rna_", g)]]), !is.na(.data[[paste0("z_prot_", g)]]))
  ct <- suppressWarnings(cor.test(x[[paste0("z_rna_", g)]], x[[paste0("z_prot_", g)]], method = "spearman", exact = FALSE))
  data.frame(protein = c(ESR1 = "ER", PGR = "PR")[[g]], gene = g, n = nrow(x),
             spearman_rho = round(unname(ct$estimate), 2), p = signif(ct$p.value, 2)) }))
write.csv(rp, file.path(DIR_TAB, "rna_protein_correlation.csv"), row.names = FALSE)
print(rp)
