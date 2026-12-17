#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 02_build_analysis_table.R
# Reads 01_data/processed/ec_cohorts.rds (from script 01) and builds the analysis table
# 01_data/processed/ec_analysis_table.rds used by all later scripts.
#
# Cohorts: TCGA-UCEC PanCancer Atlas and CPTAC-UCEC, which provide the published copy-number cluster.
#
# Groups (defined a priori):
#   E  POLE-mutated or mismatch repair-deficient by the published subtype (POLE, MSI), excluded
#   A  CN-high and TP53 wild type   (CN-high-TP53wt)
#   B  CN-high and TP53 mutated     (CN-high-TP53mut)
#   C  CN-low and TP53 mutated      (CN-low-TP53mut)
#   D  CN-low and TP53 wild type    (CN-low-TP53wt)
# CN-high and CN-low come from the published cluster (TCGA SUBTYPE, CPTAC CNV_high/CNV_low).
# Tumors without a published cluster are excluded.
# TP53 altered: nonsynonymous or splice-site mutation, or deep deletion (GISTIC -2).
#
# Run from the project folder: Rscript 02_scripts/02_build_analysis_table.R
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
})

DIR_PROC <- "01_data/processed"
DIR_LOG  <- "03_results/logs"
for (dd_ in c(DIR_PROC, DIR_LOG)) dir.create(dd_, recursive = TRUE, showWarnings = FALSE)
set.seed(20261204)

COHORTS <- c("ucec_tcga_pan_can_atlas_2018", "ucec_cptac_2020")

x <- readRDS(file.path(DIR_PROC, "ec_cohorts.rds"))
d <- x$cohorts %>% filter(cohort %in% COHORTS)

# ---- Helper functions --------------------------------------------------------

ensure_cols <- function(df, cols, type = NA_real_) {
  for (cc in cols) if (!cc %in% names(df)) df[[cc]] <- type
  df
}
zs <- function(v) {
  if (sum(!is.na(v)) < 3) return(rep(NA_real_, length(v)))
  s <- sd(v, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(NA_real_, length(v)))
  as.numeric(scale(v))
}

mut_genes <- c("TP53", "POLE", "PTEN", "PIK3CA", "ARID1A", "PPP2R1A", "FBXW7", "CTNNB1", "KRAS", "PIK3R1")
d <- ensure_cols(d, c("cna_TP53", "cna_CCNE1", "cna_ERBB2", "cna_MYC", "cna_PTEN",
                      "rna_ESR1", "rna_PGR", "rna_GREB1", "rna_XBP1", "rna_CA12",
                      "prot_ESR1", "prot_PGR", "tp53_vaf_max", "fga", "tmb", "age", "os_months", "pfs_months"))
d <- ensure_cols(d, paste0("mut_", mut_genes), NA)
d <- ensure_cols(d, c("tp53_type", "tp53_change", "subtype_raw", "grade", "stage", "histology",
                      "os_status", "pfs_status"), NA_character_)

# RNA on log2 scale: TCGA PanCancer provides linear RSEM values, which are log2(x + 1) transformed, CPTAC is already log2.
# Fixed rule per cohort. If the scale does not match (a maximum above 50 means linear), the script stops.
LOG2_COHORTS <- "ucec_tcga_pan_can_atlas_2018"
rna_cols <- grep("^rna_", names(d), value = TRUE)
rna_max <- d %>% group_by(cohort) %>%
  summarise(mx = suppressWarnings(max(unlist(across(all_of(rna_cols))), na.rm = TRUE)), .groups = "drop")
bad <- with(rna_max, (cohort %in% LOG2_COHORTS) != (mx > 50))
if (any(bad)) stop("Unexpected RNA scale in: ", paste(rna_max$cohort[bad], collapse = ", "))
for (cc in rna_cols) d[[cc]] <- ifelse(d$cohort %in% LOG2_COHORTS, log2(pmax(d[[cc]], 0) + 1), d[[cc]])

# ---- Quality rule: a TMB of 0 in exome data means missing mutation calls, not "TP53 wild type" ----
tmb0 <- !is.na(d$tmb) & d$tmb == 0
message("TMB 0 rule: ", sum(tmb0), " samples without reliable mutation calls (TP53 status set to NA)")
d$mut_TP53[tmb0] <- NA

# ---- Variables and groups ----------------------------------------------------

d <- d %>% mutate(
  tp53_hd  = !is.na(cna_TP53) & cna_TP53 <= -2,
  tp53_alt = case_when(is.na(mut_TP53) ~ NA, mut_TP53 | tp53_hd ~ TRUE, TRUE ~ FALSE),
  has_sub  = !is.na(subtype_raw) & grepl("^(UCEC_|CNV_|MSI|POLE)", subtype_raw, ignore.case = TRUE),
  hyper    = ifelse(has_sub, grepl("POLE|MSI", subtype_raw), NA),
  cnh      = ifelse(has_sub, grepl("CN_HIGH|CNV_HIGH", subtype_raw, ignore.case = TRUE), NA)
)

make_group <- function(cnh, tp53, hyper) {
  g <- case_when(
    is.na(cnh) | is.na(tp53) | is.na(hyper) ~ NA_character_,
    hyper ~ "E",
    cnh & !tp53 ~ "A",
    cnh & tp53 ~ "B",
    !cnh & tp53 ~ "C",
    TRUE ~ "D")
  factor(g, levels = c("A", "B", "C", "D", "E"))
}
d$grp <- make_group(d$cnh, d$tp53_alt, d$hyper)

# Checks: only known subtypes, and no value needed for the grouping is missing in groups A to D
KNOWN_SUBTYPES <- c("UCEC_CN_HIGH", "UCEC_CN_LOW", "UCEC_MSI", "UCEC_POLE", "CNV_high", "CNV_low", "MSI-H", "POLE")
unk <- setdiff(unique(na.omit(d$subtype_raw)), KNOWN_SUBTYPES)
if (length(unk)) stop("Unknown subtypes: ", paste(unk, collapse = ", "))
grp_ad <- d$grp %in% c("A", "B", "C", "D")
na_cnt <- sapply(c("mut_TP53", "cna_TP53", "tmb", "histology", "subtype_raw"), function(v) sum(is.na(d[[v]][grp_ad])))
if (any(na_cnt > 0)) stop("Missing values in groups A to D: ", paste(names(na_cnt)[na_cnt > 0], na_cnt[na_cnt > 0], sep = " = ", collapse = ", "))
# Histology must be specific (endometrioid, serous or mixed), otherwise it would silently become "other"
unspez <- unique(d$histology[grp_ad & !grepl("endometrioid|serous|mixed", d$histology, ignore.case = TRUE)])
if (length(unspez)) stop("Unspecific histology in groups A to D: ", paste(unspez, collapse = ", "))

# Serous carcinomas without a reported grade (CPTAC) count as high grade, because serous carcinoma is high grade by definition.
d <- d %>% mutate(
  serous       = ifelse(is.na(histology), NA, grepl("serous", histology, ignore.case = TRUE)),
  endometrioid = ifelse(is.na(histology), NA, grepl("endometrioid", histology, ignore.case = TRUE)),
  grade_high   = case_when(!is.na(grade) ~ grepl("(^|[^0-9])3($|[^0-9])|high", grade, ignore.case = TRUE),
                           serous %in% TRUE ~ TRUE, TRUE ~ NA),
  stage_adv    = ifelse(is.na(stage), NA, grepl("III|IV", stage)),
  amp_ccne1    = ifelse(is.na(cna_CCNE1), NA, cna_CCNE1 >= 2),
  amp_erbb2    = ifelse(is.na(cna_ERBB2), NA, cna_ERBB2 >= 2),
  amp_myc      = ifelse(is.na(cna_MYC), NA, cna_MYC >= 2)
)

# ---- z-scores within cohort (hormone receptor genes and protein) -------------
d <- d %>% group_by(cohort) %>% mutate(
  z_rna_ESR1 = zs(rna_ESR1), z_rna_PGR = zs(rna_PGR), z_rna_GREB1 = zs(rna_GREB1),
  z_rna_XBP1 = zs(rna_XBP1), z_rna_CA12 = zs(rna_CA12),
  z_prot_ESR1 = zs(prot_ESR1), z_prot_PGR = zs(prot_PGR)) %>% ungroup()

print(table(d$cohort, d$grp, useNA = "ifany"))
saveRDS(d, file.path(DIR_PROC, "ec_analysis_table.rds"))
writeLines(capture.output(sessionInfo()), file.path(DIR_LOG, "sessionInfo_analysis.txt"))
message("Done: 01_data/processed/ec_analysis_table.rds")
