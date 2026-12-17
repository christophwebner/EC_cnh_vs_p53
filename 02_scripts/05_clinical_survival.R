#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 05_clinical_survival.R
# Table 1 (clinicopathological characteristics), Supplementary Figure S2 (genomic instability),
# Supplementary Figure S3 (individual p53 target genes), Supplementary Figure S4 (histology, grade, stage),
# survival in TCGA (Supplementary Tables S7 and S14) and age by copy-number and TP53 status (Supplementary Table S10).
# Reads 01_data/processed/ec_analysis_table.rds (from script 02).
# FIGO stage for TCGA comes from the original TCGA-UCEC study (ucec_tcga_raw.rds), because the PanCancer
# Atlas does not contain it.
#
# Run from the project folder: Rscript 02_scripts/05_clinical_survival.R
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(survival)
})

DIR_PROC <- "01_data/processed"; DIR_RAW <- "01_data/raw"
DIR_TAB <- "03_results/tables"; DIR_FIG <- "03_results/figures"
for (dd_ in c(DIR_TAB, DIR_FIG)) dir.create(dd_, recursive = TRUE, showWarnings = FALSE)
tab_path <- function(f) file.path(DIR_TAB, f)
fig_path <- function(f) file.path(DIR_FIG, f)
set.seed(20261205)

# Group names written out in the figures, TP53 in italics (plotmath), on two lines for axes
GRP_PM <- c(A = '"CN-high-"*italic("TP53")*"wt"', B = '"CN-high-"*italic("TP53")*"mut"', C = '"CN-low-"*italic("TP53")*"mut"', D = '"CN-low-"*italic("TP53")*"wt"')
GRP_2L <- c(A = 'atop("CN-high-", italic("TP53")*"wt")', B = 'atop("CN-high-", italic("TP53")*"mut")', C = 'atop("CN-low-", italic("TP53")*"mut")', D = 'atop("CN-low-", italic("TP53")*"wt")')
GROUP_LABELS <- parse(text = GRP_PM)
axis_2l <- function(x) parse(text = GRP_2L[x])
# PDF device: cairo_pdf or, on macOS, quartz render hyphens correctly (pdf() turns them into minus signs).
# Each device is tested with a temporary file first, because cairo_pdf can fail silently on macOS without XQuartz.
dev_works <- function(dev) {
  f <- tempfile(fileext = ".pdf"); n0 <- length(grDevices::dev.list())
  ok <- tryCatch(suppressWarnings({ dev(f, width = 3, height = 3); length(grDevices::dev.list()) > n0 }), error = function(e) FALSE)
  if (ok) { graphics::plot.new(); grDevices::dev.off(); ok <- file.exists(f) && file.size(f) > 0 }
  ok
}
quartz_pdf <- function(filename, width = 7, height = 7, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
PDFDEV <- if (capabilities("cairo") && dev_works(grDevices::cairo_pdf)) grDevices::cairo_pdf else
  if (capabilities("aqua") && dev_works(quartz_pdf)) quartz_pdf else grDevices::pdf
message("PDF device: ", if (identical(PDFDEV, grDevices::cairo_pdf)) "cairo_pdf" else if (identical(PDFDEV, quartz_pdf)) "quartz" else "pdf (hyphens as minus signs)")
GROUP_COLS <- c(A = "#D55E00", B = "#0072B2", C = "#009E73", D = "#999999")
theme_paper <- theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "bottom")

zs <- function(v) {
  if (sum(!is.na(v)) < 3) return(rep(NA_real_, length(v)))
  s <- sd(v, na.rm = TRUE); if (is.na(s) || s == 0) return(rep(NA_real_, length(v)))
  (v - mean(v, na.rm = TRUE)) / s
}

# ---- 1. Data -----------------------------------------------------------------

d <- readRDS(file.path(DIR_PROC, "ec_analysis_table.rds"))
d <- d %>% filter(grp %in% c("A", "B", "C", "D")) %>%
  mutate(grp = factor(as.character(grp), levels = c("A", "B", "C", "D")))

# FIGO stage for TCGA from the original TCGA-UCEC study (same patients)
f_leg <- file.path(DIR_RAW, "ucec_tcga_raw.rds")
if (file.exists(f_leg)) {
  leg <- readRDS(f_leg)$patient_clinical
  if ("CLINICAL_STAGE" %in% names(leg)) {
    st <- leg %>% transmute(patient_id = patientId, stage_leg = CLINICAL_STAGE)
    d <- d %>% left_join(st, by = "patient_id") %>%
      mutate(stage = ifelse(is.na(stage) | stage == "", stage_leg, stage),
             stage_adv = ifelse(is.na(stage), NA, grepl("III|IV", stage)))
  }
}
# Aneuploidy score (TCGA PanCancer Atlas only)
f_pan <- file.path(DIR_RAW, "ucec_tcga_pan_can_atlas_2018_raw.rds")
d$aneuploidy <- NA_real_
if (file.exists(f_pan)) {
  sc <- readRDS(f_pan)$sample_clinical
  if ("ANEUPLOIDY_SCORE" %in% names(sc)) {
    an <- sc %>% transmute(sample_id = sampleId, an = suppressWarnings(as.numeric(ANEUPLOIDY_SCORE)))
    d <- d %>% left_join(an, by = "sample_id") %>% mutate(aneuploidy = an) %>% select(-an)
  }
}

if (any(is.na(d$histology))) stop("Histology missing in groups A to D")
d <- d %>% mutate(
  hist3 = case_when(serous ~ "serous", endometrioid ~ "endometrioid", TRUE ~ "other"),
  hist3 = factor(hist3, levels = c("endometrioid", "serous", "other")),
  g3 = grade_high
)

message("Tumors: ", nrow(d), " | stage available: ", sum(!is.na(d$stage_adv)),
        " | aneuploidy score available: ", sum(!is.na(d$aneuploidy)))

# ---- 2. Table 1 ---------------------------------------------------------------

n_pct <- function(x) sprintf("%d (%.0f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
fisher_p <- function(df, var, g1, g2) {
  x <- df %>% filter(grp %in% c(g1, g2), !is.na(.data[[var]]))
  if (n_distinct(x$grp) < 2) return(NA_real_)
  tryCatch(fisher.test(table(x$grp, x[[var]]))$p.value, error = function(e) NA_real_)
}
wilcox_p <- function(df, var, g1, g2) {
  x <- df %>% filter(grp %in% c(g1, g2), !is.na(.data[[var]]))
  if (n_distinct(x$grp) < 2) return(NA_real_)
  tryCatch(wilcox.test(x[[var]] ~ droplevels(x$grp))$p.value, error = function(e) NA_real_)
}

bin_defs <- list(
  "Endometrioid" = quote(hist3 == "endometrioid"),
  "Serous" = quote(hist3 == "serous"),
  "Other histology" = quote(hist3 == "other"),
  "High grade" = quote(g3),
  "Stage III or IV" = quote(stage_adv)
)

rows <- list()
for (nm in names(bin_defs)) {
  e <- d %>% mutate(v = eval(bin_defs[[nm]], d)); e$v <- as.logical(e$v)
  row <- c(characteristic = nm)
  for (g in c("A", "B", "C", "D")) {
    x <- e$v[e$grp == g]
    row[g] <- if (sum(!is.na(x)) == 0) "not available" else sprintf("%s, n=%d", n_pct(x), sum(!is.na(x)))
  }
  e2 <- e %>% mutate(vv = v)
  row["p A vs B"] <- signif(fisher_p(e2, "vv", "A", "B"), 2)
  row["p A vs D"] <- signif(fisher_p(e2, "vv", "A", "D"), 2)
  rows[[nm]] <- row
}
num_vars <- c("Age, years (median)" = "age", "Fraction genome altered (median)" = "fga", "Aneuploidy score (median, TCGA only)" = "aneuploidy",
              "TMB, mutations per Mb (median)" = "tmb")
for (nm in names(num_vars)) {
  v <- num_vars[[nm]]
  row <- c(characteristic = nm)
  for (g in c("A", "B", "C", "D")) {
    x <- d[[v]][d$grp == g]
    row[g] <- if (sum(!is.na(x)) == 0) "not available" else sprintf("%.2f [IQR %.2f to %.2f], n=%d", median(x, na.rm = TRUE),
                                      quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE), sum(!is.na(x)))
  }
  row["p A vs B"] <- signif(wilcox_p(d, v, "A", "B"), 2)
  row["p A vs D"] <- signif(wilcox_p(d, v, "A", "D"), 2)
  rows[[nm]] <- row
}
tab1 <- bind_rows(lapply(rows, function(r) as.data.frame(as.list(r), check.names = FALSE, stringsAsFactors = FALSE)))
write.csv(tab1, tab_path("table1_baseline_A_B_C_D.csv"), row.names = FALSE)

# ---- 3. Supplementary Figure S4: clinical composition ------------------------

comp <- bind_rows(
  d %>% count(grp, category = as.character(hist3)) %>% mutate(panel = "Histology"),
  d %>% filter(!is.na(g3)) %>% count(grp, category = ifelse(g3, "High grade", "Low grade")) %>% mutate(panel = "Grade"),
  d %>% filter(!is.na(stage_adv)) %>% count(grp, category = ifelse(stage_adv, "Stage III or IV", "Stage I or II")) %>% mutate(panel = "Stage")
) %>% group_by(panel, grp) %>% mutate(share = n / sum(n), total = sum(n)) %>% ungroup()
comp$category <- factor(comp$category, levels = c("endometrioid", "serous", "other", "Low grade", "High grade", "Stage I or II", "Stage III or IV"))
comp$panel <- factor(comp$panel, levels = c("Histology", "Grade", "Stage"))
p_comp <- ggplot(comp, aes(x = grp, y = share, fill = category)) +
  geom_col(width = 0.75, colour = "white") +
  geom_text(aes(label = ifelse(share < 0.04, "", n)), position = position_stack(vjust = 0.5), size = 3, colour = "white") +
  facet_wrap(~ panel) +
  scale_x_discrete(labels = axis_2l) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_fill_manual(values = c("endometrioid" = "#4D4D4D", "serous" = "#B2182B", "other" = "#BABABA",
                               "Low grade" = "#92C5DE", "High grade" = "#2166AC",
                               "Stage I or II" = "#FDB863", "Stage III or IV" = "#B35806")) +
  labs(x = NULL, y = "Proportion of tumors", fill = NULL,
       caption = "Numbers in bars: number of patients. TCGA and CPTAC combined. Tumors with missing grade or stage are not shown in that panel.") +
  theme_paper + guides(fill = guide_legend(nrow = 1))
ggsave(fig_path("FigureS4_clinical_composition.pdf"), p_comp, width = 11, height = 4.6, device = PDFDEV)

# ---- 4. Supplementary Figure S2: genomic instability ------------------------

gen <- d %>% select(grp, `Fraction genome altered` = fga, `Aneuploidy score (TCGA only)` = aneuploidy) %>%
  pivot_longer(-grp, names_to = "measure", values_to = "value") %>% filter(!is.na(value)) %>%
  mutate(measure = factor(measure, levels = c("Fraction genome altered", "Aneuploidy score (TCGA only)")))
p_gen <- ggplot(gen, aes(x = grp, y = value, colour = grp)) +
  geom_jitter(width = 0.18, height = 0, alpha = 0.55, size = 1.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.55, colour = "black", linewidth = 0.3) +
  facet_wrap(~ measure, scales = "free_y") +
  scale_colour_manual(values = GROUP_COLS, breaks = c("A", "B", "C", "D"), labels = GROUP_LABELS) +
  labs(x = NULL, y = NULL, colour = NULL, caption = "Bars: median.") +
  theme_paper + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.text = element_text(hjust = 0)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 2.5)))
ggsave(fig_path("FigureS2_genome_instability.pdf"), p_gen, width = 8, height = 4.6, device = PDFDEV)

# ---- 5. Supplementary Figure S3: individual p53 target genes -----------------

P53_TARGETS <- c("CDKN1A", "MDM2", "BAX", "GADD45A", "PLK3", "SESN1", "ZMAT3", "TP53I3", "DDB2", "BTG2", "XPC", "FAS", "TNFRSF10B", "RRM2B")
cols <- intersect(paste0("rna_", P53_TARGETS), names(d))
zlong <- d %>% filter(grp %in% c("A", "B", "D")) %>%
  select(cohort, grp, all_of(cols)) %>%
  mutate(across(all_of(cols), ~ ave(.x, cohort, FUN = zs))) %>%
  pivot_longer(all_of(cols), names_to = "gene", values_to = "z") %>%
  mutate(gene = sub("^rna_", "", gene)) %>% filter(!is.na(z)) %>%
  group_by(gene, grp) %>% summarise(median_z = median(z), .groups = "drop")
ord <- zlong %>% filter(grp == "B") %>% arrange(median_z) %>% pull(gene)
zlong$gene <- factor(zlong$gene, levels = ord)
write.csv(zlong, tab_path("p53_target_genes_median_z.csv"), row.names = FALSE)
p_t <- ggplot(zlong, aes(x = grp, y = gene, fill = median_z)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.1f", round(median_z, 1) + 0)), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Median z-score") +
  scale_x_discrete(labels = axis_2l, position = "top") + scale_y_discrete(labels = function(x) parse(text = paste0('italic("', x, '")'))) +
  labs(x = NULL, y = NULL) +
  theme_paper + theme(legend.key.width = unit(1.2, "cm"), axis.line = element_blank(), axis.ticks = element_blank())
ggsave(fig_path("FigureS3_p53_target_genes.pdf"), p_t, width = 5.6, height = 5.6, device = PDFDEV)

# ---- 6. Survival (TCGA) -------------------------------------------------------

# OS and PFS are each taken from all TCGA patients. A missing status is not counted as censored,
# such patients drop out of the respective model (none is missing in groups A to D).
s <- d %>% filter(cohort == "ucec_tcga_pan_can_atlas_2018") %>%
  mutate(ev = ifelse(is.na(os_status), NA_integer_, as.integer(grepl("^1", os_status))))
if (any(is.na(s$os_months) | is.na(s$ev) | is.na(s$pfs_months) | is.na(s$pfs_status)))
  message("Note: missing OS or PFS data in TCGA groups A to D, these patients drop out of the respective model")

# Cox models for OS and PFS: unadjusted, adjusted for age, grade and stage, and in high-grade tumors only.
# Exploratory, few events in group A. The Kaplan-Meier plot (Figure 4) is drawn in script 08.
leg_st <- s %>% mutate(stage34 = stage_adv)
s2 <- leg_st %>% mutate(pfs_ev = ifelse(is.na(pfs_status), NA_integer_, as.integer(grepl("^1", pfs_status))), os_ev = ev)
cox_row <- function(df, g1, g2, time, event, endpoint, model, adj = NULL) {
  x <- df %>% filter(grp %in% c(g1, g2), !is.na(.data[[time]]), !is.na(.data[[event]])); x$grp <- factor(as.character(x$grp), levels = c(g2, g1))
  if (!is.null(adj)) x <- x %>% filter(if_all(all_of(adj), ~ !is.na(.x)))
  fo <- as.formula(paste0("Surv(", time, ", ", event, ") ~ grp", if (length(adj)) paste0(" + ", paste(adj, collapse = " + ")) else ""))
  m <- tryCatch(coxph(fo, data = x), error = function(e) NULL); if (is.null(m)) return(NULL)
  ci <- summary(m)$conf.int[1, ]
  data.frame(endpoint = endpoint, comparison = paste(g1, "vs", g2), model = model, n = m$n, events = m$nevent,
             events_group1 = sum(x[[event]][x$grp == g1]), HR = round(ci[1], 2), lo = round(ci[3], 2), hi = round(ci[4], 2))
}
cox_tab <- bind_rows(lapply(list(c("os_months", "os_ev", "OS"), c("pfs_months", "pfs_ev", "PFS")), function(e)
  bind_rows(lapply(list(c("A", "B"), c("A", "D")), function(g) bind_rows(
    cox_row(s2, g[1], g[2], e[1], e[2], e[3], "unadjusted"),
    cox_row(s2, g[1], g[2], e[1], e[2], e[3], "adjusted for age, grade, stage III or IV", c("age", "g3", "stage34")),
    cox_row(s2 %>% filter(g3 %in% TRUE), g[1], g[2], e[1], e[2], e[3], "high grade only"))))))
write.csv(cox_tab, tab_path("survival_cox_TCGA.csv"), row.names = FALSE)
print(cox_tab)

# Follow-up and events per group. Median follow-up by the reverse Kaplan-Meier method.
fu_tab <- s2 %>% filter(grp %in% c("A", "B", "C", "D")) %>% group_by(grp) %>% group_modify(function(x, k) {
  rk <- summary(survfit(Surv(os_months, 1 - os_ev) ~ 1, data = x %>% filter(!is.na(os_months), !is.na(os_ev))))$table
  data.frame(n = nrow(x), os_available = sum(!is.na(x$os_months)), os_events = sum(x$os_ev, na.rm = TRUE),
             pfs_available = sum(!is.na(x$pfs_months)), pfs_events = sum(x$pfs_ev[!is.na(x$pfs_months)], na.rm = TRUE),
             median_followup_months = round(unname(rk["median"]), 1)) }) %>% ungroup()
write.csv(fu_tab, tab_path("survival_followup_TCGA.csv"), row.names = FALSE)
print(fu_tab)

# Proportional hazards assumption: Schoenfeld residuals for each Cox model
ph_row <- function(df, g1, g2, time, event, endpoint, model, adj = NULL) {
  x <- df %>% filter(grp %in% c(g1, g2), !is.na(.data[[time]]), !is.na(.data[[event]])); x$grp <- factor(as.character(x$grp), levels = c(g2, g1))
  if (!is.null(adj)) x <- x %>% filter(if_all(all_of(adj), ~ !is.na(.x)))
  fo <- as.formula(paste0("Surv(", time, ", ", event, ") ~ grp", if (length(adj)) paste0(" + ", paste(adj, collapse = " + ")) else ""))
  m <- tryCatch(coxph(fo, data = x), error = function(e) NULL); if (is.null(m)) return(NULL)
  z <- tryCatch(cox.zph(m)$table, error = function(e) NULL); if (is.null(z)) return(NULL)
  data.frame(endpoint = endpoint, comparison = paste(g1, "vs", g2), model = model,
             p_group = signif(z[grep("^grp", rownames(z))[1], "p"], 2), p_global = signif(z["GLOBAL", "p"], 2))
}
ph_tab <- bind_rows(lapply(list(c("os_months", "os_ev", "OS"), c("pfs_months", "pfs_ev", "PFS")), function(e)
  bind_rows(lapply(list(c("A", "B"), c("A", "D")), function(g) bind_rows(
    ph_row(s2, g[1], g[2], e[1], e[2], e[3], "unadjusted"),
    ph_row(s2, g[1], g[2], e[1], e[2], e[3], "adjusted for age, grade, stage III or IV", c("age", "g3", "stage34")),
    ph_row(s2 %>% filter(g3 %in% TRUE), g[1], g[2], e[1], e[2], e[3], "high grade only"))))))
write.csv(ph_tab, tab_path("survival_ph_check_TCGA.csv"), row.names = FALSE)
print(ph_tab)

# Age: CN-high (A+B) vs CN-low (C+D), and TP53 mutated (B+C) vs wild type (A+D)
ag <- d %>% filter(!is.na(age)) %>% mutate(cnh = grp %in% c("A", "B"), tp53m = grp %in% c("B", "C"))
mdn <- function(x) sprintf("%.0f (IQR %.0f to %.0f), n = %d", median(x), quantile(x, .25), quantile(x, .75), length(x))
mlm <- lm(age ~ cnh + tp53m + cohort, data = ag); ci_lm <- confint(mlm)
age_tab <- data.frame(
  comparison = c("CN-high (A+B) vs CN-low (C+D)", "TP53 mutated (B+C) vs wild type (A+D)"),
  group1 = c(mdn(ag$age[ag$cnh]), mdn(ag$age[ag$tp53m])), group2 = c(mdn(ag$age[!ag$cnh]), mdn(ag$age[!ag$tp53m])),
  p_wilcoxon = signif(c(wilcox.test(age ~ cnh, data = ag)$p.value, wilcox.test(age ~ tp53m, data = ag)$p.value), 2),
  difference_years_lm_adjusted = round(coef(mlm)[c("cnhTRUE", "tp53mTRUE")], 1),
  ci_low = round(ci_lm[c("cnhTRUE", "tp53mTRUE"), 1], 1), ci_high = round(ci_lm[c("cnhTRUE", "tp53mTRUE"), 2], 1),
  p_lm = signif(summary(mlm)$coefficients[c("cnhTRUE", "tp53mTRUE"), 4], 2))
write.csv(age_tab, tab_path("age_cn_tp53.csv"), row.names = FALSE)
print(age_tab)

message("05 done. Tables and figures in 03_results.")
