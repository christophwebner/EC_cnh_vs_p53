#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 08_figures.R
# Figures 1 to 4 and Supplementary Figures S1 and S5.
#   Figure 1 case flow, Figure 2 effect sizes, Figure 3 heatmap of the 25 CN-high-TP53wt tumors,
#   Figure 4 Kaplan-Meier plots of overall survival (TCGA)
#   Supplementary Figure S1 ER, PR and L1CAM by group, Supplementary Figure S5 scores of individual tumors
# Needs the output of scripts 05, 06 and 07 (case_flow.csv, effect_sizes_A_vs_B_D.csv, survival_cox_TCGA.csv)
# and ec_analysis_table.rds.
#
# Run from the project folder: Rscript 02_scripts/08_figures.R
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(grid); library(survival) })
DIR_PROC <- "01_data/processed"; DIR_TAB <- "03_results/tables"; DIR_FIG <- "03_results/figures"
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)
set.seed(20261205)

COLS <- c(A = "#D55E00", B = "#0072B2", C = "#009E73", D = "#999999")
# Group names are written out in all figures, TP53 in italics (plotmath, parse = TRUE)
GRP_PM <- c(A = '"CN-high-"*italic("TP53")*"wt"', B = '"CN-high-"*italic("TP53")*"mut"', C = '"CN-low-"*italic("TP53")*"mut"', D = '"CN-low-"*italic("TP53")*"wt"')
pm <- function(k) parse(text = GRP_PM[k])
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
GLAB <- pm(c("A", "B", "C", "D"))
GENES_IT <- c("ESR1", "PGR", "GREB1", "XBP1", "CA12", "L1CAM")
# Axis labels: gene names in italics, everything else upright
it_lab <- function(x) parse(text = ifelse(x %in% GENES_IT, paste0('italic("', x, '")'), paste0('"', x, '"')))

d <- readRDS(file.path(DIR_PROC, "ec_analysis_table.rds"))
ER_GENES <- c("ESR1", "PGR", "GREB1", "XBP1", "CA12")
PROLIF_GENES <- c("MKI67", "PCNA", "MCM2", "MCM6", "TOP2A", "CCNB1", "CCNE1", "E2F1", "AURKA", "BUB1", "CDK1", "PLK1")
P53_TARGETS <- c("CDKN1A", "MDM2", "BAX", "GADD45A", "PLK3", "SESN1", "ZMAT3", "TP53I3", "DDB2", "BTG2", "XPC", "FAS", "TNFRSF10B", "RRM2B")
zs <- function(v) { if (sum(!is.na(v)) < 3) return(rep(NA_real_, length(v))); s <- sd(v, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(NA_real_, length(v))); (v - mean(v, na.rm = TRUE)) / s }
gene_score <- function(df, genes, prefix = "rna_", min_genes = 2) {
  cols <- intersect(paste0(prefix, genes), names(df)); if (length(cols) < min_genes) return(rep(NA_real_, nrow(df)))
  z <- sapply(cols, function(cc) ave(df[[cc]], df$cohort, FUN = zs)); if (is.null(dim(z))) z <- matrix(z, ncol = 1)
  o <- rowMeans(z, na.rm = TRUE); o[rowSums(!is.na(z)) < min_genes] <- NA; o }
d <- d %>% mutate(er_prog = gene_score(., ER_GENES), prolif = gene_score(., PROLIF_GENES), p53_target = gene_score(., P53_TARGETS))
dd <- d %>% filter(grp %in% c("A", "B", "C", "D"))
# Check as in script 07: no value used in scores or features is missing in groups A to D
need <- c(paste0("mut_", c("PTEN", "PIK3CA", "CTNNB1", "ARID1A", "KRAS")), paste0("cna_", c("CCNE1", "ERBB2", "MYC", "MDM2", "MDM4")),
          paste0("rna_", c(ER_GENES, PROLIF_GENES, P53_TARGETS)))
if (length(setdiff(need, names(dd)))) stop("Missing columns: ", paste(setdiff(need, names(dd)), collapse = ", "))
na_cnt <- sapply(need, function(v) sum(is.na(dd[[v]])))
if (any(na_cnt > 0)) stop("Missing values in groups A to D: ", paste(names(na_cnt)[na_cnt > 0], na_cnt[na_cnt > 0], sep = " = ", collapse = ", "))

# ---- Figure 1: case flow -----------------------------------------------------------
cf <- read.csv(file.path(DIR_TAB, "case_flow.csv")); g <- function(s) cf$n[cf$step == s]
n_all <- g("TCGA and CPTAC total"); n_tcga <- g("TCGA"); n_cptac <- g("CPTAC"); n_E <- g("POLE/MMRd (E)")
n_notp53 <- g("no TP53 data"); n_nocn <- g("no CN cluster"); n_grp <- g("in groups A to D")
gn <- sapply(c("A", "B", "C", "D"), g)
box <- function(x, y, w, h, label, fill = "white", col = "black", size = 3.4, bold = FALSE, tcol = "black")
  list(annotate("rect", xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2, fill = fill, colour = col, linewidth = 0.4),
       annotate("text", x = x, y = y, label = label, size = size, lineheight = 0.95, fontface = if (bold) "bold" else "plain", colour = tcol))
av <- function(x, y0, y1) annotate("segment", x = x, xend = x, y = y0, yend = y1, arrow = arrow(length = unit(0.12, "cm")), linewidth = 0.4)
ah <- function(x0, x1, y) annotate("segment", x = x0, xend = x1, y = y, yend = y, arrow = arrow(length = unit(0.12, "cm")), linewidth = 0.4)
xs <- c(A = 1.5, B = 4.5, C = 7.5, D = 10.5)
tl <- function(x, y, lab, size = 3.4, ...) annotate("text", x = x, y = y, label = lab, parse = TRUE, size = size, ...)
p1 <- ggplot() + xlim(0, 12) + ylim(1.6, 10) + theme_void() +
  box(6, 9.2, 6.6, 1.1, sprintf("TCGA-UCEC and CPTAC-UCEC\nn = %d (TCGA %d, CPTAC %d)", n_all, n_tcga, n_cptac), "#F2F2F2") +
  av(6, 8.65, 7.35) +
  box(6, 6.8, 6.6, 1.1, "", "#F2F2F2") +
  tl(6, 7.02, '"After exclusion of "*italic("POLE")*"-mutated, mismatch repair-deficient"') +
  tl(6, 6.58, sprintf('"and unassignable tumors: n = %d"', n_grp)) +
  ah(9.3, 10.0, 6.8) +
  box(11.0, 6.8, 2.0, 1.9, "", "white") +
  tl(11.0, 7.45, '"Excluded"', size = 2.9) + tl(11.0, 7.0, sprintf('italic("POLE")*"/MMRd: %d"', n_E), size = 2.9) +
  tl(11.0, 6.55, sprintf('"no "*italic("TP53")*" data: %d"', n_notp53), size = 2.9) + tl(11.0, 6.1, sprintf('"no CN cluster: %d"', n_nocn), size = 2.9) +
  av(6, 6.25, 5.0) + annotate("segment", x = 1.5, xend = 10.5, y = 5.0, yend = 5.0, linewidth = 0.4) +
  annotate("label", x = 6, y = 5.55, label = '"Grouping by published copy-number cluster and "*italic("TP53")*" status (mutation or deep deletion)"', parse = TRUE, size = 3.3, linewidth = 0, fill = "white")
for (k in names(xs)) p1 <- p1 + av(xs[k], 5.0, 4.1) + box(xs[k], 3.0, 2.6, 2.2, "", COLS[k], "white") +
  tl(xs[k], 3.6, sprintf('bold("%s-"*italic("TP53")*"%s")', ifelse(k %in% c("A", "B"), "CN-high", "CN-low"), ifelse(k %in% c("A", "D"), "wt", "mut")), size = 3.6, colour = "white") +
  tl(xs[k], 3.0, sprintf('bold("%s")', ifelse(k %in% c("A", "D"), "sNSMP", "sp53abn")), size = 3.6, colour = "white") +
  tl(xs[k], 2.35, sprintf('bold("n = %d")', gn[k]), size = 3.6, colour = "white")
ggsave(file.path(DIR_FIG, "Figure1_case_flow.pdf"), p1, width = 9, height = 5.6, device = PDFDEV)

# ---- Figure 2: effect sizes ---------------------------------------------------------
e <- read.csv(file.path(DIR_TAB, "effect_sizes_A_vs_B_D.csv"))
lab <- c(er_prog = "Hormone receptor score (5 genes)", z_rna_ESR1 = "ESR1", z_rna_PGR = "PGR", z_rna_GREB1 = "GREB1",
         z_rna_XBP1 = "XBP1", z_rna_CA12 = "CA12", hallmark_early = "Estrogen response gene set, early", hallmark_late = "Estrogen response gene set, late",
         z_prot_ESR1 = "ER protein", z_prot_PGR = "PR protein",
         z_rna_L1CAM = "L1CAM", p53_target = "p53 target gene score", prolif = "Proliferation score")
blk <- c(rep("Estrogen receptor pathway", 10), rep("Other genes", 3)); names(blk) <- names(lab)
# B vs D is the reference: how far a score separates the two reference groups
e <- e %>% filter(variable %in% names(lab), comparison %in% c("A vs D", "A vs B", "B vs D")) %>%
  mutate(feature = factor(lab[variable], levels = rev(unname(lab))),
         block = factor(blk[variable], levels = unique(blk)),
         comp = factor(recode(comparison, "B vs D" = "B vs D (reference)"),
                       levels = c("A vs D", "A vs B", "B vs D (reference)")))
p2 <- ggplot(e, aes(cliffs_delta, feature, colour = comp)) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey40") +
  geom_pointrange(aes(xmin = delta_ci_low, xmax = delta_ci_high), position = position_dodge(width = 0.7), size = 0.3) +
  scale_colour_manual(values = c("A vs D" = "#D55E00", "A vs B" = "#0072B2", "B vs D (reference)" = "grey20"), name = NULL,
                      breaks = c("A vs D", "A vs B", "B vs D (reference)"),
                      labels = parse(text = c(paste(GRP_PM["A"], '" vs "', GRP_PM["D"], sep = "*"), paste(GRP_PM["A"], '" vs "', GRP_PM["B"], sep = "*"),
                                              paste(GRP_PM["B"], '" vs "', GRP_PM["D"], '" (reference)"', sep = "*")))) +
  guides(colour = guide_legend(ncol = 1)) +
  scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  facet_grid(block ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = it_lab) +
  labs(x = "Cliff's delta with 95% bootstrap interval (negative: lower in the first group)", y = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "top", legend.justification = "left", legend.text = element_text(hjust = 0),
                                         strip.background = element_rect(colour = "black"))
ggsave(file.path(DIR_FIG, "Figure2_effect_sizes.pdf"), p2, width = 8, height = 7, device = PDFDEV)

# ---- Figure 4: Kaplan-Meier, overall survival, TCGA ------------------------------------
# Descriptive. Left panel all tumors, right panel high-grade tumors only (partly removes grade as an explanation).
# Group C (9 patients in TCGA, 1 event) is not shown.
cox <- read.csv(file.path(DIR_TAB, "survival_cox_TCGA.csv"))
sv <- d %>% filter(cohort == "ucec_tcga_pan_can_atlas_2018", grp %in% c("A", "B", "D"), !is.na(os_months), !is.na(os_status)) %>%
  mutate(ev = as.integer(grepl("^1", os_status)), grp = factor(as.character(grp), levels = c("A", "B", "D")))
TMAX <- 120; brks <- seq(0, TMAX, 24)
GL3 <- pm(c("D", "B", "A"))
km_panel <- function(x, title, model) {
  f <- survfit(Surv(os_months, ev) ~ grp, data = x)
  k <- data.frame(time = f$time, surv = f$surv, n.censor = f$n.censor, grp = rep(sub("grp=", "", names(f$strata)), f$strata))
  k <- bind_rows(data.frame(time = 0, surv = 1, n.censor = 0, grp = c("A", "B", "D")), k) %>% filter(time <= TMAX) %>% arrange(grp, time)
  # Extend the line to TMAX if patients are still under observation there
  ext <- k %>% group_by(grp) %>% slice_tail(n = 1) %>% ungroup() %>%
    filter(sapply(grp, function(g) any(x$os_months[x$grp == g] > TMAX))) %>% mutate(time = TMAX, n.censor = 0)
  k <- bind_rows(k, ext) %>% arrange(grp, time)
  ends <- k %>% group_by(grp) %>% slice_tail(n = 1) %>% ungroup()
  hr <- cox %>% filter(endpoint == "OS", model == !!model) %>%
    mutate(g1 = sub(" vs .*", "", comparison), g2 = sub(".* vs ", "", comparison),
           t1 = sprintf('%s*" vs "*%s', GRP_PM[g1], GRP_PM[g2]), t2 = sprintf('"HR %.2f (95%% CI %.2f to %.2f)"', HR, lo, hi))
  hr_y <- 0.03 + 0.065 * (rev(seq_len(2 * nrow(hr))) - 1)
  p <- ggplot(k, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.8) +
    geom_point(data = k %>% filter(n.censor > 0), shape = 3, size = 1.4, show.legend = FALSE) +
    annotate("text", x = 0, y = hr_y, hjust = 0, vjust = 0, size = 3, label = as.vector(rbind(hr$t1, hr$t2)), parse = TRUE) +
    scale_colour_manual(values = COLS, breaks = c("A", "B", "D"), labels = pm(c("A", "B", "D")), name = NULL) +
    scale_y_continuous(labels = function(v) paste0(round(100 * v), "%"), limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    scale_x_continuous(breaks = brks, limits = c(0, TMAX + 8), expand = expansion(add = c(5, 0))) +
    labs(title = title, x = NULL, y = "Overall survival") +
    theme_classic(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 11), legend.text = element_text(hjust = 0),
                                          legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0))
  risk <- expand.grid(grp = c("A", "B", "D"), time = brks, stringsAsFactors = FALSE) %>%
    rowwise() %>% mutate(n = sum(x$grp == grp & x$os_months >= time)) %>% ungroup() %>%
    mutate(grp = factor(grp, levels = rev(c("A", "B", "D"))))
  r <- ggplot(risk, aes(time, grp, label = n, colour = as.character(grp))) + geom_text(size = 3, show.legend = FALSE) +
    scale_colour_manual(values = COLS) +
    scale_x_continuous(breaks = brks, limits = c(0, TMAX + 8), expand = expansion(add = c(5, 0))) +
    scale_y_discrete(labels = GL3) +
    labs(x = "Months since diagnosis", y = NULL, title = "Number at risk") +
    theme_classic(base_size = 10) + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
                                          plot.title = element_text(size = 9), axis.text.y = element_text(colour = COLS[c("D", "B", "A")]))
  g1 <- ggplotGrob(p); g2 <- ggplotGrob(r); w <- unit.pmax(g1$widths, g2$widths); g1$widths <- w; g2$widths <- w
  list(km = g1, risk = g2)
}
pa <- km_panel(sv, "All tumors", "unadjusted")
pb <- km_panel(sv %>% filter(grade_high %in% TRUE), "High-grade tumors only", "high grade only")
PDFDEV(file.path(DIR_FIG, "Figure4_survival_KM.pdf"), width = 10.5, height = 5.6)
grid.newpage(); pushViewport(viewport(layout = grid.layout(2, 2, heights = unit(c(0.76, 0.24), "npc"))))
for (j in 1:2) { pp <- list(pa, pb)[[j]]
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = j)); grid.draw(pp$km); popViewport()
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = j)); grid.draw(pp$risk); popViewport() }
invisible(dev.off())

# ---- Supplementary Figure S1: ER, PR and L1CAM by group ---------------------------------
sl <- c(z_rna_ESR1 = 'italic("ESR1")*" mRNA"', z_rna_PGR = 'italic("PGR")*" mRNA"', z_prot_ESR1 = '"ER protein"', z_prot_PGR = '"PR protein"', z_rna_L1CAM = 'italic("L1CAM")*" mRNA"')
ex_f <- file.path(DIR_PROC, "extra_rna.rds")
if (file.exists(ex_f)) {
  ex <- readRDS(ex_f); hm_like <- ex %>% group_by(cohort) %>% summarise(mx = max(value, na.rm = TRUE), .groups = "drop") %>% filter(mx > 50) %>% pull(cohort)
  ex <- ex %>% mutate(value = ifelse(cohort %in% hm_like, log2(pmax(value, 0) + 1), value)) %>% group_by(cohort, gene) %>% mutate(z = zs(value)) %>% ungroup() %>%
    select(sample_id, gene, z) %>% distinct(sample_id, gene, .keep_all = TRUE) %>% pivot_wider(names_from = gene, values_from = z, names_prefix = "z_rna_")
  dd <- dd %>% left_join(ex, by = "sample_id")
}
s1 <- dd %>% select(grp, any_of(names(sl))) %>% pivot_longer(-grp, names_to = "v", values_to = "z") %>% filter(!is.na(z)) %>%
  mutate(v = factor(sl[v], levels = unname(sl)), grp = factor(grp, levels = c("A", "B", "C", "D")))
ps1 <- ggplot(s1, aes(grp, z, colour = grp)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = "grey30", fill = NA) +
  geom_jitter(width = 0.18, height = 0, size = 0.9, alpha = 0.6) +
  facet_wrap(~v, nrow = 1, labeller = label_parsed) + scale_colour_manual(values = COLS, breaks = c("A", "B", "C", "D"), labels = GLAB, name = NULL) +
  labs(x = NULL, y = "z-score within cohort") + guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1), nrow = 1)) +
  theme_classic(base_size = 10) + theme(legend.position = "bottom", strip.background = element_rect(colour = "black"),
                                        axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(file.path(DIR_FIG, "FigureS1_ER_PR_L1CAM_by_group.pdf"), ps1, width = 11, height = 4.4, device = PDFDEV)

# ---- Supplementary Figure S5: A between B and D -----------------------------------------
long <- dd %>% select(grp, er_prog, p53_target, prolif) %>%
  pivot_longer(c(p53_target, prolif), names_to = "y", values_to = "score") %>% filter(!is.na(er_prog), !is.na(score)) %>%
  mutate(y = recode(y, p53_target = "p53 target gene score", prolif = "Proliferation score"),
         y = factor(y, levels = c("p53 target gene score", "Proliferation score")),
         grp = factor(grp, levels = c("D", "C", "B", "A")))
p3 <- ggplot(long, aes(er_prog, score, colour = grp, size = grp == "A", alpha = grp == "A")) + geom_point() +
  facet_wrap(~y, scales = "free_y") +
  scale_colour_manual(values = COLS, breaks = c("A", "B", "C", "D"), labels = GLAB, name = NULL) + scale_size_manual(values = c(`TRUE` = 2.4, `FALSE` = 1.3), guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.45), guide = "none") +
  labs(x = "Hormone receptor score (z-score within cohort)", y = "Score (z-score within cohort)") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 2)) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom", strip.background = element_rect(colour = "black"))
ggsave(file.path(DIR_FIG, "FigureS5_scores_A_between_B_and_D.pdf"), p3, width = 9, height = 4.8, device = PDFDEV)

# ---- Figure 3: heatmap of the 25 CN-high-TP53wt tumors (group A) --------------------------
mid <- function(var) (median(dd[[var]][dd$grp == "B"], na.rm = TRUE) + median(dd[[var]][dd$grp == "D"], na.rm = TRUE)) / 2
cut_p53 <- mid("p53_target"); cut_er <- mid("er_prog")
for (cc in c("cna_CCNE1", "cna_ERBB2", "cna_MYC", "cna_MDM2", "cna_MDM4")) if (!cc %in% names(dd)) dd[[cc]] <- NA_real_
A <- dd %>% filter(grp == "A") %>% mutate(
  f_er = er_prog < cut_er, f_p53 = p53_target < cut_p53,
  f_pi3k = mut_PTEN | mut_CTNNB1 | mut_PIK3CA | mut_ARID1A | mut_KRAS,
  f_amp = cna_CCNE1 >= 2 | cna_ERBB2 >= 2 | cna_MYC >= 2 | cna_MDM2 >= 2 | cna_MDM4 >= 2)
# Reference: the same features with the same thresholds in B and D
refpct <- function(k) { x <- dd %>% filter(grp == k)
  c(f1 = mean(x$er_prog < cut_er, na.rm = TRUE), f2 = mean(x$p53_target < cut_p53, na.rm = TRUE),
    f3 = mean(x$mut_PTEN | x$mut_CTNNB1 | x$mut_PIK3CA | x$mut_ARID1A | x$mut_KRAS),
    f4 = mean(x$cna_CCNE1 >= 2 | x$cna_ERBB2 >= 2 | x$cna_MYC >= 2 | x$cna_MDM2 >= 2 | x$cna_MDM4 >= 2)) }
pB <- refpct("B"); pD <- refpct("D")
pA <- c(f1 = mean(A$f_er, na.rm = TRUE), f2 = mean(A$f_p53, na.rm = TRUE), f3 = mean(A$f_pi3k), f4 = mean(A$f_amp))
# Column labels as text lines below the tiles (plotmath, gene names in italics, equal line spacing):
# feature and share among the 25 tumors, the shares in the reference groups are shown in the two reference rows
pct <- sprintf('"%.0f%%"', 100 * pA); names(pct) <- names(pA)
L2 <- list(f1 = c('"Low"', '"hormone"', '"score"', pct[["f1"]]), f2 = c('"Low p53"', '"target"', '"score"', pct[["f2"]]),
           f3 = c('italic("PTEN")*"/"*italic("PIK3CA")*"/"', 'italic("CTNNB1")*"/"*italic("ARID1A")*"/"', 'italic("KRAS")*" mut."', pct[["f3"]]),
           f4 = c('"High-level"', '"amplifi-"', '"cation"', pct[["f4"]]))
L1 <- list(er_prog = c('"Hormone receptor"', '"score"'), p53_target = c('"p53 target"', '"genes"'), prolif = c('"Proliferation"'))
collab <- function(L) bind_rows(lapply(names(L), function(k) data.frame(feature = k, y = 0.2 - 0.62 * (seq_along(L[[k]]) - 1), lab = L[[k]])))
clip <- function(x, l = 2) pmax(-l, pmin(l, x))
ord <- A %>% arrange(er_prog) %>% pull(patient_id)
ref <- bind_rows(lapply(c("B", "D"), function(k) data.frame(patient_id = paste0("Median ", k), er_prog = median(dd$er_prog[dd$grp == k], na.rm = TRUE),
  p53_target = median(dd$p53_target[dd$grp == k], na.rm = TRUE), prolif = median(dd$prolif[dd$grp == k], na.rm = TRUE))))
lv <- rev(c("Median D", "Median B", ord))
cont <- bind_rows(A %>% select(patient_id, er_prog, p53_target, prolif), ref) %>% pivot_longer(-patient_id, names_to = "feature", values_to = "z") %>%
  mutate(feature = factor(feature, levels = c("er_prog", "p53_target", "prolif")),
         patient_id = factor(patient_id, levels = lv), z = clip(z))
bin <- A %>% transmute(patient_id, f1 = f_er, f2 = f_p53, f3 = f_pi3k, f4 = f_amp) %>% pivot_longer(-patient_id, names_to = "feature", values_to = "v") %>%
  mutate(feature = factor(feature, levels = c("f1", "f2", "f3", "f4")),
         patient_id = factor(patient_id, levels = lv), v = factor(ifelse(is.na(v), "not assessed", ifelse(v, "yes", "no")), levels = c("yes", "no", "not assessed")))
th <- theme_classic(base_size = 9) + theme(axis.text.x = element_text(size = 7, lineheight = 0.9), axis.title = element_blank(), axis.line = element_blank(), axis.ticks = element_blank())
h1 <- ggplot(cont, aes(feature, patient_id, fill = z)) + geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-2, 2), name = "z-score") + th +
  geom_text(data = collab(L1), aes(feature, y, label = lab), parse = TRUE, inherit.aes = FALSE, size = 2.5, vjust = 1) +
  coord_cartesian(clip = "off") + theme(axis.text.x = element_blank(), plot.margin = margin(5.5, 5.5, 50, 5.5))
refrows <- data.frame(feature = factor(rep(levels(bin$feature), 2), levels = levels(bin$feature)),
                      patient_id = factor(rep(c("Median B", "Median D"), each = 4), levels = lv),
                      lab = sprintf("%.0f%%", 100 * c(pB, pD)))
ylab_fun <- function(x) parse(text = ifelse(x == "Median B", paste0('"Median "*', GRP_PM["B"]), ifelse(x == "Median D", paste0('"Median "*', GRP_PM["D"]), paste0('"', x, '"'))))
h1 <- h1 + scale_y_discrete(labels = ylab_fun)
h2 <- ggplot(bin, aes(feature, patient_id, fill = v)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(data = refrows, aes(feature, patient_id, label = lab), inherit.aes = FALSE, size = 2.8, colour = "grey20") +
  scale_fill_manual(values = c(yes = "#D55E00", no = "grey90", `not assessed` = "white"), name = NULL, drop = FALSE) + scale_y_discrete(drop = FALSE) +
  geom_text(data = collab(L2), aes(feature, y, label = lab), parse = TRUE, inherit.aes = FALSE, size = 2.5, vjust = 1) +
  coord_cartesian(clip = "off") + th + theme(axis.text.y = element_blank(), axis.text.x = element_blank(), plot.margin = margin(5.5, 5.5, 50, 5.5))
# Align the row heights of both panels so that the patient rows line up exactly
g1 <- ggplotGrob(h1); g2 <- ggplotGrob(h2); hh <- grid::unit.pmax(g1$heights, g2$heights); g1$heights <- hh; g2$heights <- hh
PDFDEV(file.path(DIR_FIG, "Figure3_A_patient_level.pdf"), width = 9.5, height = 7)
grid.newpage(); pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(0.45, 0.55), "npc"))))
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1)); grid.draw(g1); popViewport()
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2)); grid.draw(g2); popViewport()
invisible(dev.off())
message("08 done: figures in ", DIR_FIG)
