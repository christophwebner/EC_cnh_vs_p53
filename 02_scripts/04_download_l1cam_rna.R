#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 04_download_l1cam_rna.R
# Downloads L1CAM gene expression from cBioPortal for all tumors in groups A to D (TCGA and CPTAC).
# Values as provided (TCGA RSEM linear, CPTAC log2), log2 transformation and z-scores follow in script 07.
# Output: 01_data/processed/extra_rna.rds (cohort, sample_id, gene, value)
#
# Run from the project folder (needs internet access): Rscript 02_scripts/04_download_l1cam_rna.R
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(httr); library(jsonlite); library(dplyr) })
API <- "https://www.cbioportal.org/api"
DIR_PROC <- "01_data/processed"
GENES <- c("L1CAM")

parse_json <- function(r) { t <- content(r, "text", encoding = "UTF-8"); if (!nzchar(t)) return(data.frame()); fromJSON(t, flatten = TRUE) }
cb_get <- function(path) { r <- RETRY("GET", paste0(API, path), accept_json(), times = 4, pause_min = 2); stop_for_status(r); parse_json(r) }
cb_post <- function(path, body, query = list()) {
  r <- RETRY("POST", paste0(API, path), query = query, body = toJSON(body, auto_unbox = TRUE), content_type_json(), accept_json(), times = 4, pause_min = 2)
  stop_for_status(r); parse_json(r) }
chunk <- function(x, n) split(x, ceiling(seq_along(x) / n))

gt <- cb_post("/genes/fetch", I(GENES), list(geneIdType = "HUGO_GENE_SYMBOL"))
entrez <- gt$entrezGeneId; names(entrez) <- gt$hugoGeneSymbol

d <- readRDS(file.path(DIR_PROC, "ec_analysis_table.rds"))
d <- d %>% filter(grp %in% c("A", "B", "C", "D"), cohort %in% c("ucec_tcga_pan_can_atlas_2018", "ucec_cptac_2020"))
out <- list()
for (st in unique(d$cohort)) {
  prof <- cb_get(sprintf("/studies/%s/molecular-profiles", st))
  p <- prof[prof$molecularAlterationType == "MRNA_EXPRESSION", ]
  ok <- p[!grepl("zscore|z_score|zscores", p$molecularProfileId, ignore.case = TRUE), ]; if (nrow(ok)) p <- ok
  pf <- p[grepl("rna_seq|mrna", p$molecularProfileId, ignore.case = TRUE), ]; if (nrow(pf)) p <- pf
  pid <- p$molecularProfileId[1]; message(st, ": profile ", pid)
  for (sch in chunk(d$sample_id[d$cohort == st], 300)) {
    x <- cb_post(sprintf("/molecular-profiles/%s/molecular-data/fetch", pid),
                 list(sampleIds = I(sch), entrezGeneIds = I(unname(entrez))), list(projection = "DETAILED"))
    if (nrow(x)) {
      gc <- intersect(c("gene.hugoGeneSymbol", "hugoGeneSymbol"), names(x))[1]
      out[[length(out) + 1]] <- tibble(cohort = st, sample_id = x$sampleId, gene = x[[gc]], value = suppressWarnings(as.numeric(x$value)))
    }
  }
}
res <- bind_rows(out)
saveRDS(res, file.path(DIR_PROC, "extra_rna.rds"))
message("04 done: ", nrow(res), " values, genes: ", paste(unique(res$gene), collapse = ", "))
