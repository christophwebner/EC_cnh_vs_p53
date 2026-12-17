#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 03_download_hallmark_rna.R
# Downloads from cBioPortal the RNA of the two predefined MSigDB Hallmark gene sets
#   HALLMARK_ESTROGEN_RESPONSE_EARLY and HALLMARK_ESTROGEN_RESPONSE_LATE
# for all tumors in groups A to D (TCGA and CPTAC). The gene sets were chosen before the analysis.
# Output: 01_data/processed/hallmark_rna.rds, 01_data/metadata/hallmark_gene_lists.csv
#
# Run from the project folder (needs internet access): Rscript 02_scripts/03_download_hallmark_rna.R
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(httr); library(jsonlite); library(dplyr) })
API <- "https://www.cbioportal.org/api"
DIR_PROC <- "01_data/processed"; DIR_META <- "01_data/metadata"
dir.create(DIR_META, recursive = TRUE, showWarnings = FALSE)
SETS <- c("HALLMARK_ESTROGEN_RESPONSE_EARLY", "HALLMARK_ESTROGEN_RESPONSE_LATE")

# ---- Gene lists --------------------------------------------------------------
get_sets <- function() {
  gl <- tryCatch({
    if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr", repos = "https://cloud.r-project.org")
    m <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
                  error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
    m <- m[m$gs_name %in% SETS, ]
    split(m$gene_symbol, m$gs_name)
  }, error = function(e) NULL)
  if (is.null(gl) || length(gl) < 2) {
    # Fallback: GMT file directly from MSigDB
    u <- "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs/h.all.v2023.2.Hs.symbols.gmt"
    ln <- readLines(u, warn = FALSE)
    parts <- strsplit(ln, "\t")
    gl <- setNames(lapply(parts, function(p) p[-(1:2)]), vapply(parts, `[`, "", 1))
    gl <- gl[SETS]
  }
  gl
}
gl <- get_sets()
stopifnot(all(SETS %in% names(gl)))
write.csv(bind_rows(lapply(names(gl), function(n) data.frame(set = n, gene = gl[[n]]))),
          file.path(DIR_META, "hallmark_gene_lists.csv"), row.names = FALSE)
genes <- unique(unlist(gl))
message("Genes in total: ", length(genes))

# ---- API ---------------------------------------------------------------------
parse_json <- function(r) { t <- content(r, "text", encoding = "UTF-8"); if (!nzchar(t)) return(data.frame()); fromJSON(t, flatten = TRUE) }
cb_get <- function(path) { r <- RETRY("GET", paste0(API, path), accept_json(), times = 4, pause_min = 2); stop_for_status(r); parse_json(r) }
cb_post <- function(path, body, query = list()) {
  r <- RETRY("POST", paste0(API, path), query = query, body = toJSON(body, auto_unbox = TRUE), content_type_json(), accept_json(), times = 4, pause_min = 2)
  stop_for_status(r); parse_json(r) }
chunk <- function(x, n) split(x, ceiling(seq_along(x) / n))

gt <- cb_post("/genes/fetch", I(genes), list(geneIdType = "HUGO_GENE_SYMBOL"))
entrez <- gt$entrezGeneId; names(entrez) <- gt$hugoGeneSymbol
message("Genes found in cBioPortal: ", length(entrez), " of ", length(genes))

d <- readRDS(file.path(DIR_PROC, "ec_analysis_table.rds"))
d <- d %>% filter(grp %in% c("A", "B", "C", "D"), cohort %in% c("ucec_tcga_pan_can_atlas_2018", "ucec_cptac_2020"))
out <- list()
for (st in unique(d$cohort)) {
  prof <- cb_get(sprintf("/studies/%s/molecular-profiles", st))
  p <- prof[prof$molecularAlterationType == "MRNA_EXPRESSION", ]
  ok <- p[!grepl("zscore|z_score|zscores", p$molecularProfileId, ignore.case = TRUE), ]; if (nrow(ok)) p <- ok
  pf <- p[grepl("rna_seq|mrna", p$molecularProfileId, ignore.case = TRUE), ]; if (nrow(pf)) p <- pf
  pid <- p$molecularProfileId[1]; message(st, ": profile ", pid)
  sids <- d$sample_id[d$cohort == st]
  for (gch in chunk(unname(entrez), 100)) for (sch in chunk(sids, 300)) {
    x <- cb_post(sprintf("/molecular-profiles/%s/molecular-data/fetch", pid),
                 list(sampleIds = I(sch), entrezGeneIds = I(gch)), list(projection = "DETAILED"))
    if (nrow(x)) {
      gc <- intersect(c("gene.hugoGeneSymbol", "hugoGeneSymbol"), names(x))[1]
      out[[length(out) + 1]] <- tibble(cohort = st, sample_id = x$sampleId, gene = x[[gc]], value = suppressWarnings(as.numeric(x$value)))
    }
  }
}
res <- bind_rows(out)
saveRDS(res, file.path(DIR_PROC, "hallmark_rna.rds"))
message("03 done: ", nrow(res), " values, ", n_distinct(res$gene), " genes, ", n_distinct(res$sample_id), " samples.")
