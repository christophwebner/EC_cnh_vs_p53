#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 01_download_cbioportal.R
# Downloads TCGA-UCEC PanCancer Atlas and CPTAC-UCEC from cBioPortal (REST API) and builds one table
# with one row per patient (01_data/processed/ec_cohorts.rds). The original TCGA-UCEC study (ucec_tcga)
# is also loaded, only for the FIGO stage of TCGA patients, which the PanCancer Atlas does not contain
# (used in script 05). For each study, the raw download is saved in 01_data/raw/<study>_raw.rds and the
# names of the clinical attributes in 01_data/metadata/clinical_attributes_<study>.txt.
#
# Run from the project folder (needs internet access): Rscript 02_scripts/01_download_cbioportal.R
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(dplyr)
  library(tidyr)
})

API <- "https://www.cbioportal.org/api"

# Project structure (always start the script from the project folder)
DIR_RAW  <- "01_data/raw"
DIR_PROC <- "01_data/processed"
DIR_META <- "01_data/metadata"
DIR_LOG  <- "03_results/logs"
for (dd_ in c(DIR_RAW, DIR_PROC, DIR_META, DIR_LOG)) dir.create(dd_, recursive = TRUE, showWarnings = FALSE)

# ---- Configuration -----------------------------------------------------------

# Studies in order of priority for duplicates (same patient ID).
# ucec_tcga only provides the FIGO stage for TCGA (see above), its patients are duplicates of TCGA PanCancer.
STUDIES <- c("ucec_tcga_pan_can_atlas_2018", "ucec_cptac_2020", "ucec_tcga")

# Fixed molecular profiles per study (no automatic selection). The script stops if one is missing.
PROFILES <- list(
  ucec_tcga_pan_can_atlas_2018 = c(mut = "ucec_tcga_pan_can_atlas_2018_mutations", cna = "ucec_tcga_pan_can_atlas_2018_gistic",
                                   rna = "ucec_tcga_pan_can_atlas_2018_rna_seq_v2_mrna", prot = "ucec_tcga_pan_can_atlas_2018_rppa"),
  ucec_cptac_2020 = c(mut = "ucec_cptac_2020_mutations", cna = "ucec_cptac_2020_gistic",
                      rna = "ucec_cptac_2020_mrna", prot = "ucec_cptac_2020_protein_quantification"))

# Genes for the mutation, copy-number, expression and protein queries
MUT_GENES  <- c("TP53", "POLE", "PTEN", "PIK3CA", "ARID1A", "PPP2R1A", "FBXW7",
                "CTNNB1", "KRAS", "PIK3R1")
CNA_GENES  <- c("TP53", "CCNE1", "ERBB2", "MYC", "PTEN", "MDM2", "MDM4")
ER_GENES   <- c("ESR1", "PGR", "GREB1", "XBP1", "CA12")   # genes of the hormone receptor score
PROLIF_GENES <- c("MKI67", "PCNA", "MCM2", "MCM6", "TOP2A", "CCNB1", "CCNE1", "E2F1", "AURKA", "BUB1", "CDK1", "PLK1")
P53_TARGETS  <- c("CDKN1A", "MDM2", "BAX", "GADD45A", "PLK3", "SESN1", "ZMAT3", "TP53I3", "DDB2", "BTG2", "XPC", "FAS", "TNFRSF10B", "RRM2B")
EXPR_GENES <- unique(c(ER_GENES, PROLIF_GENES, P53_TARGETS, "TP53"))
PROT_GENES <- c("ESR1", "PGR", "TP53")

NONSYN <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
            "Frame_Shift_Ins", "Splice_Site", "In_Frame_Del", "In_Frame_Ins",
            "Translation_Start_Site", "Nonstop_Mutation")

# Candidate attribute names for harmonized variables (first match wins)
CANDIDATES <- list(
  age       = c("AGE", "AGE_AT_DIAGNOSIS", "AGE_AT_SEQ_REPORTED_YEARS", "DIAGNOSIS_AGE"),
  grade     = c("GRADE", "TUMOR_GRADE", "NEOPLASM_HISTOLOGIC_GRADE", "HISTOLOGIC_GRADE", "HISTOLOGICAL_GRADE"),
  stage     = c("AJCC_PATHOLOGIC_TUMOR_STAGE", "STAGE", "TUMOR_STAGE", "FIGO_STAGE", "PATH_STAGE"),
  fga       = c("FRACTION_GENOME_ALTERED"),
  tmb       = c("TMB_NONSYNONYMOUS", "MUTATION_COUNT", "TMB"),
  msi       = c("MSI_TYPE", "MSI_STATUS", "MSI_SENSOR_SCORE", "MSISENSOR_SCORE", "MSI_SCORE_MSISENSOR", "MSI_SCORE"),
  subtype   = c("SUBTYPE", "GENOMICS_SUBTYPE", "MOLECULAR_SUBTYPE"),
  os_months = c("OS_MONTHS"), os_status = c("OS_STATUS"),
  dfs_months = c("DFS_MONTHS"), dfs_status = c("DFS_STATUS"),
  pfs_months = c("PFS_MONTHS"), pfs_status = c("PFS_STATUS")
)

# ---- API helpers -------------------------------------------------------------

parse_json <- function(r) {
  txt <- content(r, "text", encoding = "UTF-8")
  if (!nzchar(txt)) return(data.frame())
  out <- fromJSON(txt, flatten = TRUE)
  if (is.list(out) && length(out) == 0) return(data.frame())
  out
}

cb_get <- function(path, query = list()) {
  r <- RETRY("GET", paste0(API, path), query = query, accept_json(),
             times = 4, pause_min = 2, terminate_on = c(400, 401, 403, 404))
  stop_for_status(r, task = paste("GET", path))
  parse_json(r)
}

cb_post <- function(path, body, query = list()) {
  r <- RETRY("POST", paste0(API, path), query = query,
             body = toJSON(body, auto_unbox = TRUE), content_type_json(), accept_json(),
             times = 4, pause_min = 2, terminate_on = c(400, 401, 403, 404))
  stop_for_status(r, task = paste("POST", path))
  parse_json(r)
}

chunk <- function(x, n) split(x, ceiling(seq_along(x) / n))

# First available column from a list of candidates, otherwise NA
pick <- function(df, cands, regex = NULL) {
  nm <- names(df)
  hit <- cands[cands %in% nm]
  if (length(hit) == 0 && !is.null(regex)) hit <- nm[grepl(regex, nm, ignore.case = TRUE)]
  if (length(hit) == 0) return(rep(NA_character_, nrow(df)))
  as.character(df[[hit[1]]])
}

wide_clin <- function(x) {
  if (!nrow(x)) return(tibble())
  x %>%
    select(any_of(c("patientId", "sampleId", "clinicalAttributeId", "value"))) %>%
    pivot_wider(names_from = clinicalAttributeId, values_from = value,
                values_fn = dplyr::first)
}

fetch_clinical <- function(study, ids, type) {
  # type = "SAMPLE" (ids = sampleIds) or "PATIENT" (ids = patientIds)
  out <- lapply(chunk(ids, 500), function(ch) {
    cb_post("/clinical-data/fetch",
            list(identifiers = data.frame(entityId = ch, studyId = study)),
            list(clinicalDataType = type, projection = "SUMMARY"))
  })
  wide_clin(bind_rows(out))
}

fetch_molecular <- function(profile, sample_ids, entrez) {
  out <- lapply(chunk(sample_ids, 800), function(ch) {
    cb_post(sprintf("/molecular-profiles/%s/molecular-data/fetch", profile),
            list(sampleIds = I(ch), entrezGeneIds = I(entrez)),
            list(projection = "DETAILED"))
  })
  x <- bind_rows(out)
  if (!nrow(x)) return(tibble(sampleId = character(), gene = character(), value = numeric()))
  gene_col <- intersect(c("gene.hugoGeneSymbol", "hugoGeneSymbol"), names(x))[1]
  tibble(sampleId = x$sampleId, gene = x[[gene_col]], value = suppressWarnings(as.numeric(x$value)))
}

fetch_mutations <- function(profile, sample_ids, entrez) {
  out <- lapply(chunk(sample_ids, 800), function(ch) {
    cb_post(sprintf("/molecular-profiles/%s/mutations/fetch", profile),
            list(sampleIds = I(ch), entrezGeneIds = I(entrez)),
            list(projection = "DETAILED"))
  })
  x <- bind_rows(out)
  if (!nrow(x)) return(tibble())
  if ("gene.hugoGeneSymbol" %in% names(x)) x$gene <- x$gene.hugoGeneSymbol
  x %>% select(any_of(c("sampleId", "patientId", "gene", "mutationType", "proteinChange",
                        "tumorAltCount", "tumorRefCount", "mutationStatus")))
}

wide_gene <- function(long, prefix) {
  if (!nrow(long)) return(tibble(sampleId = character()))
  long %>%
    group_by(sampleId, gene) %>% summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(gene = paste0(prefix, gene)) %>%
    pivot_wider(names_from = gene, values_from = value)
}

studies <- STUDIES
message("Studies: ", paste(studies, collapse = ", "))

# Fetch gene IDs once
all_genes <- unique(c(MUT_GENES, CNA_GENES, EXPR_GENES, PROT_GENES))
gene_tab <- cb_post("/genes/fetch", I(all_genes), list(geneIdType = "HUGO_GENE_SYMBOL"))
entrez_of <- setNames(gene_tab$entrezGeneId, gene_tab$hugoGeneSymbol)
ent <- function(g) { x <- unname(entrez_of[g]); x[!is.na(x)] }

# ---- Load one study ----------------------------------------------------------

load_study <- function(study) {
  message("\n== ", study)
  # Fetch the sample list page by page (large page sizes lead to HTTP 400)
  ids <- character(); pg <- 0
  repeat {
    smp <- cb_get(sprintf("/studies/%s/samples", study), list(projection = "ID", pageSize = 5000, pageNumber = pg))
    if (!is.data.frame(smp) || nrow(smp) == 0) break
    ids <- c(ids, smp$sampleId)
    if (nrow(smp) < 5000) break
    pg <- pg + 1
  }

  if (length(ids) == 0) stop("no samples in ", study)
  message("Samples: ", length(ids))

  sc <- fetch_clinical(study, ids, "SAMPLE")
  pids <- unique(sc$patientId)
  pc <- fetch_clinical(study, pids, "PATIENT")
  writeLines(sort(unique(c(names(sc), names(pc)))), file.path(DIR_META, sprintf("clinical_attributes_%s.txt", study)))
  clin <- left_join(sc, pc, by = "patientId", suffix = c("", ".pat"))

  # one sample per patient, primary tumor preferred
  stype <- pick(clin, c("SAMPLE_TYPE", "SAMPLE_TYPE_DETAILED"))
  clin <- clin %>% mutate(.prim = !is.na(stype) & grepl("primary", stype, ignore.case = TRUE)) %>%
    arrange(patientId, desc(.prim), sampleId) %>% distinct(patientId, .keep_all = TRUE)
  ids <- clin$sampleId

  prof <- cb_get(sprintf("/studies/%s/molecular-profiles", study))
  if (study %in% names(PROFILES)) {
    pp <- PROFILES[[study]]
    miss <- setdiff(pp, prof$molecularProfileId)
    if (length(miss)) stop("Profile not found in ", study, ": ", paste(miss, collapse = ", "))
    p_mut <- pp[["mut"]]; p_cna <- pp[["cna"]]; p_rna <- pp[["rna"]]; p_prot <- pp[["prot"]]
    # sequenced samples (so that "TP53 wild type" means "sequenced and not altered"), stop if the list is missing
    seq_ids <- intersect(ids, unlist(cb_get(sprintf("/sample-lists/%s_sequenced/sample-ids", study))))
    if (length(seq_ids) == 0) stop("Sequenced sample list empty in ", study)
  } else {
    # Study used for clinical data only (ucec_tcga: FIGO stage), no molecular data
    p_mut <- p_cna <- p_rna <- p_prot <- NA_character_; seq_ids <- character()
  }
  message("Profile: mut=", p_mut, " cna=", p_cna, " rna=", p_rna, " prot=", p_prot, " | sequenced: ", length(seq_ids))

  # Mutations
  mut <- if (!is.na(p_mut)) fetch_mutations(p_mut, seq_ids, ent(MUT_GENES)) else tibble()
  # Splice region variants with "_splice" in the protein change (canonical splice site) are counted as well
  if (nrow(mut)) mut$nonsyn <- mut$mutationType %in% NONSYN |
    (mut$mutationType == "Splice_Region" & grepl("_splice$", mut$proteinChange))
  flag <- function(g, cond = TRUE) {
    hit <- if (nrow(mut)) unique(mut$sampleId[mut$gene == g & mut$nonsyn & cond]) else character()
    ifelse(ids %in% seq_ids, ids %in% hit, NA)
  }
  muts <- tibble(sampleId = ids)
  for (g in MUT_GENES) muts[[paste0("mut_", g)]] <- flag(g)

  # TP53 mutation details (type, protein change, VAF)
  tp <- if (nrow(mut)) mut %>% filter(gene == "TP53", nonsyn) %>%
    mutate(vaf = suppressWarnings(as.numeric(tumorAltCount) / (as.numeric(tumorAltCount) + as.numeric(tumorRefCount)))) %>%
    group_by(sampleId) %>%
    summarise(tp53_type = paste(unique(mutationType), collapse = "|"),
              tp53_change = paste(unique(proteinChange), collapse = "|"),
              tp53_vaf_max = suppressWarnings(max(vaf, na.rm = TRUE)), .groups = "drop") %>%
    mutate(tp53_vaf_max = ifelse(is.finite(tp53_vaf_max), tp53_vaf_max, NA)) else
    tibble(sampleId = character(), tp53_type = character(), tp53_change = character(), tp53_vaf_max = numeric())

  # Copy number (discrete GISTIC: -2 deep deletion, 2 high-level amplification)
  cna <- if (!is.na(p_cna)) wide_gene(fetch_molecular(p_cna, ids, ent(CNA_GENES)), "cna_") else tibble(sampleId = character())

  # Gene expression and protein
  rna  <- if (!is.na(p_rna))  wide_gene(fetch_molecular(p_rna,  ids, ent(EXPR_GENES)), "rna_") else tibble(sampleId = character())
  prot <- if (!is.na(p_prot)) wide_gene(fetch_molecular(p_prot, ids, ent(PROT_GENES)), "prot_") else tibble(sampleId = character())

  # Save the raw download unchanged (for traceability, never edited by hand)
  saveRDS(list(study = study, retrieved = Sys.time(), sample_clinical = sc, patient_clinical = pc,
               mutations = mut, cna = cna, rna = rna, protein = prot, profiles = prof),
          file.path(DIR_RAW, sprintf("%s_raw.rds", study)))

  out <- tibble(
    cohort = study,
    patient_id = clin$patientId, sample_id = clin$sampleId,
    age = suppressWarnings(as.numeric(pick(clin, CANDIDATES$age))),
    histology = pick(clin, c("HISTOLOGIC_TYPE", "CANCER_TYPE_DETAILED")),  # CPTAC: HISTOLOGIC_TYPE, because CANCER_TYPE_DETAILED is unspecific there
    grade = pick(clin, CANDIDATES$grade, regex = "GRADE"),
    stage = pick(clin, CANDIDATES$stage, regex = "STAGE"),
    fga = suppressWarnings(as.numeric(pick(clin, CANDIDATES$fga))),
    tmb = suppressWarnings(as.numeric(pick(clin, CANDIDATES$tmb))),
    msi_raw = pick(clin, CANDIDATES$msi, regex = "^MSI"),
    subtype_raw = pick(clin, CANDIDATES$subtype),
    os_months = suppressWarnings(as.numeric(pick(clin, CANDIDATES$os_months))),
    os_status = pick(clin, CANDIDATES$os_status),
    dfs_months = suppressWarnings(as.numeric(pick(clin, CANDIDATES$dfs_months))),
    dfs_status = pick(clin, CANDIDATES$dfs_status),
    pfs_months = suppressWarnings(as.numeric(pick(clin, CANDIDATES$pfs_months))),
    pfs_status = pick(clin, CANDIDATES$pfs_status),
    sequenced = ids %in% seq_ids
  ) %>%
    left_join(muts %>% rename(sample_id = sampleId), by = "sample_id") %>%
    left_join(tp %>% rename(sample_id = sampleId), by = "sample_id") %>%
    left_join(cna %>% rename(sample_id = sampleId), by = "sample_id") %>%
    left_join(rna %>% rename(sample_id = sampleId), by = "sample_id") %>%
    left_join(prot %>% rename(sample_id = sampleId), by = "sample_id")
  out
}

# Every study must load completely, otherwise the script stops
res <- list()
for (s in studies) res[[s]] <- load_study(s)

# Stack the studies and remove duplicates by patient ID (priority = order of STUDIES)
ord <- names(res)
cohorts <- bind_rows(res) %>%
  mutate(cohort = factor(cohort, levels = ord)) %>%
  arrange(cohort, patient_id) %>%
  distinct(patient_id, .keep_all = TRUE) %>%
  mutate(cohort = as.character(cohort))

info <- tryCatch(cb_get("/info"), error = function(e) list(note = "info not available"))
saveRDS(list(cohorts = cohorts, retrieved = Sys.time(), api_info = info, studies = names(res)),
        file.path(DIR_PROC, "ec_cohorts.rds"))
message("\nDone. Patients per cohort:")
print(table(cohorts$cohort))
message("Saved: ", file.path(DIR_PROC, "ec_cohorts.rds"))
writeLines(capture.output(sessionInfo()), file.path(DIR_LOG, "sessionInfo_fetch.txt"))
