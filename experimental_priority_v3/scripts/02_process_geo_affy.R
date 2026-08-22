#!/usr/bin/env Rscript
# =============================================================================
# 02_process_geo_affy.R
# -----------------------------------------------------------------------------
# Reproducible RMA + limma processing of the public Affymetrix GEO datasets
# used for the secondary model's public_host_response_component:
#
#   GSE74988  Homo sapiens  (duodenal biopsy; L. plantarum WCFS1 / CIP104448 /
#             CIP104450 vs placebo). CROSSOVER design -> subject-blocked limma.
#   GSE87368  Mus musculus  (colon; L. plantarum WCFS1, L. casei BL23,
#             B. breve vs vehicle/PBS). Comparator-aware contrasts.
#
# This script ONLY uses public transcriptomic data. It never reads wet-lab
# behavioral/qPCR/molecular/glial outcomes and never extracts effect sizes from
# figures. If raw CEL files or required Bioconductor packages are unavailable,
# it writes a missing-data record and exits WITHOUT fabricating any contrast.
#
# Outputs (data/geo_cache/): one limma topTable CSV per contrast with columns
#   gene_symbol, transcript_cluster_id, logFC, AveExpr, t, P.Value, adj.P.Val,
#   B, contrast, dataset, organism, strain, comparator
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
proj_dir <- if (length(args) >= 1) args[[1]] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..")

`%||%` <- function(a, b) if (is.null(a)) b else a

root <- normalizePath(file.path(dirname(normalizePath(sub("--file=", "",
        grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ".."), mustWork = FALSE)
geo_cache <- file.path(root, "data", "geo_cache")
raw_root  <- file.path(root, "data", "geo_raw")          # optional CEL location
audit_dir <- file.path(root, "outputs", "audit")
dir.create(geo_cache, showWarnings = FALSE, recursive = TRUE)
dir.create(audit_dir, showWarnings = FALSE, recursive = TRUE)

write_missing <- function(reason) {
  msg <- data.frame(
    step = "02_process_geo_affy.R",
    status = "missing_or_unavailable",
    reason = reason,
    action = "No contrast fabricated. Pipeline falls back to previously cached RMA/limma contrasts if present.",
    stringsAsFactors = FALSE
  )
  utils::write.csv(msg, file.path(audit_dir, "02_geo_processing_status.csv"), row.names = FALSE)
  cat(sprintf("[02] %s\n", reason))
}

have_bioc <- requireNamespace("affy", quietly = TRUE) &&
             requireNamespace("limma", quietly = TRUE) &&
             requireNamespace("oligo", quietly = TRUE)

if (!have_bioc) {
  write_missing("Bioconductor affy/oligo/limma not installed; using cached RMA/limma contrasts.")
  quit(status = 0)
}

# ----------------------------------------------------------------------------
# Generic processor: RMA-normalize CEL files, fit limma with optional subject
# blocking, emit one topTable per probiotic-vs-comparator contrast.
# ----------------------------------------------------------------------------
process_dataset <- function(gse, organism, meta_csv, block_by_subject) {
  cel_dir <- file.path(raw_root, gse)
  if (!dir.exists(cel_dir) || length(list.files(cel_dir, pattern = "\\.CEL$", ignore.case = TRUE)) == 0) {
    cat(sprintf("[02] %s: no CEL files at %s -> skipped (cached contrasts retained)\n", gse, cel_dir))
    return(invisible(NULL))
  }
  if (!file.exists(meta_csv)) {
    cat(sprintf("[02] %s: sample metadata %s missing -> skipped\n", gse, meta_csv))
    return(invisible(NULL))
  }
  meta <- utils::read.csv(meta_csv, stringsAsFactors = FALSE)

  suppressMessages({
    library(oligo); library(limma)
  })
  cels <- list.celfiles(cel_dir, full.names = TRUE)
  raw  <- read.celfiles(cels)
  eset <- oligo::rma(raw)                      # RMA normalization
  expr <- Biobase::exprs(eset)

  # align metadata to columns by GSM id embedded in filename
  gsm <- sub("_.*$", "", basename(colnames(expr)))
  rownames(meta) <- meta$gsm_id
  meta <- meta[gsm, , drop = FALSE]
  treatment <- factor(meta$treatment)

  if (block_by_subject && !is.null(meta$subject_id)) {
    subject <- factor(meta$subject_id)
    design  <- model.matrix(~ 0 + treatment)
    colnames(design) <- levels(treatment)
    corfit  <- duplicateCorrelation(expr, design, block = subject)
    fit     <- lmFit(expr, design, block = subject, correlation = corfit$consensus)
  } else {
    design  <- model.matrix(~ 0 + treatment)
    colnames(design) <- levels(treatment)
    fit     <- lmFit(expr, design)
  }

  # Build all probiotic-vs-comparator contrasts present in the design
  comparator <- if ("Placebo" %in% levels(treatment)) "Placebo" else
                if ("PBS" %in% levels(treatment)) "PBS" else
                if ("vehicle" %in% levels(treatment)) "vehicle" else levels(treatment)[1]
  probiotics <- setdiff(levels(treatment), comparator)
  for (strain in probiotics) {
    cm <- limma::makeContrasts(contrasts = paste0(strain, "-", comparator), levels = design)
    fit2 <- eBayes(contrasts.fit(fit, cm))
    tt <- limma::topTable(fit2, number = Inf, sort.by = "none")
    tt$gene_symbol <- rownames(tt)
    tt$contrast <- paste0(strain, "_vs_", comparator)
    tt$dataset <- gse
    tt$organism <- organism
    tt$strain <- strain
    tt$comparator <- comparator
    out <- file.path(geo_cache, sprintf("%s_limma_%s_vs_%s.csv", gse, strain, comparator))
    utils::write.csv(tt, out, row.names = FALSE)
    cat(sprintf("[02] wrote %s\n", out))
  }
}

tryCatch({
  process_dataset("GSE74988", "human",
                  file.path(geo_cache, "GSE74988_sample_metadata.csv"),
                  block_by_subject = TRUE)
  process_dataset("GSE87368", "mouse",
                  file.path(geo_cache, "GSE87368_sample_metadata.csv"),
                  block_by_subject = FALSE)
  cat("[02] GEO processing complete.\n")
}, error = function(e) {
  write_missing(paste("processing error:", conditionMessage(e)))
})

