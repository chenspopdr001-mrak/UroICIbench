#!/usr/bin/env Rscript
# 03_run_full_replication_v2.R
# Version 2 (addresses Codex NEEDS_FIX V01-V06):
# - V01: Direct S13 vs JAVELIN101.rds verification, S13 vs S16 scientific-notation max_abs_diff,
#        field-by-field S11 aggregate audit, S16 ID uniqueness, phase3 cache SHA-256 in sources.tsv
# - V02: Explicit coxph() warning capture (coxph_warning, converged_no_warning)
# - V03: Exact Motzer et al. Fig. 2c published 95% CIs & method-specific discrepancy notes
# - V06: Full empirical erratum audit of S4A (255 tests), S3 (153 exact-size random tests + global BH),
#        and S5D (4-method cross-signature rank correlations for PFS & OS)

suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(survival)
  library(GSVA)
  library(singscore)
  library(BiocParallel)
})

t_start <- Sys.time()
cat(sprintf("=== UroICIbench 3-Signature Replication v2 Started: %s ===\n", format(t_start, "%Y-%m-%d %H:%M:%S %Z")))

OUT_DIR <- path.expand("~/UroICIbench/signature_replication_v1/run_v2/results")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ==================== 1. LOAD INPUTS & SHA-256 ====================
fp_jav_xlsx   <- path.expand("~/UroICIbench/data/raw/javelin101_motzer2020/41591_2020_1044_MOESM3_ESM.xlsx")
fp_im_tpm     <- path.expand("~/UroICIbench/data/raw/rcc_iatlas_immotion150_2018/data_mrna_seq_tpm.txt")
fp_im_pt      <- path.expand("~/UroICIbench/data/raw/rcc_iatlas_immotion150_2018/data_clinical_patient.txt")
fp_im_sm      <- path.expand("~/UroICIbench/data/raw/rcc_iatlas_immotion150_2018/data_clinical_sample.txt")
fp_imv_pt     <- path.expand("~/UroICIbench/data/raw/blca_iatlas_imvigor210_2017/data_clinical_patient.txt")
fp_imv_sm     <- path.expand("~/UroICIbench/data/raw/blca_iatlas_imvigor210_2017/data_clinical_sample.txt")
fp_im_rds     <- path.expand("~/UroICIbench/data/harmonized/IMmotion150.rds")
fp_jav_rds    <- path.expand("~/UroICIbench/data/harmonized/JAVELIN101.rds")
fp_cm_rds     <- path.expand("~/UroICIbench/data/harmonized/CheckMate025.rds")
fp_imv_rds    <- path.expand("~/UroICIbench/data/harmonized/IMvigor210.rds")
fp_sig_rds    <- path.expand("~/UroICIbench/data/signatures/signature_bundle.rds")
fp_cache_rds  <- path.expand("~/UroICIbench/results/phase3/all_cohort_signature_scores.rds")

sha256_file <- function(p) {
  if (!file.exists(p)) return(NA_character_)
  strsplit(system2("sha256sum", shQuote(p), stdout = TRUE), "\\s+")[[1]][1]
}

im_obj  <- readRDS(fp_im_rds)
jav_obj <- readRDS(fp_jav_rds)
cm_obj  <- readRDS(fp_cm_rds)
imv_obj <- readRDS(fp_imv_rds)
sig_bundle   <- readRDS(fp_sig_rds)
legacy_sets  <- sig_bundle$genesets
cache_scores <- readRDS(fp_cache_rds)

# Source-level endpoint decoding (exact logic from UroICIbench v0.2.2 endpoint.R)
source_status_cbio <- function(cl, raw_dir, ep = c("PFS", "OS")) {
  rd <- function(name) read.delim(file.path(raw_dir, paste0("data_clinical_", name, ".txt")),
                                  comment.char = "#", check.names = FALSE, na.strings = c("", "NA"))
  raw <- merge(rd("sample"), rd("patient"), by = "PATIENT_ID", all.x = TRUE)
  stopifnot(!anyDuplicated(raw$SAMPLE_ID))
  j <- match(cl$sample_id, raw$SAMPLE_ID)
  stopifnot(!anyNA(j))
  raw <- raw[j, ]
  for (e in ep) {
    field <- paste0(e, "_STATUS")
    if (!field %in% names(raw)) next
    status <- trimws(as.character(raw[[field]]))
    status[status %in% c("[Not Available]", "Not Available")] <- NA_character_
    stopifnot(all(is.na(status) | grepl("^[01](:|$)", status)))
    cl[[paste0(tolower(e), "_event")]] <- as.integer(substr(status, 1, 1))
  }
  cl
}
im_obj$clinical  <- source_status_cbio(im_obj$clinical,  path.expand("~/UroICIbench/data/raw/rcc_iatlas_immotion150_2018"), ep = "PFS")
imv_obj$clinical <- source_status_cbio(imv_obj$clinical, path.expand("~/UroICIbench/data/raw/blca_iatlas_imvigor210_2017"), ep = "OS")
stopifnot(sum(im_obj$clinical$pfs_event == 1L) == 164L, sum(im_obj$clinical$pfs_event == 0L) == 99L)

# ==================== 2. V01 DIRECT S8/S11/S13/S15/S16 AUDIT ====================
cat("V01: Reading JAVELIN official sheets directly (S8, S11, S13, S15, S16)...\n")
s8_raw <- suppressMessages(read_excel(fp_jav_xlsx, sheet = "S8_Renal101_Angio_signature", col_names = FALSE))
s8_genes <- sort(unique(na.omit(trimws(as.character(unlist(s8_raw[-1, ]))))))
stopifnot(length(s8_genes) == 26L)

s11 <- suppressMessages(read_excel(fp_jav_xlsx, sheet = "S11_Clinical_data", skip = 1, na = c("", "NA", "N/A")))
s13_raw <- suppressMessages(read_excel(fp_jav_xlsx, sheet = "S13_Gene_expression_TPM", skip = 1))
s15 <- suppressMessages(read_excel(fp_jav_xlsx, sheet = "S15_Pathway_genesets", skip = 1, col_names = FALSE))
s16 <- suppressMessages(read_excel(fp_jav_xlsx, sheet = "S16_Pathway_scores", skip = 1))

# Build matrix directly from S13 (exact logic from 04e_harmonize_javelin101.R)
s13_genes_raw <- as.character(s13_raw[[1]])
s13_mat <- as.matrix(s13_raw[, -1, drop = FALSE])
suppressWarnings(storage.mode(s13_mat) <- "numeric")
rownames(s13_mat) <- s13_genes_raw
colnames(s13_mat) <- trimws(as.character(colnames(s13_mat)))
keep_s13 <- !is.na(rownames(s13_mat)) & rownames(s13_mat) != ""
s13_mat <- s13_mat[keep_s13, , drop = FALSE]
n_s13_dup_genes <- sum(duplicated(rownames(s13_mat)))
if (n_s13_dup_genes > 0) {
  ord <- order(rowMeans(s13_mat, na.rm = TRUE), decreasing = TRUE)
  s13_mat <- s13_mat[ord, , drop = FALSE]
  s13_mat <- s13_mat[!duplicated(rownames(s13_mat)), , drop = FALSE]
}

# Compare S13 direct matrix against harmonized JAVELIN101.rds
same_genes <- identical(rownames(s13_mat), rownames(jav_obj$expr))
same_samples <- identical(colnames(s13_mat), colnames(jav_obj$expr))
s13_vs_rds_max_diff <- if (same_genes && same_samples) max(abs(s13_mat - jav_obj$expr), na.rm = TRUE) else NA_real_
s13_na_count <- sum(is.na(s13_mat))
cat(sprintf("  S13 vs JAVELIN101.rds: same_genes=%s (%d), same_samples=%s (%d), dup_genes_dropped=%d, NA_cells=%d, max_abs_diff=%.3e\n",
            same_genes, nrow(s13_mat), same_samples, ncol(s13_mat), n_s13_dup_genes, s13_na_count, s13_vs_rds_max_diff))

# S16 ID uniqueness & direct S13 -> S16 verification
s16_ids <- trimws(as.character(s16[[1]]))
n_s16_dup <- sum(duplicated(s16_ids))
stopifnot(length(s16_ids) == 726L, n_s16_dup == 0L, setequal(s16_ids, colnames(s13_mat)))
s16_aligned <- s16[match(colnames(s13_mat), s16_ids), ]

score_zmean <- function(ex, genes) {
  g <- intersect(genes, rownames(ex))
  zmat <- t(scale(t(ex[g, , drop = FALSE])))
  colMeans(zmat, na.rm = TRUE)
}
score_logmean <- function(ex, genes) {
  g <- intersect(genes, rownames(ex))
  colMeans(ex[g, , drop = FALSE], na.rm = TRUE)
}

orig_defs <- list(
  IMmotion_Teff  = c("CD8A", "EOMES", "PRF1", "IFNG", "CD274"),
  IMmotion_Angio = c("VEGFA", "KDR", "ESM1", "PECAM1", "ANGPTL4", "CD34"),
  JAVELIN_Angio  = s8_genes
)
legacy_defs <- list(
  IMmotion_Teff  = sort(legacy_sets[["IMmotion_Teff"]]),
  IMmotion_Angio = sort(legacy_sets[["IMmotion_Angio"]]),
  JAVELIN_Angio  = sort(legacy_sets[["JAVELIN_Angio"]])
)

diff_s13_rc3  <- max(abs(as.numeric(s16_aligned$B9991003_rc3_Angiogenesis) - score_zmean(s13_mat, orig_defs$JAVELIN_Angio)))
diff_s13_teff <- max(abs(as.numeric(s16_aligned$MCDERMOTT_TEFF) - score_zmean(s13_mat, orig_defs$IMmotion_Teff)))
diff_s13_ang  <- max(abs(as.numeric(s16_aligned$MCDERMOTT_ANGIO) - score_zmean(s13_mat, orig_defs$IMmotion_Angio)))
cat(sprintf("  Direct S13 -> S16 max_abs_diff: rc3_Angio=%.3e, MCDERMOTT_TEFF=%.3e, MCDERMOTT_ANGIO=%.3e\n",
            diff_s13_rc3, diff_s13_teff, diff_s13_ang))

# Field-by-field aggregate audit of S11 (pre-match full 886 rows + matched 726 rows)
s11$ID <- trimws(as.character(s11$ID))
s11_full_n <- nrow(s11)
s11_full_na_id <- sum(is.na(s11$ID))
s11_full_dup_id <- sum(duplicated(s11$ID))
stopifnot(s11_full_na_id == 0L, s11_full_dup_id == 0L)
s11_726 <- s11[match(colnames(s13_mat), s11$ID), ]
stopifnot(nrow(s11_726) == 726L, !anyNA(s11_726$ID), sum(duplicated(s11_726$ID)) == 0L)

audit_rows <- list(
  data.frame(sheet = "S11_full_886", field = "ID_pre_match", n_total = s11_full_n,
             n_missing = s11_full_na_id, n_duplicate = s11_full_dup_id,
             summary_value = sprintf("Pre-match full S11_Clinical_data: %d rows, %d unique IDs, %d NA, %d duplicates", s11_full_n, length(unique(na.omit(s11$ID))), s11_full_na_id, s11_full_dup_id),
             stringsAsFactors = FALSE),
  data.frame(sheet = "S13_vs_RDS", field = "expression_matrix", n_total = nrow(s13_mat)*ncol(s13_mat),
             n_missing = s13_na_count, n_duplicate = n_s13_dup_genes,
             summary_value = sprintf("genes=%d, samples=%d, identical_order=%s, max_abs_diff=%.3e", nrow(s13_mat), ncol(s13_mat), same_genes && same_samples, s13_vs_rds_max_diff),
             stringsAsFactors = FALSE),
  data.frame(sheet = "S16_vs_S13", field = "B9991003_rc3_Angiogenesis", n_total = 726L,
             n_missing = sum(is.na(s16_aligned$B9991003_rc3_Angiogenesis)), n_duplicate = n_s16_dup,
             summary_value = sprintf("r=%.12f, max_abs_diff=%.3e", cor(as.numeric(s16_aligned$B9991003_rc3_Angiogenesis), score_zmean(s13_mat, orig_defs$JAVELIN_Angio)), diff_s13_rc3),
             stringsAsFactors = FALSE),
  data.frame(sheet = "S16_vs_S13", field = "MCDERMOTT_TEFF", n_total = 726L,
             n_missing = sum(is.na(s16_aligned$MCDERMOTT_TEFF)), n_duplicate = n_s16_dup,
             summary_value = sprintf("r=%.12f, max_abs_diff=%.3e", cor(as.numeric(s16_aligned$MCDERMOTT_TEFF), score_zmean(s13_mat, orig_defs$IMmotion_Teff)), diff_s13_teff),
             stringsAsFactors = FALSE),
  data.frame(sheet = "S16_vs_S13", field = "MCDERMOTT_ANGIO", n_total = 726L,
             n_missing = sum(is.na(s16_aligned$MCDERMOTT_ANGIO)), n_duplicate = n_s16_dup,
             summary_value = sprintf("r=%.12f, max_abs_diff=%.3e", cor(as.numeric(s16_aligned$MCDERMOTT_ANGIO), score_zmean(s13_mat, orig_defs$IMmotion_Angio)), diff_s13_ang),
             stringsAsFactors = FALSE),
  data.frame(sheet = "S11_726", field = "ID", n_total = 726L, n_missing = sum(is.na(s11_726$ID)), n_duplicate = sum(duplicated(s11_726$ID)),
             summary_value = sprintf("726 unique IDs matched 1:1 with S13 and S16 (pre-match S11 full sheet: %d rows, %d dup IDs)", s11_full_n, s11_full_dup_id), stringsAsFactors = FALSE),
  data.frame(sheet = "S11_726", field = "TRT01P", n_total = 726L, n_missing = sum(is.na(s11_726$TRT01P)), n_duplicate = NA_integer_,
             summary_value = paste(names(table(s11_726$TRT01P)), as.integer(table(s11_726$TRT01P)), sep = "=", collapse = "; "), stringsAsFactors = FALSE),
  data.frame(sheet = "S11_726", field = "PFS_P", n_total = 726L, n_missing = sum(is.na(as.numeric(s11_726$PFS_P))), n_duplicate = NA_integer_,
             summary_value = sprintf("min=%.4f, median=%.4f, max=%.4f months, n_nonpos=%d", min(as.numeric(s11_726$PFS_P)), median(as.numeric(s11_726$PFS_P)), max(as.numeric(s11_726$PFS_P)), sum(as.numeric(s11_726$PFS_P) <= 0)), stringsAsFactors = FALSE),
  data.frame(sheet = "S11_726", field = "PFS_P_CNSR", n_total = 726L, n_missing = sum(is.na(s11_726$PFS_P_CNSR)), n_duplicate = NA_integer_,
             summary_value = sprintf("0(event)=%d [med=%.2fm]; 1(censored)=%d [med=%.2fm]", sum(s11_726$PFS_P_CNSR == 0), median(as.numeric(s11_726$PFS_P)[s11_726$PFS_P_CNSR == 0]), sum(s11_726$PFS_P_CNSR == 1), median(as.numeric(s11_726$PFS_P)[s11_726$PFS_P_CNSR == 1])), stringsAsFactors = FALSE),
  data.frame(sheet = "S11_726", field = "AGE", n_total = 726L, n_missing = sum(is.na(as.numeric(s11_726$AGE))), n_duplicate = NA_integer_,
             summary_value = sprintf("min=%.0f, median=%.0f, max=%.0f years", min(as.numeric(s11_726$AGE), na.rm=T), median(as.numeric(s11_726$AGE), na.rm=T), max(as.numeric(s11_726$AGE), na.rm=T)), stringsAsFactors = FALSE),
  data.frame(sheet = "S11_726", field = "SEX", n_total = 726L, n_missing = sum(is.na(s11_726$SEX)), n_duplicate = NA_integer_,
             summary_value = paste(names(table(s11_726$SEX)), as.integer(table(s11_726$SEX)), sep = "=", collapse = "; "), stringsAsFactors = FALSE),
  data.frame(sheet = "S11_726", field = "PDL1FL", n_total = 726L, n_missing = sum(is.na(s11_726$PDL1FL)), n_duplicate = NA_integer_,
             summary_value = paste(names(table(s11_726$PDL1FL, useNA="ifany")), as.integer(table(s11_726$PDL1FL, useNA="ifany")), sep = "=", collapse = "; "), stringsAsFactors = FALSE),
  data.frame(sheet = "S11_726", field = "TCGA_cluster", n_total = 726L, n_missing = sum(is.na(s11_726$TCGA_cluster)), n_duplicate = NA_integer_,
             summary_value = paste(names(table(s11_726$TCGA_cluster, useNA="ifany")), as.integer(table(s11_726$TCGA_cluster, useNA="ifany")), sep = "=", collapse = "; "), stringsAsFactors = FALSE)
)
fwrite(bind_rows(audit_rows), file.path(OUT_DIR, "s11_s13_s16_audit.tsv"), sep = "\t")

# ==================== 3. SOURCES, SIGNATURE GENES, COHORT FLOW ====================
gene_rows <- list()
for (sid in c("IMmotion_Teff", "IMmotion_Angio", "JAVELIN_Angio")) {
  og <- sort(orig_defs[[sid]]); lg <- sort(legacy_defs[[sid]])
  for (g in sort(union(og, lg))) {
    in_o <- g %in% og; in_l <- g %in% lg
    st <- if (in_o && in_l) "shared" else if (in_o) "original_only" else "legacy_only"
    gene_rows[[length(gene_rows) + 1]] <- data.frame(
      signature_id = sid, gene_symbol = g, in_original = in_o, in_legacy_S2 = in_l, gene_status = st,
      present_in_IMmotion150 = g %in% rownames(im_obj$expr), present_in_JAVELIN101 = g %in% rownames(s13_mat),
      direction = ifelse(sid == "IMmotion_Teff", "favorable_ici", "favorable_tki_combo"),
      weight = ifelse(in_o, "equal_1", "legacy_unverified"),
      original_source = ifelse(sid == "JAVELIN_Angio", "Motzer et al. Nat Med 2020; S8 & S15 B9991003_rc3_Angiogenesis", "McDermott et al. Nat Med 2018; Methods & Fig. 2"),
      legacy_source = "UroICIbench v0.2.2 S2.csv (code/01_build_signature_catalog.R)",
      stringsAsFactors = FALSE
    )
  }
}
fwrite(bind_rows(gene_rows), file.path(OUT_DIR, "signature_genes.tsv"), sep = "\t")

sources_df <- data.frame(
  record_type = c(rep("input_raw", 6), rep("input_harmonized", 4), "input_catalog", "input_cache", rep("signature_method", 6)),
  id = c("JAVELIN_ESM_xlsx", "IMmotion150_TPM", "IMmotion150_clin_pt", "IMmotion150_clin_sm",
         "IMvigor210_clin_pt", "IMvigor210_clin_sm",
         "IMmotion150_rds", "JAVELIN101_rds", "CheckMate025_rds", "IMvigor210_rds",
         "signature_bundle_rds", "phase3_scores_cache_rds",
         "IMmotion_Teff__IMmotion150", "IMmotion_Teff__JAVELIN101",
         "IMmotion_Angio__IMmotion150", "IMmotion_Angio__JAVELIN101",
         "JAVELIN_Angio__JAVELIN101", "JAVELIN_Angio__IMmotion150"),
  trial_or_scope = c("JAVELIN101", "IMmotion150", "IMmotion150", "IMmotion150",
                     "IMvigor210", "IMvigor210",
                     "IMmotion150", "JAVELIN101", "CheckMate025", "IMvigor210",
                     "All_51_legacy", "All_7_cohorts_legacy_cache",
                     "IMmotion150 (source)", "JAVELIN101 (external)",
                     "IMmotion150 (source)", "JAVELIN101 (external)",
                     "JAVELIN101 (source)", "IMmotion150 (external)"),
  path_or_citation = c(
    "biotree:~/UroICIbench/data/raw/javelin101_motzer2020/41591_2020_1044_MOESM3_ESM.xlsx (Motzer et al. Nat Med 2020)",
    "biotree:~/UroICIbench/data/raw/rcc_iatlas_immotion150_2018/data_mrna_seq_tpm.txt (cBioPortal iAtlas)",
    "biotree:~/UroICIbench/data/raw/rcc_iatlas_immotion150_2018/data_clinical_patient.txt",
    "biotree:~/UroICIbench/data/raw/rcc_iatlas_immotion150_2018/data_clinical_sample.txt",
    "biotree:~/UroICIbench/data/raw/blca_iatlas_imvigor210_2017/data_clinical_patient.txt",
    "biotree:~/UroICIbench/data/raw/blca_iatlas_imvigor210_2017/data_clinical_sample.txt",
    "biotree:~/UroICIbench/data/harmonized/IMmotion150.rds",
    "biotree:~/UroICIbench/data/harmonized/JAVELIN101.rds",
    "biotree:~/UroICIbench/data/harmonized/CheckMate025.rds",
    "biotree:~/UroICIbench/data/harmonized/IMvigor210.rds",
    "biotree:~/UroICIbench/data/signatures/signature_bundle.rds",
    "biotree:~/UroICIbench/results/phase3/all_cohort_signature_scores.rds",
    "McDermott et al. Nat Med 2018 Fig. 2 & Methods",
    "McDermott et al. Nat Med 2018 -> Motzer et al. Nat Med 2020 S13/S16",
    "McDermott et al. Nat Med 2018 Fig. 2 & Methods",
    "McDermott et al. Nat Med 2018 -> Motzer et al. Nat Med 2020 S13/S16",
    "Motzer et al. Nat Med 2020 S8 & S16 B9991003_rc3_Angiogenesis",
    "Motzer et al. Nat Med 2020 S8 -> McDermott et al. Nat Med 2018 cBioPortal TPM"
  ),
  sha256 = c(
    sha256_file(fp_jav_xlsx), sha256_file(fp_im_tpm), sha256_file(fp_im_pt), sha256_file(fp_im_sm),
    sha256_file(fp_imv_pt), sha256_file(fp_imv_sm),
    sha256_file(fp_im_rds), sha256_file(fp_jav_rds), sha256_file(fp_cm_rds), sha256_file(fp_imv_rds),
    sha256_file(fp_sig_rds), sha256_file(fp_cache_rds),
    rep(NA_character_, 6)
  ),
  expr_scale_and_rule = c(
    sprintf("S13_Gene_expression_TPM: log2(TPM) verified identical to JAVELIN101.rds (max_abs_diff=%.3e); S16 verified vs S13 (max_abs_diff=%.3e to %.3e); calendar cutoff date not encoded in S11", s13_vs_rds_max_diff, min(diff_s13_rc3, diff_s13_teff, diff_s13_ang), max(diff_s13_rc3, diff_s13_teff, diff_s13_ang)),
    "cBioPortal iAtlas data_mrna_seq_tpm.txt: already log2(TPM+1) [0, 22.95]; no double log; calendar cutoff date not encoded in cBioPortal table",
    "PFS_MONTHS (months); PFS_STATUS 1:Progressed=164 events, 0:Not_Progressed=99 censored",
    "SAMPLE_ID <-> PATIENT_ID 1:1 (263 patients); arm from ICI_RX + NON_ICI_RX",
    "OS_MONTHS (months); OS_STATUS prefix decoding (0=censored, 1=event) for S3/S5D erratum audit",
    "SAMPLE_ID <-> PATIENT_ID link for IMvigor210 (N=347 OS for S3/S5D erratum audit)",
    paste0(im_obj$expr_scale, " (event column overridden from raw data_clinical_patient.txt)"),
    paste0(jav_obj$expr_scale, " (verified identical to direct S13 read, max_abs_diff=0)"),
    paste0(cm_obj$expr_scale, " (CM-025 N=250 OS for S4A erratum)"),
    paste0(imv_obj$expr_scale, " (N=347 OS for S3/S5D erratum audit)"),
    "51 legacy gene sets (identical to v0.2.2 S2.csv)",
    "Required by script for regression check against cached legacy ssGSEA scores (max_abs_diff=0)",
    "Original: counts->edgeR/voom->mean(log2-CPM); Here: mean(log2_TPM+1) of 5 genes + z-mean sensitivity",
    sprintf("Primary source approx: mean(log2_TPM) of 5 genes; exact S16$MCDERMOTT_TEFF = mean(gene-Z) (max_abs_diff vs S13 = %.3e)", diff_s13_teff),
    "Original: counts->edgeR/voom->mean(log2-CPM); Here: mean(log2_TPM+1) of 6 genes + z-mean sensitivity",
    sprintf("Primary source approx: mean(log2_TPM) of 6 genes; exact S16$MCDERMOTT_ANGIO = mean(gene-Z) (max_abs_diff vs S13 = %.3e)", diff_s13_ang),
    sprintf("Exact author score S16$B9991003_rc3_Angiogenesis = mean(gene-Z) of S8 26 genes on S13 (max_abs_diff = %.3e)", diff_s13_rc3),
    "Exact Motzer formula mean(gene-Z) of S8 26 genes across N=263 on iAtlas log2(TPM+1) + log-mean sensitivity"
  ),
  verification_grade = c(rep("input_verified", 12),
                         "原基因集、近似预处理", "原基因集、近似预处理",
                         "原基因集、近似预处理", "原基因集、近似预处理",
                         "原始发表分数或完整实现", "原基因集、近似预处理"),
  stringsAsFactors = FALSE
)
fwrite(sources_df, file.path(OUT_DIR, "sources.tsv"), sep = "\t")

im_cl  <- im_obj$clinical
jav_cl <- jav_obj$clinical

cohort_flow_df <- bind_rows(
  data.frame(trial="IMmotion150", step="1_raw_iAtlas", arm="All_3_arms", n_patients=263L, n_events=164L, n_censored=99L,
             time_unit="months", endpoint="PFS (IRF/iAtlas)", event_coding="1:Progressed=1; 0:Not_Progressed=0",
             data_cutoff="Not encoded in cBioPortal table (McDermott et al. Nat Med 2018 primary analysis)",
             notes="1 row/patient; 263/263 complete RNA+PFS; matches McDermott et al. RNA-seq cohort", stringsAsFactors=FALSE),
  data.frame(trial="IMmotion150", step="2_by_arm", arm=c("Atezo+Bev (ICI_Combo)","Sunitinib (Targeted)","Atezo_Mono (ICI_Mono)"),
             n_patients=c(sum(im_cl$arm_group=="ICI_Combo"), sum(im_cl$arm_group=="Targeted"), sum(im_cl$arm_group=="ICI_Mono")),
             n_events=c(sum(im_cl$pfs_event[im_cl$arm_group=="ICI_Combo"]==1L), sum(im_cl$pfs_event[im_cl$arm_group=="Targeted"]==1L), sum(im_cl$pfs_event[im_cl$arm_group=="ICI_Mono"]==1L)),
             n_censored=c(sum(im_cl$pfs_event[im_cl$arm_group=="ICI_Combo"]==0L), sum(im_cl$pfs_event[im_cl$arm_group=="Targeted"]==0L), sum(im_cl$pfs_event[im_cl$arm_group=="ICI_Mono"]==0L)),
             time_unit="months", endpoint="PFS", event_coding="1:Progressed=1; 0:Not_Progressed=0",
             data_cutoff="Not encoded in cBioPortal table",
             notes=c("Primary numerator arm","Primary reference arm","Cutpoint ref & anchor only"), stringsAsFactors=FALSE),
  data.frame(trial="IMmotion150", step="3_primary_2arm_contrast", arm="Atezo+Bev vs Sunitinib", n_patients=177L, n_events=113L, n_censored=64L,
             time_unit="months", endpoint="PFS", event_coding="1:Progressed=1; 0:Not_Progressed=0",
             data_cutoff="Not encoded in cBioPortal table", notes="Exact match to UroICIbench v0.2.2 S4A (n=177, events=113)", stringsAsFactors=FALSE),
  data.frame(trial="JAVELIN101", step="1_raw_S11_ITT", arm="All_randomized_S11", n_patients=nrow(s11),
             n_events=sum(s11$PFS_P_CNSR==0, na.rm=TRUE), n_censored=sum(s11$PFS_P_CNSR==1, na.rm=TRUE),
             time_unit="months", endpoint="PFS_P (IRC)", event_coding="CDISC: PFS_P_CNSR=0 event; 1 censored; 1 NA row",
             data_cutoff="Not encoded in S11 (Motzer et al. Nat Med 2020 first interim PFS analysis)",
             notes="441 Avelumab+Axitinib, 444 Sunitinib, 1 NA TRT01P/PFS (total 886)", stringsAsFactors=FALSE),
  data.frame(trial="JAVELIN101", step="2_S11_intersect_S13_S16", arm="All_2_arms_RNAseq", n_patients=726L, n_events=358L, n_censored=368L,
             time_unit="months", endpoint="PFS_P (IRC)", event_coding="PFS_P_CNSR=0 -> event=1; 1 -> censored=0",
             data_cutoff="Not encoded in S11",
             notes="Workbook S11∩S13∩S16 N=726 (354+372, 0 NA, 0 dup). Paper text states N=720 (350+370); no exclusion flag in S11 separates 6 patients, so all 726 retained; both denominators reported.", stringsAsFactors=FALSE),
  data.frame(trial="JAVELIN101", step="3_by_arm_and_primary_contrast",
             arm=c("Avelumab+Axitinib (ICI_Combo)","Sunitinib (Targeted)","Avelumab+Axitinib vs Sunitinib"),
             n_patients=c(354L, 372L, 726L),
             n_events=c(sum(jav_cl$pfs_event[jav_cl$arm_group=="ICI_Combo"]==1L), sum(jav_cl$pfs_event[jav_cl$arm_group=="Targeted"]==1L), 358L),
             n_censored=c(sum(jav_cl$pfs_event[jav_cl$arm_group=="ICI_Combo"]==0L), sum(jav_cl$pfs_event[jav_cl$arm_group=="Targeted"]==0L), 368L),
             time_unit="months", endpoint="PFS_P (IRC)", event_coding="PFS_P_CNSR=0 -> event=1; 1 -> censored=0",
             data_cutoff="Not encoded in S11",
             notes=c("Paper text N=350; workbook N=354","Paper text N=370; workbook N=372","Exact match to UroICIbench v0.2.2 S4A (n=726, events=358)"), stringsAsFactors=FALSE)
)
fwrite(cohort_flow_df, file.path(OUT_DIR, "cohort_flow.tsv"), sep = "\t")

# ==================== 4. SCORING (LEGACY & ERRATUM) ====================
prep_ex_legacy <- function(ex) {
  ex <- ex[rowSums(!is.na(ex)) >= ncol(ex) * 0.8, , drop = FALSE]
  if (anyNA(ex)) {
    for (i in which(rowSums(is.na(ex)) > 0)) {
      m <- median(ex[i, ], na.rm = TRUE)
      ex[i, is.na(ex[i, ])] <- if (is.finite(m)) m else 0
    }
  }
  ex
}
run_ssgsea_51 <- function(ex, sets_list) {
  ex_p <- prep_ex_legacy(ex)
  usable <- lapply(sets_list, intersect, rownames(ex_p))
  usable <- usable[lengths(usable) >= 2]
  gsva(ssgseaParam(ex_p, usable, minSize = 2, normalize = TRUE), BPPARAM = SerialParam(), verbose = FALSE)
}

cat("Running legacy & erratum 51-signature ssGSEA across IM150, JAV101, CM025...\n")
ss_im_leg  <- run_ssgsea_51(im_obj$expr, legacy_sets)
ss_jav_leg <- run_ssgsea_51(s13_mat, legacy_sets)
ss_cm_leg  <- run_ssgsea_51(cm_obj$expr, legacy_sets)

erratum_sets <- legacy_sets
erratum_sets[["JAVELIN_Angio"]] <- s8_genes
ss_im_err  <- run_ssgsea_51(im_obj$expr, erratum_sets)
ss_jav_err <- run_ssgsea_51(s13_mat, erratum_sets)
ss_cm_err  <- run_ssgsea_51(cm_obj$expr, erratum_sets)

# Build score dictionaries
sc_im <- list(
  IMmotion_Teff  = list(orig_source_logmean = score_logmean(im_obj$expr[, im_cl$sample_id], orig_defs$IMmotion_Teff),
                        orig_alt_zmean      = score_zmean(im_obj$expr[, im_cl$sample_id], orig_defs$IMmotion_Teff),
                        orig_ssgsea         = ss_im_leg["IMmotion_Teff", im_cl$sample_id]),
  IMmotion_Angio = list(orig_source_logmean = score_logmean(im_obj$expr[, im_cl$sample_id], orig_defs$IMmotion_Angio),
                        orig_alt_zmean      = score_zmean(im_obj$expr[, im_cl$sample_id], orig_defs$IMmotion_Angio),
                        orig_ssgsea         = ss_im_leg["IMmotion_Angio", im_cl$sample_id]),
  JAVELIN_Angio  = list(orig_source_zmean   = score_zmean(im_obj$expr[, im_cl$sample_id], orig_defs$JAVELIN_Angio),
                        orig_alt_logmean    = score_logmean(im_obj$expr[, im_cl$sample_id], orig_defs$JAVELIN_Angio),
                        orig_ssgsea         = ss_im_err["JAVELIN_Angio", im_cl$sample_id],
                        legacy_ssgsea       = ss_im_leg["JAVELIN_Angio", im_cl$sample_id],
                        legacy_zmean        = score_zmean(im_obj$expr[, im_cl$sample_id], legacy_defs$JAVELIN_Angio),
                        legacy_logmean      = score_logmean(im_obj$expr[, im_cl$sample_id], legacy_defs$JAVELIN_Angio))
)
sc_jav <- list(
  IMmotion_Teff  = list(orig_source_logmean = score_logmean(s13_mat[, jav_cl$sample_id], orig_defs$IMmotion_Teff),
                        orig_alt_zmean_S16  = setNames(as.numeric(s16_aligned$MCDERMOTT_TEFF), jav_cl$sample_id),
                        orig_ssgsea         = ss_jav_leg["IMmotion_Teff", jav_cl$sample_id]),
  IMmotion_Angio = list(orig_source_logmean = score_logmean(s13_mat[, jav_cl$sample_id], orig_defs$IMmotion_Angio),
                        orig_alt_zmean_S16  = setNames(as.numeric(s16_aligned$MCDERMOTT_ANGIO), jav_cl$sample_id),
                        orig_ssgsea         = ss_jav_leg["IMmotion_Angio", jav_cl$sample_id]),
  JAVELIN_Angio  = list(orig_source_zmean_S16 = setNames(as.numeric(s16_aligned$B9991003_rc3_Angiogenesis), jav_cl$sample_id),
                        orig_alt_logmean      = score_logmean(s13_mat[, jav_cl$sample_id], orig_defs$JAVELIN_Angio),
                        orig_ssgsea           = ss_jav_err["JAVELIN_Angio", jav_cl$sample_id],
                        legacy_ssgsea         = ss_jav_leg["JAVELIN_Angio", jav_cl$sample_id],
                        legacy_zmean          = score_zmean(s13_mat[, jav_cl$sample_id], legacy_defs$JAVELIN_Angio),
                        legacy_logmean        = score_logmean(s13_mat[, jav_cl$sample_id], legacy_defs$JAVELIN_Angio))
)

# ==================== 5. SCORE AGREEMENT ====================
calc_pair_agree <- function(trial, sig, ref_pop, label_a, va, label_b, vb, decomposition_type) {
  ok <- is.finite(va) & is.finite(vb); va <- va[ok]; vb <- vb[ok]
  hi_a <- va >= median(va); hi_b <- vb >= median(vb); agr <- mean(hi_a == hi_b)
  data.frame(trial=trial, signature_id=sig, reference_population=ref_pop, n=length(va),
             score_A=label_a, score_B=label_b, decomposition_type=decomposition_type,
             spearman_rho=cor(va, vb, method="spearman"), pearson_r=cor(va, vb, method="pearson"),
             median_split_agreement=agr, median_split_discordance=1-agr,
             n_reclassified=sum(hi_a != hi_b), stringsAsFactors=FALSE)
}
agree_rows <- list(
  calc_pair_agree("IMmotion150","IMmotion_Teff","All_3_arms (N=263)","orig_source_logmean",sc_im$IMmotion_Teff$orig_source_logmean,"orig_ssgsea (legacy_0.2.2)",sc_im$IMmotion_Teff$orig_ssgsea,"algorithm_only (list identical)"),
  calc_pair_agree("IMmotion150","IMmotion_Teff","All_3_arms (N=263)","orig_source_logmean",sc_im$IMmotion_Teff$orig_source_logmean,"orig_alt_zmean",sc_im$IMmotion_Teff$orig_alt_zmean,"formula_sensitivity (logmean vs zmean)"),
  calc_pair_agree("IMmotion150","IMmotion_Angio","All_3_arms (N=263)","orig_source_logmean",sc_im$IMmotion_Angio$orig_source_logmean,"orig_ssgsea (legacy_0.2.2)",sc_im$IMmotion_Angio$orig_ssgsea,"algorithm_only (list identical)"),
  calc_pair_agree("IMmotion150","IMmotion_Angio","All_3_arms (N=263)","orig_source_logmean",sc_im$IMmotion_Angio$orig_source_logmean,"orig_alt_zmean",sc_im$IMmotion_Angio$orig_alt_zmean,"formula_sensitivity (logmean vs zmean)"),
  calc_pair_agree("IMmotion150","JAVELIN_Angio","All_3_arms (N=263)","orig_S8_source_zmean",sc_im$JAVELIN_Angio$orig_source_zmean,"legacy_S2_ssgsea (legacy_0.2.2)",sc_im$JAVELIN_Angio$legacy_ssgsea,"total (gene_list + algorithm)"),
  calc_pair_agree("IMmotion150","JAVELIN_Angio","All_3_arms (N=263)","orig_S8_source_zmean",sc_im$JAVELIN_Angio$orig_source_zmean,"orig_S8_ssgsea",sc_im$JAVELIN_Angio$orig_ssgsea,"algorithm_only (orig S8 list)"),
  calc_pair_agree("IMmotion150","JAVELIN_Angio","All_3_arms (N=263)","orig_S8_source_zmean",sc_im$JAVELIN_Angio$orig_source_zmean,"legacy_S2_zmean",sc_im$JAVELIN_Angio$legacy_zmean,"gene_list_only (zmean formula)"),
  calc_pair_agree("IMmotion150","JAVELIN_Angio","All_3_arms (N=263)","orig_S8_ssgsea",sc_im$JAVELIN_Angio$orig_ssgsea,"legacy_S2_ssgsea (legacy_0.2.2)",sc_im$JAVELIN_Angio$legacy_ssgsea,"gene_list_only (ssGSEA formula)"),
  calc_pair_agree("IMmotion150","JAVELIN_Angio","All_3_arms (N=263)","orig_S8_source_zmean",sc_im$JAVELIN_Angio$orig_source_zmean,"orig_S8_alt_logmean",sc_im$JAVELIN_Angio$orig_alt_logmean,"formula_sensitivity (zmean vs logmean)"),
  calc_pair_agree("JAVELIN101","IMmotion_Teff","All_2_arms (N=726)","orig_source_logmean",sc_jav$IMmotion_Teff$orig_source_logmean,"orig_ssgsea (legacy_0.2.2)",sc_jav$IMmotion_Teff$orig_ssgsea,"algorithm_only (list identical)"),
  calc_pair_agree("JAVELIN101","IMmotion_Teff","All_2_arms (N=726)","orig_source_logmean",sc_jav$IMmotion_Teff$orig_source_logmean,"S16_MCDERMOTT_TEFF (zmean)",sc_jav$IMmotion_Teff$orig_alt_zmean_S16,"formula_sensitivity (logmean vs S16 zmean)"),
  calc_pair_agree("JAVELIN101","IMmotion_Angio","All_2_arms (N=726)","orig_source_logmean",sc_jav$IMmotion_Angio$orig_source_logmean,"orig_ssgsea (legacy_0.2.2)",sc_jav$IMmotion_Angio$orig_ssgsea,"algorithm_only (list identical)"),
  calc_pair_agree("JAVELIN101","IMmotion_Angio","All_2_arms (N=726)","orig_source_logmean",sc_jav$IMmotion_Angio$orig_source_logmean,"S16_MCDERMOTT_ANGIO (zmean)",sc_jav$IMmotion_Angio$orig_alt_zmean_S16,"formula_sensitivity (logmean vs S16 zmean)"),
  calc_pair_agree("JAVELIN101","JAVELIN_Angio","All_2_arms (N=726)","S16_rc3_Angio (orig_S8_zmean)",sc_jav$JAVELIN_Angio$orig_source_zmean_S16,"legacy_S2_ssgsea (legacy_0.2.2)",sc_jav$JAVELIN_Angio$legacy_ssgsea,"total (gene_list + algorithm)"),
  calc_pair_agree("JAVELIN101","JAVELIN_Angio","All_2_arms (N=726)","S16_rc3_Angio (orig_S8_zmean)",sc_jav$JAVELIN_Angio$orig_source_zmean_S16,"orig_S8_ssgsea",sc_jav$JAVELIN_Angio$orig_ssgsea,"algorithm_only (orig S8 list)"),
  calc_pair_agree("JAVELIN101","JAVELIN_Angio","All_2_arms (N=726)","S16_rc3_Angio (orig_S8_zmean)",sc_jav$JAVELIN_Angio$orig_source_zmean_S16,"legacy_S2_zmean",sc_jav$JAVELIN_Angio$legacy_zmean,"gene_list_only (zmean formula)"),
  calc_pair_agree("JAVELIN101","JAVELIN_Angio","All_2_arms (N=726)","orig_S8_ssgsea",sc_jav$JAVELIN_Angio$orig_ssgsea,"legacy_S2_ssgsea (legacy_0.2.2)",sc_jav$JAVELIN_Angio$legacy_ssgsea,"gene_list_only (ssGSEA formula)"),
  calc_pair_agree("JAVELIN101","JAVELIN_Angio","All_2_arms (N=726)","S16_rc3_Angio (orig_S8_zmean)",sc_jav$JAVELIN_Angio$orig_source_zmean_S16,"orig_S8_alt_logmean",sc_jav$JAVELIN_Angio$orig_alt_logmean,"formula_sensitivity (zmean vs logmean)")
)
fwrite(bind_rows(agree_rows), file.path(OUT_DIR, "score_agreement.tsv"), sep = "\t")

# ==================== 6. V03 SOURCE ANCHOR REPRODUCTION ====================
fit_binary_hr <- function(df, group_vec) {
  fit <- coxph(Surv(pfs_time, pfs_event) ~ group_vec, data = df)
  sm <- summary(fit)$coefficients[1, ]
  b <- unname(sm["coef"]); se <- unname(sm["se(coef)"]); p <- unname(sm["Pr(>|z|)"])
  list(n = nrow(df), events = sum(df$pfs_event == 1L), hr = exp(b), lo = exp(b - 1.96*se), hi = exp(b + 1.96*se), p = p)
}
repro_rows <- list()
for (mi in list(
  list(name="orig_source_logmean", teff=sc_im$IMmotion_Teff$orig_source_logmean, angio=sc_im$IMmotion_Angio$orig_source_logmean,
       note="Approximate preprocessing: cBioPortal iAtlas log2(TPM+1) equal-weight mean vs original edgeR/voom log2-CPM mean; same N=263 cutpoint denominator"),
  list(name="orig_alt_zmean", teff=sc_im$IMmotion_Teff$orig_alt_zmean, angio=sc_im$IMmotion_Angio$orig_alt_zmean,
       note="Alternative formula: gene-wise z-mean across N=263 on iAtlas log2(TPM+1) vs original edgeR/voom log2-CPM mean"),
  list(name="legacy_ssgsea", teff=sc_im$IMmotion_Teff$orig_ssgsea, angio=sc_im$IMmotion_Angio$orig_ssgsea,
       note="Legacy v0.2.2 normalized ssGSEA on identical 5g/6g lists across N=263 on iAtlas log2(TPM+1)")
)) {
  cut_a <- median(mi$angio); hi_a <- as.integer(mi$angio >= cut_a); idx_s <- which(im_cl$arm_group == "Targeted")
  r1 <- fit_binary_hr(im_cl[idx_s, ], hi_a[idx_s])
  repro_rows[[length(repro_rows)+1]] <- data.frame(
    trial="IMmotion150", signature_id="IMmotion_Angio", scoring_method=mi$name,
    estimand="Within-Sunitinib High vs Low (median across all 263)", ref_population_for_cut="All 3 arms (N=263)", cutpoint=cut_a,
    n_analysis=r1$n, events=r1$events, published_ref="McDermott et al. Nat Med 2018 Fig. 2", published_HR=0.31, published_CI="0.18-0.55",
    replicated_HR=r1$hr, replicated_lo=r1$lo, replicated_hi=r1$hi, replicated_p=r1$p, discrepancy_note=mi$note, stringsAsFactors=FALSE)
  cut_t <- median(mi$teff); hi_t <- mi$teff >= cut_t; idx_h2 <- which(hi_t & im_cl$arm_group %in% c("ICI_Combo","Targeted"))
  r2 <- fit_binary_hr(im_cl[idx_h2, ], as.integer(im_cl$arm_group[idx_h2] == "ICI_Combo"))
  repro_rows[[length(repro_rows)+1]] <- data.frame(
    trial="IMmotion150", signature_id="IMmotion_Teff", scoring_method=mi$name,
    estimand="Within-Teff-High Atezo+Bev vs Sunitinib (median across all 263)", ref_population_for_cut="All 3 arms (N=263)", cutpoint=cut_t,
    n_analysis=r2$n, events=r2$events, published_ref="McDermott et al. Nat Med 2018 Fig. 2", published_HR=0.55, published_CI="0.32-0.95",
    replicated_HR=r2$hr, replicated_lo=r2$lo, replicated_hi=r2$hi, replicated_p=r2$p, discrepancy_note=mi$note, stringsAsFactors=FALSE)
}
for (mi in list(
  list(name="S16_rc3_Angio (orig_S8_zmean)", v=sc_jav$JAVELIN_Angio$orig_source_zmean_S16,
       note="Exact author-published S16 B9991003_rc3_Angiogenesis score (= S8 26g z-mean); workbook N=726 (354+372) vs paper text N=720 (350+370)"),
  list(name="orig_S8_alt_logmean", v=sc_jav$JAVELIN_Angio$orig_alt_logmean,
       note="Alternative equal-weight log2(TPM) mean on official S8 26 genes (no gene-wise z-scaling); workbook N=726 vs paper text N=720"),
  list(name="orig_S8_ssgsea", v=sc_jav$JAVELIN_Angio$orig_ssgsea,
       note="Algorithm shift only: normalized ssGSEA on official S8 26 genes vs published S16 z-mean; workbook N=726 vs paper text N=720"),
  list(name="legacy_S2_ssgsea", v=sc_jav$JAVELIN_Angio$legacy_ssgsea,
       note="Joint discrepancy (gene list S2 vs S8 + algorithm ssGSEA vs S16 z-mean); workbook N=726 vs paper text N=720")
)) {
  cut_j <- median(mi$v); hi_j <- as.integer(mi$v >= cut_j)
  for (ac in list(
    list(arm="Targeted",  label="Within-Sunitinib High vs Low (median across all 726)", pub_hr=0.56, pub_ci="0.420-0.741"),
    list(arm="ICI_Combo", label="Within-Avelumab+Axitinib High vs Low (median across all 726)", pub_hr=0.98, pub_ci="0.711-1.340")
  )) {
    idx_a <- which(jav_cl$arm_group == ac$arm)
    rj <- fit_binary_hr(jav_cl[idx_a, ], hi_j[idx_a])
    repro_rows[[length(repro_rows)+1]] <- data.frame(
      trial="JAVELIN101", signature_id="JAVELIN_Angio", scoring_method=mi$name,
      estimand=ac$label, ref_population_for_cut="All 2 arms (N=726)", cutpoint=cut_j,
      n_analysis=rj$n, events=rj$events, published_ref="Motzer et al. Nat Med 2020 Fig. 2c (PMC8493486)",
      published_HR=ac$pub_hr, published_CI=ac$pub_ci,
      replicated_HR=rj$hr, replicated_lo=rj$lo, replicated_hi=rj$hi, replicated_p=rj$p,
      discrepancy_note=mi$note, stringsAsFactors=FALSE)
  }
}
fwrite(bind_rows(repro_rows), file.path(OUT_DIR, "source_reproduction.tsv"), sep = "\t")

# ==================== 7. V02 UNIFIED INTERACTIONS WITH WARNING CAPTURE ====================
fit_interaction_one <- function(cl_df, score_vec, trial, sig_id, trial_role, gene_list_ver,
                                scoring_method, ver_grade, is_primary_ext, is_primary_source) {
  sub_idx <- which(cl_df$arm_group %in% c("ICI_Combo", "Targeted") &
                   is.finite(cl_df$pfs_time) & cl_df$pfs_time > 0 &
                   cl_df$pfs_event %in% c(0L, 1L) & is.finite(score_vec))
  d <- cl_df[sub_idx, , drop = FALSE]
  s_raw <- score_vec[sub_idx]
  d$T_arm <- as.integer(d$arm_group == "ICI_Combo")
  d$Z <- as.numeric(scale(s_raw))

  warns <- character(0)
  fit <- tryCatch(
    withCallingHandlers(
      coxph(Surv(pfs_time, pfs_event) ~ T_arm + Z + T_arm:Z, data = d),
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
    ),
    error = function(e) NULL
  )
  sm <- summary(fit)$coefficients["T_arm:Z", ]
  b <- unname(sm["coef"]); se <- unname(sm["se(coef)"]); p <- unname(sm["Pr(>|z|)"])
  zph <- tryCatch(cox.zph(fit)$table, error = function(e) NULL)
  ph_glob <- if (!is.null(zph)) unname(zph["GLOBAL", "p"]) else NA_real_
  ph_int  <- if (!is.null(zph) && "T_arm:Z" %in% rownames(zph)) unname(zph["T_arm:Z", "p"]) else NA_real_

  d_c <- d[d$T_arm == 1L, ]; d_c$z_a <- as.numeric(scale(s_raw[d$T_arm == 1L]))
  d_s <- d[d$T_arm == 0L, ]; d_s$z_a <- as.numeric(scale(s_raw[d$T_arm == 0L]))
  hr_c <- unname(exp(coef(coxph(Surv(pfs_time, pfs_event) ~ z_a, data = d_c))))
  hr_s <- unname(exp(coef(coxph(Surv(pfs_time, pfs_event) ~ z_a, data = d_s))))

  data.frame(
    signature_id=sig_id, trial=trial, trial_role=trial_role, gene_list_version=gene_list_ver,
    scoring_method=scoring_method, verification_grade=ver_grade,
    is_primary_external=is_primary_ext, is_primary_source=is_primary_source,
    n_total=nrow(d), n_combo=sum(d$T_arm==1L), n_sunitinib=sum(d$T_arm==0L),
    events_total=sum(d$pfs_event==1L), events_combo=sum(d$pfs_event[d$T_arm==1L]==1L),
    events_sunitinib=sum(d$pfs_event[d$T_arm==0L]==1L),
    beta_int=b, se_int=se, HR_int=exp(b), CI_lo=exp(b-1.96*se), CI_hi=exp(b+1.96*se), p_wald=p,
    hr_within_combo=hr_c, hr_within_sunitinib=hr_s,
    ph_global_p=ph_glob, ph_interaction_p=ph_int,
    coxph_warning=ifelse(length(warns)==0, "none", paste(warns, collapse="; ")),
    converged_no_warning=is.finite(b) && is.finite(se) && length(warns)==0,
    stringsAsFactors=FALSE
  )
}

interactions_df <- bind_rows(
  fit_interaction_one(im_cl,  sc_im$IMmotion_Teff$orig_source_logmean, "IMmotion150", "IMmotion_Teff", "source",   "original_5g", "source_logmean",   "原基因集、近似预处理", FALSE, TRUE),
  fit_interaction_one(im_cl,  sc_im$IMmotion_Teff$orig_alt_zmean,      "IMmotion150", "IMmotion_Teff", "source",   "original_5g", "alt_zmean",        "原基因集、近似预处理", FALSE, FALSE),
  fit_interaction_one(im_cl,  sc_im$IMmotion_Teff$orig_ssgsea,         "IMmotion150", "IMmotion_Teff", "source",   "original_5g", "legacy_ssgsea",    "仅有旧实现",           FALSE, FALSE),
  fit_interaction_one(jav_cl, sc_jav$IMmotion_Teff$orig_source_logmean,"JAVELIN101",  "IMmotion_Teff", "external", "original_5g", "source_logmean",   "原基因集、近似预处理", TRUE,  FALSE),
  fit_interaction_one(jav_cl, sc_jav$IMmotion_Teff$orig_alt_zmean_S16, "JAVELIN101",  "IMmotion_Teff", "external", "original_5g", "S16_zmean",        "原始发表分数或完整实现", FALSE, FALSE),
  fit_interaction_one(jav_cl, sc_jav$IMmotion_Teff$orig_ssgsea,        "JAVELIN101",  "IMmotion_Teff", "external", "original_5g", "legacy_ssgsea",    "仅有旧实现",           FALSE, FALSE),
  fit_interaction_one(im_cl,  sc_im$IMmotion_Angio$orig_source_logmean,"IMmotion150", "IMmotion_Angio","source",   "original_6g", "source_logmean",   "原基因集、近似预处理", FALSE, TRUE),
  fit_interaction_one(im_cl,  sc_im$IMmotion_Angio$orig_alt_zmean,     "IMmotion150", "IMmotion_Angio","source",   "original_6g", "alt_zmean",        "原基因集、近似预处理", FALSE, FALSE),
  fit_interaction_one(im_cl,  sc_im$IMmotion_Angio$orig_ssgsea,        "IMmotion150", "IMmotion_Angio","source",   "original_6g", "legacy_ssgsea",    "仅有旧实现",           FALSE, FALSE),
  fit_interaction_one(jav_cl, sc_jav$IMmotion_Angio$orig_source_logmean,"JAVELIN101", "IMmotion_Angio","external", "original_6g", "source_logmean",   "原基因集、近似预处理", TRUE,  FALSE),
  fit_interaction_one(jav_cl, sc_jav$IMmotion_Angio$orig_alt_zmean_S16, "JAVELIN101", "IMmotion_Angio","external", "original_6g", "S16_zmean",        "原始发表分数或完整实现", FALSE, FALSE),
  fit_interaction_one(jav_cl, sc_jav$IMmotion_Angio$orig_ssgsea,        "JAVELIN101", "IMmotion_Angio","external", "original_6g", "legacy_ssgsea",    "仅有旧实现",           FALSE, FALSE),
  fit_interaction_one(jav_cl, sc_jav$JAVELIN_Angio$orig_source_zmean_S16,"JAVELIN101","JAVELIN_Angio", "source",   "original_S8_26g", "S16_rc3_zmean",   "原始发表分数或完整实现", FALSE, TRUE),
  fit_interaction_one(jav_cl, sc_jav$JAVELIN_Angio$orig_alt_logmean,     "JAVELIN101","JAVELIN_Angio", "source",   "original_S8_26g", "alt_logmean",     "原基因集、近似预处理",   FALSE, FALSE),
  fit_interaction_one(jav_cl, sc_jav$JAVELIN_Angio$orig_ssgsea,          "JAVELIN101","JAVELIN_Angio", "source",   "original_S8_26g", "orig_S8_ssgsea",  "仅有旧实现",             FALSE, FALSE),
  fit_interaction_one(jav_cl, sc_jav$JAVELIN_Angio$legacy_ssgsea,        "JAVELIN101","JAVELIN_Angio", "source",   "legacy_S2_26g",   "legacy_ssgsea",   "仅有旧实现",             FALSE, FALSE),
  fit_interaction_one(jav_cl, sc_jav$JAVELIN_Angio$legacy_zmean,         "JAVELIN101","JAVELIN_Angio", "source",   "legacy_S2_26g",   "legacy_S2_zmean", "仅有旧实现",             FALSE, FALSE),
  fit_interaction_one(im_cl,  sc_im$JAVELIN_Angio$orig_source_zmean,     "IMmotion150","JAVELIN_Angio","external", "original_S8_26g", "source_zmean",    "原基因集、近似预处理",   TRUE,  FALSE),
  fit_interaction_one(im_cl,  sc_im$JAVELIN_Angio$orig_alt_logmean,      "IMmotion150","JAVELIN_Angio","external", "original_S8_26g", "alt_logmean",     "原基因集、近似预处理",   FALSE, FALSE),
  fit_interaction_one(im_cl,  sc_im$JAVELIN_Angio$orig_ssgsea,           "IMmotion150","JAVELIN_Angio","external", "original_S8_26g", "orig_S8_ssgsea",  "仅有旧实现",             FALSE, FALSE),
  fit_interaction_one(im_cl,  sc_im$JAVELIN_Angio$legacy_ssgsea,         "IMmotion150","JAVELIN_Angio","external", "legacy_S2_26g",   "legacy_ssgsea",   "仅有旧实现",             FALSE, FALSE),
  fit_interaction_one(im_cl,  sc_im$JAVELIN_Angio$legacy_zmean,          "IMmotion150","JAVELIN_Angio","external", "legacy_S2_26g",   "legacy_S2_zmean", "仅有旧实现",             FALSE, FALSE)
)
interactions_df$q_ext_m3 <- NA_real_
ext_idx <- which(interactions_df$is_primary_external)
interactions_df$q_ext_m3[ext_idx] <- p.adjust(interactions_df$p_wald[ext_idx], method = "BH", n = 3L)

# ==================== 8. S4A (255), S3 (153), AND S5D ERRATUM AUDIT (V06) ====================
run_full_255 <- function(ss_im, ss_jav, ss_cm) {
  trials_cfg <- list(
    list(trial="IMmotion150", cl=im_obj$clinical, ss=ss_im, endpoint="PFS", contrasts=list(c("ICI_Combo","Targeted"),c("ICI_Mono","Targeted"),c("ICI_Combo","ICI_Mono"))),
    list(trial="JAVELIN101",  cl=jav_obj$clinical, ss=ss_jav, endpoint="PFS", contrasts=list(c("ICI_Combo","Targeted"))),
    list(trial="CheckMate025",cl=cm_obj$clinical, ss=ss_cm, endpoint="OS", contrasts=list(c("ICI_Mono","Targeted")))
  )
  rows <- list()
  for (cfg in trials_cfg) {
    cl <- cfg$cl; cl$t <- cl[[paste0(tolower(cfg$endpoint), "_time")]]; cl$e <- cl[[paste0(tolower(cfg$endpoint), "_event")]]
    keep <- is.finite(cl$t) & cl$t > 0 & cl$e %in% 0:1
    if (cfg$trial == "CheckMate025") keep <- keep & cl$subcohort == "CM-025"
    d <- cl[which(keep), ]
    for (ab in cfg$contrasts) {
      sub <- d[d$arm_group %in% ab, ]; sub$arm <- as.integer(sub$arm_group == ab[1])
      for (s in rownames(cfg$ss)) {
        sub$z <- as.numeric(scale(cfg$ss[s, sub$sample_id]))
        fit <- coxph(Surv(t, e) ~ z * arm, data = sub)
        sm <- summary(fit)$coef["z:arm", ]; b <- unname(sm[1]); se <- unname(sm[3]); p <- unname(sm[5])
        rows[[length(rows)+1]] <- data.frame(trial=cfg$trial, endpoint=cfg$endpoint, numerator=ab[1], reference=ab[2],
                                             signature=s, n=nrow(sub), events=sum(sub$e), beta=b, se=se, HR=exp(b),
                                             lo=exp(b-1.96*se), hi=exp(b+1.96*se), p=p, stringsAsFactors=FALSE)
      }
    }
  }
  df <- bind_rows(rows)
  df$q_global <- p.adjust(df$p, method = "BH")
  df$q_contrast <- ave(df$p, df$trial, df$numerator, df$reference, FUN = function(x) p.adjust(x, method = "BH"))
  df
}

s4a_repro   <- run_full_255(ss_im_leg, ss_jav_leg, ss_cm_leg)
s4a_erratum <- run_full_255(ss_im_err, ss_jav_err, ss_cm_err)
fwrite(s4a_repro,   file.path(OUT_DIR, "S4A_legacy_repro_255.tsv"), sep = "\t")
fwrite(s4a_erratum, file.path(OUT_DIR, "S4A_erratum_candidate_255.tsv"), sep = "\t")
jav_s4a_cmp <- merge(s4a_repro[s4a_repro$signature == "JAVELIN_Angio", ],
                     s4a_erratum[s4a_erratum$signature == "JAVELIN_Angio", ],
                     by = c("trial","endpoint","numerator","reference","signature"),
                     suffixes = c("_legacy_S2","_erratum_S8"))
fwrite(jav_s4a_cmp, file.path(OUT_DIR, "S4A_JAVELIN_Angio_5contrasts_diff.tsv"), sep = "\t")

# Attach q_global to interactions_df
interactions_df$q_global_255_legacy <- NA_real_
interactions_df$q_global_255_erratum <- NA_real_
for (i in seq_len(nrow(interactions_df))) {
  r <- interactions_df[i, ]
  if (r$scoring_method == "legacy_ssgsea") {
    hit <- s4a_repro[s4a_repro$trial==r$trial & s4a_repro$numerator=="ICI_Combo" & s4a_repro$reference=="Targeted" & s4a_repro$signature==r$signature_id, ]
    if (nrow(hit)==1) interactions_df$q_global_255_legacy[i] <- hit$q_global
  }
  if (r$scoring_method == "orig_S8_ssgsea" || (r$scoring_method == "legacy_ssgsea" && r$signature_id != "JAVELIN_Angio")) {
    hit <- s4a_erratum[s4a_erratum$trial==r$trial & s4a_erratum$numerator=="ICI_Combo" & s4a_erratum$reference=="Targeted" & s4a_erratum$signature==r$signature_id, ]
    if (nrow(hit)==1) interactions_df$q_global_255_erratum[i] <- hit$q_global
  }
}
fwrite(interactions_df, file.path(OUT_DIR, "interactions.tsv"), sep = "\t")

# V06: Recompute S3 (153 exact-size random control tests + global BH, exact seeds from reanalyse.R)
cat("V06: Recomputing S3 (153 exact-size random control tests) for legacy vs erratum...\n")
run_s3_null <- function(sets_list) {
  trials_all <- c("IMmotion150", "JAVELIN101", "CheckMate025", "IMvigor210")
  objs <- list(IMmotion150 = im_obj, JAVELIN101 = jav_obj, IMvigor210 = imv_obj)
  nulls <- list()
  for (tr in c("IMmotion150", "JAVELIN101", "IMvigor210")) {
    obj <- objs[[tr]]; cl <- obj$clinical
    ep <- if (tr == "IMvigor210") "OS" else "PFS"
    cl$t <- cl[[paste0(tolower(ep), "_time")]]; cl$e <- cl[[paste0(tolower(ep), "_event")]]
    d <- cl[is.finite(cl$t) & cl$t > 0 & cl$e %in% 0:1, ]
    target <- if (tr == "IMvigor210") "ICI_Mono" else "ICI_Combo"
    sub <- d[d$arm_group == target, ]
    ex <- prep_ex_legacy(obj$expr[, cl$sample_id, drop = FALSE])
    x <- ex[, sub$sample_id, drop = FALSE]
    z <- t(scale(t(x))); z <- z[is.finite(z[, 1]), , drop = FALSE]
    surv <- Surv(sub$t, sub$e)
    measure <- function(sc) unname(concordancefit(surv, sc, timewt = "n", std.err = FALSE)$concordance)
    exact <- lapply(sets_list, intersect, rownames(z))
    sizes <- sort(unique(lengths(exact)))
    set.seed(210500 + match(tr, trials_all))
    control <- lapply(sizes, function(k) replicate(1000, abs(measure(colMeans(z[sample.int(nrow(z), k), , drop = FALSE])) - 0.5)))
    for (s in names(sets_list)) {
      k <- length(exact[[s]])
      cc <- measure(colMeans(z[exact[[s]], , drop = FALSE]))
      extreme <- sum(control[[match(k, sizes)]] >= abs(cc - 0.5))
      nulls[[length(nulls)+1]] <- data.frame(trial=tr, endpoint=ep, arm=target, signature=s,
                                             effective_genes=k, C=cc, p=(1+extreme)/1001, stringsAsFactors=FALSE)
    }
  }
  df <- bind_rows(nulls)
  df$q_global <- p.adjust(df$p, method = "BH")
  df$q_context <- ave(df$p, df$trial, FUN = function(x) p.adjust(x, method = "BH"))
  df
}
s3_leg <- run_s3_null(legacy_sets)
s3_err <- run_s3_null(erratum_sets)
cat(sprintf("  S3 legacy  q_global<0.05: total=%d (IM150=%d, JAV101=%d, IMv210=%d)\n",
            sum(s3_leg$q_global < 0.05),
            sum(s3_leg$q_global < 0.05 & s3_leg$trial == "IMmotion150"),
            sum(s3_leg$q_global < 0.05 & s3_leg$trial == "JAVELIN101"),
            sum(s3_leg$q_global < 0.05 & s3_leg$trial == "IMvigor210")))
cat(sprintf("  S3 erratum q_global<0.05: total=%d (IM150=%d, JAV101=%d, IMv210=%d)\n",
            sum(s3_err$q_global < 0.05),
            sum(s3_err$q_global < 0.05 & s3_err$trial == "IMmotion150"),
            sum(s3_err$q_global < 0.05 & s3_err$trial == "JAVELIN101"),
            sum(s3_err$q_global < 0.05 & s3_err$trial == "IMvigor210")))
s3_cmp <- merge(s3_leg, s3_err, by = c("trial","endpoint","arm","signature"), suffixes = c("_leg","_err"))
s3_changed_other <- sum((s3_cmp$q_global_leg < 0.05) != (s3_cmp$q_global_err < 0.05) & s3_cmp$signature != "JAVELIN_Angio")
cat(sprintf("  S3 non-JAVELIN_Angio pass/fail changes: %d; JAVELIN_Angio S3 p/q changes:\n", s3_changed_other))
print(s3_cmp[s3_cmp$signature == "JAVELIN_Angio", c("trial","C_leg","p_leg","q_global_leg","C_err","p_err","q_global_err")])

# V06: Recompute S5D (4-method cross-signature Spearman rank correlations for PFS & OS)
cat("V06: Recomputing S5D (4-method rank correlations: ssGSEA, zscore, singscore, GSVA) for legacy vs erratum...\n")
score_all4 <- function(ex, sets_list) {
  ex_p <- prep_ex_legacy(ex)
  usable <- lapply(sets_list, intersect, rownames(ex_p)); usable <- usable[lengths(usable) >= 2]
  sc_ss <- gsva(ssgseaParam(ex_p, usable, minSize = 2, normalize = TRUE), BPPARAM = SerialParam(), verbose = FALSE)
  sc_gv <- gsva(gsvaParam(ex_p, usable, minSize = 2), BPPARAM = SerialParam(), verbose = FALSE)
  # zscore
  rm <- rowMeans(ex_p, na.rm = TRUE); rsd <- apply(ex_p, 1, sd, na.rm = TRUE); rsd[rsd == 0] <- NA_real_
  zmat <- (ex_p - rm) / rsd
  sc_z <- do.call(rbind, lapply(names(usable), function(nm) colMeans(zmat[usable[[nm]], , drop = FALSE], na.rm = TRUE)))
  rownames(sc_z) <- names(usable)
  # singscore
  rk <- rankGenes(ex_p)
  sc_sg <- do.call(rbind, lapply(names(usable), function(nm) simpleScore(rk, upSet = usable[[nm]])$TotalScore))
  rownames(sc_sg) <- names(usable); colnames(sc_sg) <- colnames(ex_p)
  list(ssgsea = sc_ss, zscore = sc_z, singscore = sc_sg, gsva = sc_gv)
}

calc_s5d <- function(sets_list) {
  m_im  <- score_all4(im_obj$expr[, im_cl$sample_id], sets_list)
  m_jav <- score_all4(s13_mat[, jav_cl$sample_id], sets_list)
  m_imv <- score_all4(imv_obj$expr[, imv_obj$clinical$sample_id], sets_list)
  meths <- c("ssgsea", "zscore", "singscore", "gsva")
  get_dev <- function(sc_mat, cl, arm, ep) {
    idx <- which(cl$arm_group == arm & is.finite(cl[[paste0(ep,"_time")]]) & cl[[paste0(ep,"_time")]] > 0 & cl[[paste0(ep,"_event")]] %in% 0:1)
    surv <- Surv(cl[[paste0(ep,"_time")]][idx], cl[[paste0(ep,"_event")]][idx])
    sapply(names(sets_list), function(s) abs(unname(concordancefit(surv, sc_mat[s, cl$sample_id[idx]], timewt = "n", std.err = FALSE)$concordance) - 0.5))
  }
  pfs_mat <- sapply(meths, function(m) 0.5 * (get_dev(m_im[[m]], im_cl, "ICI_Combo", "pfs") + get_dev(m_jav[[m]], jav_cl, "ICI_Combo", "pfs")))
  os_mat  <- sapply(meths, function(m) get_dev(m_imv[[m]], imv_obj$clinical, "ICI_Mono", "os"))
  list(pfs = cor(pfs_mat, method = "spearman"), os = cor(os_mat, method = "spearman"))
}
s5d_leg <- calc_s5d(legacy_sets)
s5d_err <- calc_s5d(erratum_sets)
cat(sprintf("  S5D ssGSEA vs singscore: PFS legacy=%.6f -> erratum=%.6f; OS legacy=%.6f -> erratum=%.6f\n",
            s5d_leg$pfs["ssgsea","singscore"], s5d_err$pfs["ssgsea","singscore"],
            s5d_leg$os["ssgsea","singscore"],  s5d_err$os["ssgsea","singscore"]))

erratum_audit_df <- bind_rows(
  data.frame(table_name="S3", metric="global_BH_lt_0.05_total", legacy_val=sum(s3_leg$q_global<0.05), erratum_val=sum(s3_err$q_global<0.05),
             note=sprintf("IM150 %d->%d; JAV101 %d->%d; IMv210 %d->%d; non-JAVELIN_Angio pass/fail flips=%d",
                          sum(s3_leg$q_global<0.05 & s3_leg$trial=="IMmotion150"), sum(s3_err$q_global<0.05 & s3_err$trial=="IMmotion150"),
                          sum(s3_leg$q_global<0.05 & s3_leg$trial=="JAVELIN101"),  sum(s3_err$q_global<0.05 & s3_err$trial=="JAVELIN101"),
                          sum(s3_leg$q_global<0.05 & s3_leg$trial=="IMvigor210"),  sum(s3_err$q_global<0.05 & s3_err$trial=="IMvigor210"),
                          s3_changed_other), stringsAsFactors=FALSE),
  data.frame(table_name="S5D", metric="PFS_ssgsea_vs_singscore_rho", legacy_val=s5d_leg$pfs["ssgsea","singscore"], erratum_val=s5d_err$pfs["ssgsea","singscore"],
             note=sprintf("max_abs_diff across all 6 PFS pairs=%.6f", max(abs(s5d_leg$pfs - s5d_err$pfs))), stringsAsFactors=FALSE),
  data.frame(table_name="S5D", metric="OS_ssgsea_vs_singscore_rho", legacy_val=s5d_leg$os["ssgsea","singscore"], erratum_val=s5d_err$os["ssgsea","singscore"],
             note=sprintf("max_abs_diff across all 6 OS pairs=%.6f", max(abs(s5d_leg$os - s5d_err$os))), stringsAsFactors=FALSE)
)
fwrite(erratum_audit_df, file.path(OUT_DIR, "erratum_S3_S5D_audit.tsv"), sep = "\t")

# Local patient-level derived plotting file (NOT for public supplementary release)
set.seed(20261207)
perm_jav <- sample.int(nrow(jav_cl))
panel_c_jav <- data.frame(
  trial = "JAVELIN101", arm_group = jav_cl$arm_group[perm_jav],
  z_orig_S8_S16 = as.numeric(scale(sc_jav$JAVELIN_Angio$orig_source_zmean_S16))[perm_jav],
  z_legacy_S2_ssgsea = as.numeric(scale(sc_jav$JAVELIN_Angio$legacy_ssgsea))[perm_jav],
  z_orig_S8_ssgsea = as.numeric(scale(sc_jav$JAVELIN_Angio$orig_ssgsea))[perm_jav],
  z_legacy_S2_zmean = as.numeric(scale(sc_jav$JAVELIN_Angio$legacy_zmean))[perm_jav],
  stringsAsFactors = FALSE
)
fwrite(panel_c_jav, file.path(OUT_DIR, "panel_c_jav_angio_anon_z.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))

cat(sprintf("\n=== v2 Completed successfully in %.1f sec ===\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
