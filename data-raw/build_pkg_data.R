#!/usr/bin/env Rscript
# Build bundled package datasets: uro_signatures.rda, uro_signature_catalog.rda, uro_mini_cohort.rda
pkg_dir <- path.expand("~/UroICIbench/UroICIbench")
dir.create(file.path(pkg_dir, "data"), showWarnings = FALSE, recursive = TRUE)

sb <- readRDS(path.expand("~/UroICIbench/data/signatures/signature_bundle.rds"))
uro_signatures <- sb$genesets
uro_signature_catalog <- sb$catalog

# Build a lightweight synthetic 3-arm mini cohort (N=90) covering all 51 signatures
set.seed(20261205)
all_g <- unique(unlist(uro_signatures))
# Keep compact ~450 gene universe that includes every gene of compact signatures + sample of large sets
core_g <- unique(unlist(lapply(uro_signatures, function(g) head(g, 15))))
genes <- sort(unique(c(core_g, paste0("BG_GENE_", sprintf("%03d", 1:60)))))

n_per_arm <- 30L
n_tot <- n_per_arm * 3L
sample_ids <- sprintf("DEMO_%03d", seq_len(n_tot))
arms <- rep(c("ICI_Mono", "ICI_Combo", "Targeted"), each = n_per_arm)

# Latent biological axes
teff_z  <- rnorm(n_tot)
angio_z <- rnorm(n_tot)
myel_z  <- rnorm(n_tot)

expr <- matrix(rnorm(length(genes) * n_tot, mean = 6, sd = 1.2),
               nrow = length(genes), ncol = n_tot,
               dimnames = list(genes, sample_ids))

inject_axis <- function(glist, z_vec, strength = 1.4) {
  g <- intersect(glist, rownames(expr))
  for (gn in g) expr[gn, ] <<- expr[gn, ] + strength * z_vec
}
inject_axis(uro_signatures$IMmotion_Teff, teff_z, 1.5)
inject_axis(uro_signatures$Ayers_GEP18, teff_z, 1.2)
inject_axis(uro_signatures$IMmotion_Angio, angio_z, 1.6)
inject_axis(uro_signatures$VEGF_Core_13, angio_z, 1.3)
inject_axis(uro_signatures$IMmotion_Myeloid, myel_z, 1.5)

# Simulate arm-specific survival & response with realistic direction reversal
lin_pred <- ifelse(
  arms == "ICI_Mono",  -0.7 * teff_z + 0.6 * myel_z + 0.4 * angio_z,
  ifelse(arms == "ICI_Combo", -0.9 * teff_z - 0.3 * angio_z - 0.2 * myel_z,
         -0.9 * angio_z + 0.2 * teff_z)
)
pfs_time <- round(rexp(n_tot, rate = 0.08 * exp(lin_pred)), 2) + 0.2
pfs_event <- as.integer(pfs_time < quantile(pfs_time, 0.78))
resp_prob <- 1 / (1 + exp(lin_pred))
responder <- as.integer(runif(n_tot) < resp_prob)

clinical <- data.frame(
  sample_id = sample_ids,
  patient_id = sample_ids,
  cohort_id = "mini_demo",
  cancer = "ccRCC",
  arm_group = arms,
  pfs_time = pfs_time,
  pfs_event = pfs_event,
  responder = responder,
  stringsAsFactors = FALSE
)
rownames(clinical) <- sample_ids

uro_mini_cohort <- list(
  cohort_id = "mini_demo",
  cancer = "ccRCC",
  expr = round(expr, 3),
  expr_scale = "synthetic_log2",
  clinical = clinical,
  qc = list(n_samples = n_tot, n_genes = nrow(expr))
)

save(uro_signatures, file = file.path(pkg_dir, "data", "uro_signatures.rda"), compress = "xz")
save(uro_signature_catalog, file = file.path(pkg_dir, "data", "uro_signature_catalog.rda"), compress = "xz")
save(uro_mini_cohort, file = file.path(pkg_dir, "data", "uro_mini_cohort.rda"), compress = "xz")
cat("Saved bundled .rda files cleanly.\n")
