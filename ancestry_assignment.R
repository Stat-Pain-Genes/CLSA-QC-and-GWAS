#!/usr/bin/env Rscript
# ============================================================
#  CLSA — Ancestry Assignment Script
#  Can be run standalone OR called by clsa_ancestry_pipeline.sh
#
#  USAGE (standalone):
#    Rscript ancestry_assignment.R \
#      <linking_key.csv> \
#      <clsa_pheno.csv>  \
#      <pca.eigenvec>    \
#      <output_dir>
#
#  USAGE (interactive — edit paths below):
#    Rscript ancestry_assignment.R
#
#  OUTPUT FILES (in output_dir):
#    caucasians.txt      — Caucasian sample IDs (header: ADM_GWAS3_COM | entity_id)
#    ancestry_summary.csv— classification counts
#    pca_ancestry.pdf    — PC1 vs PC2 plot with ethnicity overlay
# ============================================================

# ── 0.  Configuration ─────────────────────────────────────────────────────────
# When run standalone (no command-line args), these defaults are used.
DEFAULTS <- list(
    linkkey  = "/mnt/nfs/backup/data/clsa/raw/190213_McGill_LDiatchenko_DEC2020/190213_McGill_LDiatchenko_Baseline_DRU_DEC2020/190213_McGill_LDiatchenko_GWAS3_LinkingKey.csv",
    pheno    = "/mnt/nfs/backup/data/clsa/raw/190213_McGill_LDiatchenko_JULY2020/190213_McGill_LDiatchenko_FUP1_DRU_JULY2020/190213_McGill_LDiatchenko_CoP3_FUP1_DRU.csv",
    eigenvec = "pca.eigenvec",
    outdir   = "."
)

# PC1 ancestry threshold (empirically set via visual inspection of PCA plot)
# Individuals with PC1 < this value are considered genetically European
PC1_THRESHOLD <- 0.01191880

# ── 1.  Parse arguments ───────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)

if (length(args) >= 4) {
    linkkey_path  <- args[1]
    pheno_path    <- args[2]
    eigenvec_path <- args[3]
    outdir        <- args[4]
} else {
    cat("[INFO] No arguments provided — using default paths.\n")
    linkkey_path  <- DEFAULTS$linkkey
    pheno_path    <- DEFAULTS$pheno
    eigenvec_path <- DEFAULTS$eigenvec
    outdir        <- DEFAULTS$outdir
}

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ── 2.  Load data ─────────────────────────────────────────────────────────────
cat("=== Loading data ===\n")

cat(sprintf("  PCA eigenvectors : %s\n", eigenvec_path))
eigenvec <- read.table(eigenvec_path, header = FALSE, stringsAsFactors = FALSE)
# Columns: V1=FID, V2=IID, V3=PC1, V4=PC2, ..., V22=PC20
colnames(eigenvec) <- c("FID", "IID", paste0("PC", 1:20))
cat(sprintf("  Loaded: %d individuals × 20 PCs\n", nrow(eigenvec)))

cat(sprintf("  GWAS3 linking key: %s\n", linkkey_path))
links <- read.csv(linkkey_path, stringsAsFactors = FALSE)
cat(sprintf("  Loaded: %d rows, columns: %s\n",
            nrow(links), paste(colnames(links), collapse=", ")))

cat(sprintf("  CLSA pheno file  : %s\n", pheno_path))
clsa <- read.csv(pheno_path, stringsAsFactors = FALSE)
cat(sprintf("  Loaded: %d rows × %d columns\n", nrow(clsa), ncol(clsa)))

# ── 3.  Locate and validate ethnicity column ──────────────────────────────────
eth_col_name <- "DXA_ETHNICITY_COF1"
eth_col <- which(colnames(clsa) == eth_col_name)

if (length(eth_col) == 0) {
    stop(sprintf("[ERROR] Column '%s' not found in pheno file.\n  Available: %s",
                 eth_col_name, paste(colnames(clsa), collapse=", ")))
}

cat("\n=== Self-reported ethnicity distribution (DXA_ETHNICITY_COF1) ===\n")
eth_table <- table(clsa[, eth_col])
print(eth_table)

# Reference codes:
#   1  = White
#   2  = Asian  (no Asians observed in CLSA)
#   3  = Black
#   4  = Other
#  -88880 = Did not complete a DCS visit
#  -88888 = Missing
#  -99999 = Skip pattern
#  -99991 = Not part of accommodation strategy

# ── 4.  Merge: linking key + ethnicity + PCA ──────────────────────────────────
cat("\n=== Merging datasets ===\n")

# Step 1: link CLSA entity_id → ADM_GWAS3_COM via linking key
merged1 <- merge(links,
                 clsa[, c(1, eth_col)],
                 by.x = 1, by.y = 1)
cat(sprintf("  After linking key merge: %d rows\n", nrow(merged1)))

# Step 2: attach PCA scores
J <- merge(merged1,
           eigenvec,
           by.x = 2, by.y = "IID")
cat(sprintf("  After PCA merge        : %d rows\n", nrow(J)))

if (nrow(J) == 0) {
    stop("[ERROR] Merge produced 0 rows. Check that sample IDs match across files.")
}

# Confirm PC1 column name after merge
pc1_col <- "PC1"
pc2_col <- "PC2"
eth_colname <- eth_col_name   # preserved from merge

# ── 5.  PCA plot ──────────────────────────────────────────────────────────────
cat("\n=== Generating PCA plot ===\n")
plot_path <- file.path(outdir, "pca_ancestry.pdf")
pdf(plot_path, width = 9, height = 8)

pc1 <- J[, pc1_col]
pc2 <- J[, pc2_col]
eth <- J[, eth_colname]

# All individuals — grey background
plot(pc1, pc2,
     col  = "grey85",
     pch  = 20,
     cex  = 0.35,
     xlab = "PC1",
     ylab = "PC2",
     main = "CLSA — PC1 vs PC2\nColoured by self-reported ethnicity",
     cex.main = 0.95)

# Overlay self-reported groups
groups <- list(
    list(code = 1, col = "deeppink",   label = "White (n=1)"),
    list(code = 3, col = "black",      label = "Black (n=3)"),
    list(code = 4, col = "dodgerblue", label = "Other (n=4)"),
    list(code = 2, col = "goldenrod",  label = "Asian  (n=2)")
)
for (g in groups) {
    w <- which(eth == g$code)
    if (length(w) > 0) {
        points(pc1[w], pc2[w], col = g$col, pch = 20, cex = 0.55)
        g$label <- sub("n=\\d+", sprintf("n=%d", length(w)), g$label)
    }
}

# Threshold line
abline(v = PC1_THRESHOLD, col = "red", lwd = 1.8, lty = 2)
text(x   = PC1_THRESHOLD + diff(range(pc1)) * 0.01,
     y   = max(pc2) * 0.93,
     labels = sprintf("PC1 threshold = %.5f", PC1_THRESHOLD),
     col = "red", cex = 0.7, adj = 0)

legend("topright", bty = "n",
       legend = c("White (1)", "Black (3)", "Other (4)", "Asian (2)", "Unlabelled"),
       col    = c("deeppink", "black", "dodgerblue", "goldenrod", "grey85"),
       pch    = 20, cex  = 0.82)

dev.off()
cat(sprintf("  PCA plot saved: %s\n", plot_path))

# ── 6.  Apply ancestry classification criteria ────────────────────────────────
cat("\n=== Applying ancestry threshold ===\n")
cat(sprintf("  PC1 threshold : PC1 < %.5f\n", PC1_THRESHOLD))
cat("  Self-report   : DXA_ETHNICITY_COF1 == 1 (White)\n")

w_pc1 <- pc1 < PC1_THRESHOLD        # genetic criterion
w_eth <- eth == 1                    # self-report criterion
w_cauc <- w_pc1 & w_eth             # BOTH required

cat(sprintf("\n  Genetically European (PC1 only)  : %d\n", sum(w_pc1)))
cat(sprintf("  Self-reported White only          : %d\n", sum(w_eth)))
cat(sprintf("  Caucasian (BOTH criteria)         : %d\n", sum(w_cauc)))
cat(sprintf("  Non-Caucasian                     : %d\n", sum(!w_cauc)))

# ── 7.  Export Caucasian IDs ──────────────────────────────────────────────────
cat("\n=== Exporting Caucasian sample IDs ===\n")

# Determine the column names for ADM_GWAS3_COM and entity_id
# (column positions depend on linking key structure — adapt if needed)
gwas_col   <- colnames(links)[1]   # typically ADM_GWAS3_COM
entity_col <- colnames(links)[2]   # typically entity_id

output_table <- J[w_cauc, c(gwas_col, entity_col)]
colnames(output_table) <- c("ADM_GWAS3_COM", "entity_id")

cauc_path <- file.path(outdir, "caucasians.txt")
write.table(output_table,
            file      = cauc_path,
            sep       = "\t",
            col.names = TRUE,
            row.names = FALSE,
            quote     = FALSE)

cat(sprintf("  Saved: %s  (%d Caucasian individuals)\n",
            cauc_path, nrow(output_table)))

# ── 8.  Save classification summary ──────────────────────────────────────────
summary_df <- data.frame(
    Criterion = c(
        "Total individuals (after merge)",
        "Genetically European (PC1 < threshold only)",
        "Self-reported White only (code 1)",
        "Caucasian: BOTH criteria satisfied",
        "Excluded: non-Caucasian"
    ),
    N = c(
        nrow(J),
        sum(w_pc1),
        sum(w_eth),
        sum(w_cauc),
        nrow(J) - sum(w_cauc)
    )
)

summary_path <- file.path(outdir, "ancestry_summary.csv")
write.csv(summary_df,
          file      = summary_path,
          row.names = FALSE,
          quote     = FALSE)

cat(sprintf("  Summary saved : %s\n", summary_path))

# ── 9.  Print final summary ───────────────────────────────────────────────────
cat("\n")
cat("=================================================================\n")
cat(" ANCESTRY ASSIGNMENT COMPLETE\n")
cat("=================================================================\n")
print(summary_df, row.names = FALSE)
cat("-----------------------------------------------------------------\n")
cat(sprintf(" PC1 threshold applied : %.5f\n", PC1_THRESHOLD))
cat(sprintf(" Output directory      : %s\n",   outdir))
cat("=================================================================\n")
