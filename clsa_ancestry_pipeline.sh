#!/usr/bin/env bash
# =============================================================================
#  CLSA — European Ancestry Identification Pipeline
#  Tool: PLINK v1.9
# =============================================================================
#  USAGE:
#    bash clsa_ancestry_pipeline.sh [OPTIONS]
#
#  OPTIONS:
#    -b  PATH   Path to PLINK bfile prefix (without .bed/.bim/.fam)
#               Default: /mnt/nfs/backup/data/clsa/raw/190213_McGill_LDiatchenko_DEC2020/
#                        Genomics3_clsa/Genomics3_clsa/clsa_gen_v3
#    -p  PATH   Path to PLINK v1.9 binary
#               Default: /home/mparis15/PLINK/plink1.9
#    -k  PATH   Path to GWAS3 linking key CSV
#               Default: /mnt/nfs/backup/data/clsa/raw/190213_McGill_LDiatchenko_DEC2020/
#                        190213_McGill_LDiatchenko_Baseline_DRU_DEC2020/
#                        190213_McGill_LDiatchenko_GWAS3_LinkingKey.csv
#    -c  PATH   Path to CLSA phenotype / follow-up CSV (contains DXA_ETHNICITY_COF1)
#               Default: /mnt/nfs/backup/data/clsa/raw/190213_McGill_LDiatchenko_JULY2020/
#                        190213_McGill_LDiatchenko_FUP1_DRU_JULY2020/
#                        190213_McGill_LDiatchenko_CoP3_FUP1_DRU.csv
#    -i  PATH   Path to run-IBD-QC.pl script
#               Default: /home/mparis15/Roel/ZZZ_CPSP/run-IBD-QC.pl
#    -o  DIR    Output directory
#               Default: /scratch/mparis15/ZZZ_CLSA
#    -t  INT    Number of CPU threads (default: all available)
#    -h         Show this help message
#
#  OUTPUT FILES (in output directory):
#    exclude_ibd.txt      — related individuals to remove
#    caucasians.txt       — Caucasian sample IDs (ADM_GWAS3_COM | entity_id)
#    include_cauc.txt     — PLINK-format inclusion list (FID IID)
#    pca.eigenvec         — PC scores (25,425 ind × 20 PCs)
#    pca.eigenval         — eigenvalues
#    cleaned.bed/bim/fam  — final dataset (131,011 SNPs × 19,923 Caucasians)
#    ancestry_assignment.R— R script used for ancestry assignment (auto-generated)
#    pipeline.log         — full run log
#
#  DEPENDENCIES:
#    - PLINK v1.9
#    - Perl  (run-IBD-QC.pl)
#    - R     (with no extra packages; base only)
#
#  RUNTIME (approx., 32 cores):
#    Step 1 : ~5 min
#    Step 2 : ~20 min  (IBD genome-wide, very memory-intensive)
#    Step 3 : ~100 min (PCA)
#    Steps 4-6: ~10 min
#    Total  : ~2.5 hours
# =============================================================================

set -euo pipefail

# ─────────────────────────────────────────────────────────────────────────────
# 0.  Defaults & argument parsing
# ─────────────────────────────────────────────────────────────────────────────
BFILE="/mnt/nfs/backup/data/clsa/raw/190213_McGill_LDiatchenko_DEC2020/Genomics3_clsa/Genomics3_clsa/clsa_gen_v3"
PLINK="/home/mparis15/PLINK/plink1.9"
LINKKEY="/mnt/nfs/backup/data/clsa/raw/190213_McGill_LDiatchenko_DEC2020/190213_McGill_LDiatchenko_Baseline_DRU_DEC2020/190213_McGill_LDiatchenko_GWAS3_LinkingKey.csv"
PHENOCSV="/mnt/nfs/backup/data/clsa/raw/190213_McGill_LDiatchenko_JULY2020/190213_McGill_LDiatchenko_FUP1_DRU_JULY2020/190213_McGill_LDiatchenko_CoP3_FUP1_DRU.csv"
IBD_SCRIPT="/home/mparis15/Roel/ZZZ_CPSP/run-IBD-QC.pl"
OUTDIR="/scratch/mparis15/ZZZ_CLSA"
THREADS=$(nproc --all)

usage() {
    sed -n '4,30p' "$0" | sed 's/^#  //'
    exit 0
}

while getopts "b:p:k:c:i:o:t:h" opt; do
    case $opt in
        b) BFILE="$OPTARG"      ;;
        p) PLINK="$OPTARG"      ;;
        k) LINKKEY="$OPTARG"    ;;
        c) PHENOCSV="$OPTARG"   ;;
        i) IBD_SCRIPT="$OPTARG" ;;
        o) OUTDIR="$OPTARG"     ;;
        t) THREADS="$OPTARG"    ;;
        h) usage                ;;
        *) echo "Unknown option -$OPTARG"; usage ;;
    esac
done

# ─────────────────────────────────────────────────────────────────────────────
# 1.  Setup: logging, directories, validation
# ─────────────────────────────────────────────────────────────────────────────
mkdir -p "${OUTDIR}"
LOG="${OUTDIR}/pipeline.log"
exec > >(tee -a "${LOG}") 2>&1

echo "============================================================"
echo " CLSA Ancestry Identification Pipeline"
echo " Start: $(date)"
echo " Output: ${OUTDIR}"
echo " Threads: ${THREADS}"
echo "============================================================"

# Validate required files
for f in "${BFILE}.bed" "${BFILE}.bim" "${BFILE}.fam" \
          "${LINKKEY}" "${PHENOCSV}" "${IBD_SCRIPT}"; do
    if [[ ! -f "$f" ]]; then
        echo "[ERROR] Required file not found: $f"
        exit 1
    fi
done
if [[ ! -x "${PLINK}" ]]; then
    echo "[ERROR] PLINK binary not found or not executable: ${PLINK}"
    exit 1
fi

cd "${OUTDIR}"
echo "[OK] All inputs validated."

# ─────────────────────────────────────────────────────────────────────────────
# 2.  STEP 1 — SNP QC & LD Pruning (full cohort)
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 1 — SNP QC & LD Pruning (full cohort)"
echo " $(date)"
echo "------------------------------------------------------------"

${PLINK} \
    --threads  ${THREADS}  \
    --bfile    "${BFILE}"  \
    --maf      0.05        \
    --geno     0.05        \
    --hwe      1e-6        \
    --indep-pairwise 50 5 0.2 \
    --out      tmp

echo "[STEP 1] Pruning results:"
echo "  SNPs retained (prune.in) : $(wc -l < tmp.prune.in)"
echo "  SNPs removed  (prune.out): $(wc -l < tmp.prune.out)"

# Extract tag SNPs only
${PLINK} \
    --threads ${THREADS} \
    --bfile   "${BFILE}" \
    --extract tmp.prune.in \
    --make-bed \
    --out      tmp

echo "[STEP 1] Done."

# ─────────────────────────────────────────────────────────────────────────────
# 3.  STEP 2 — IBD Estimation
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 2 — IBD Estimation"
echo " $(date)"
echo "------------------------------------------------------------"
echo "[STEP 2] NOTE: genome-wide IBD is memory-intensive (~354M pairs)."
echo "         Ensure at least 64 GB RAM is available."

${PLINK} \
    --threads ${THREADS} \
    --bfile   tmp        \
    --genome             \
    --out     tmp

echo "[STEP 2] IBD pairs calculated: $(( $(wc -l < tmp.genome) - 1 ))"

# ─────────────────────────────────────────────────────────────────────────────
# 4.  STEP 3 — Sample missingness & relatedness removal
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 3 — Sample Missingness & Relatedness Filtering"
echo " $(date)"
echo "------------------------------------------------------------"

# Get per-sample missingness (used internally by run-IBD-QC.pl)
${PLINK} \
    --threads ${THREADS} \
    --bfile   tmp        \
    --missing            \
    --out     tmp

# Run IBD QC: flags one individual from each related pair (pi_hat > 0.185),
# preferring to remove the sample with higher missingness rate
perl "${IBD_SCRIPT}" tmp
mv fail-IBD-QC.txt exclude_ibd.txt
rm  tmp.genome

echo "[STEP 3] Individuals excluded for relatedness: $(wc -l < exclude_ibd.txt)"

# ─────────────────────────────────────────────────────────────────────────────
# 5.  STEP 4 — Rebuild unrelated cohort + repeat QC
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 4 — Rebuild Unrelated Cohort & Repeat QC"
echo " $(date)"
echo "------------------------------------------------------------"

# Restart from original bfile; remove related individuals
${PLINK} \
    --threads ${THREADS}       \
    --bfile   "${BFILE}"       \
    --remove  exclude_ibd.txt  \
    --make-bed                 \
    --out     tmp

# Re-run QC and LD pruning on unrelated samples
${PLINK} \
    --threads ${THREADS} \
    --bfile   tmp        \
    --maf     0.05       \
    --geno    0.05       \
    --hwe     1e-6       \
    --indep-pairwise 50 5 0.2 \
    --out     tmp

echo "[STEP 4] SNPs retained after re-pruning: $(wc -l < tmp.prune.in)"

${PLINK} \
    --threads ${THREADS}   \
    --bfile   tmp          \
    --extract tmp.prune.in \
    --make-bed             \
    --out     tmp

echo "[STEP 4] Done."

# ─────────────────────────────────────────────────────────────────────────────
# 6.  STEP 5 — Principal Component Analysis (PCA)
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 5 — Principal Component Analysis (PCA)"
echo " $(date)  — expected runtime ~100 min"
echo "------------------------------------------------------------"

${PLINK} \
    --threads ${THREADS} \
    --bfile   tmp        \
    --pca                \
    --out     pca

N_IND=$(awk 'NR>1{c++}END{print c}' pca.eigenvec)
echo "[STEP 5] PCA complete: ${N_IND} individuals × 20 PCs"

# ─────────────────────────────────────────────────────────────────────────────
# 7.  STEP 6 — Ancestry assignment in R
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 6 — Ancestry Assignment (R)"
echo " $(date)"
echo "------------------------------------------------------------"

# Write the R script to disk so it is version-controlled alongside this pipeline
cat > "${OUTDIR}/ancestry_assignment.R" << 'RSCRIPT'
# ============================================================
#  CLSA — Ancestry Assignment
#  Input : pca.eigenvec, GWAS3 linking key, CLSA pheno CSV
#  Output: caucasians.txt  (ADM_GWAS3_COM | entity_id)
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
# args[1] = path to GWAS3 linking key CSV
# args[2] = path to CLSA pheno CSV (contains DXA_ETHNICITY_COF1)
# args[3] = path to pca.eigenvec
# args[4] = output directory

linkkey_path  <- args[1]
pheno_path    <- args[2]
eigenvec_path <- args[3]
outdir        <- args[4]

# ── Load data ────────────────────────────────────────────────
cat("Loading PCA eigenvectors...\n")
eigenvec <- read.table(eigenvec_path, header = FALSE)
# Columns: V1=FID, V2=IID, V3..V22=PC1..PC20

cat("Loading GWAS3 linking key...\n")
links <- read.table(linkkey_path,
                    header = TRUE, sep = ",", stringsAsFactors = FALSE)

cat("Loading CLSA phenotype file...\n")
clsa <- read.table(pheno_path,
                   header = TRUE, sep = ",", stringsAsFactors = FALSE)

# Locate the ethnicity column
eth_col <- which(colnames(clsa) == "DXA_ETHNICITY_COF1")
if (length(eth_col) == 0) {
    stop("Column DXA_ETHNICITY_COF1 not found in phenotype file.")
}

cat("Ethnicity distribution (self-reported):\n")
print(table(clsa[, eth_col]))

# DXA_ETHNICITY_COF1 codes:
#   1  = White
#   2  = Asian  (absent in CLSA)
#   3  = Black
#   4  = Other
#  -88880/-88888/-99999/-99991 = missing / not applicable

# ── Merge linking key + ethnicity + PCA ──────────────────────
cat("Merging datasets...\n")
J <- merge(
        merge(links, clsa[, c(1, eth_col)], by.x = 1, by.y = 1),
        eigenvec, by.x = 2, by.y = 1)

cat(sprintf("Merged dataset: %d individuals\n", nrow(J)))

# Column indices after merge:
#   1  = entity_id (from links)
#   2  = ADM_GWAS3_COM (from links)
#   3  = DXA_ETHNICITY_COF1
#   4  = FID (eigenvec V1 — same as IID in CLSA)
#   5  = PC1  (eigenvec V3)
#   6  = PC2  (eigenvec V4)
#  ...
pc1_col <- 5   # adjust if merge column order differs

# ── Visualisation ─────────────────────────────────────────────
cat("Generating PCA plot...\n")
pdf(file.path(outdir, "pca_ancestry.pdf"), width = 8, height = 7)

eth  <- J[, "DXA_ETHNICITY_COF1"]
pc1  <- J[, pc1_col]
pc2  <- J[, pc1_col + 1]

# Plot all individuals in grey
plot(pc1, pc2,
     col  = "grey80", pch = 20, cex = 0.4,
     xlab = "PC1", ylab = "PC2",
     main = "CLSA — PC1 vs PC2 coloured by self-reported ethnicity")

# Overlay each self-reported group
col_map <- c("1" = "deeppink", "3" = "black", "4" = "dodgerblue", "2" = "goldenrod")
lbl_map <- c("1" = "White", "3" = "Black", "4" = "Other", "2" = "Asian")
for (code in names(col_map)) {
    w <- which(eth == as.integer(code))
    if (length(w) > 0)
        points(pc1[w], pc2[w], col = col_map[code], pch = 20, cex = 0.5)
}

# PC1 ancestry threshold
PC1_THRESHOLD <- 0.01191880
abline(v = PC1_THRESHOLD, col = "red", lwd = 1.5, lty = 2)
text(PC1_THRESHOLD + 0.0005, max(pc2) * 0.95,
     sprintf("PC1 = %.5f", PC1_THRESHOLD),
     col = "red", cex = 0.75, adj = 0)

legend("topright", bty = "n",
       legend = c("White (1)", "Black (3)", "Other (4)", "Asian (2)", "No label"),
       col    = c("deeppink","black","dodgerblue","goldenrod","grey80"),
       pch    = 20, cex = 0.8)
dev.off()

# ── Define ancestry threshold ─────────────────────────────────
# Threshold derived from visual inspection:
#   PC1 < 0.01192  =>  genetically European
# Combined criterion:
#   (1) self-identifies as White  (DXA_ETHNICITY_COF1 == 1)
#   (2) PC1 below threshold
# ─────────────────────────────────────────────────────────────
PC1_THRESHOLD <- 0.01191880

w_pc1  <- pc1 < PC1_THRESHOLD
w_eth  <- eth == 1   # White

cat(sprintf("\nCutoff: PC1 < %.5f\n", PC1_THRESHOLD))
cat(sprintf("  Genetically European (PC1 only): %d\n",   sum(w_pc1)))
cat(sprintf("  Self-report White only:           %d\n",   sum(w_eth)))
cat(sprintf("  BOTH criteria (Caucasian):        %d\n",   sum(w_pc1 & w_eth)))

# ── Export Caucasian IDs ──────────────────────────────────────
cat("Exporting Caucasian IDs...\n")

# Build output table: ADM_GWAS3_COM | entity_id
JJ <- J[, c("ADM_GWAS3_COM", "entity_id")]

write.table(
    JJ[which(w_pc1 & w_eth), ],
    file      = file.path(outdir, "caucasians.txt"),
    sep       = "\t",
    col.names = TRUE,
    row.names = FALSE,
    quote     = FALSE)

cat(sprintf("Caucasians written to caucasians.txt: %d individuals\n",
            sum(w_pc1 & w_eth)))

# ── Save classification summary ───────────────────────────────
summary_df <- data.frame(
    Criterion = c("Total merged", "Genetically European (PC1 only)",
                  "Self-reported White only", "Caucasian (both criteria)",
                  "Excluded (non-Caucasian)"),
    N = c(nrow(J), sum(w_pc1), sum(w_eth),
          sum(w_pc1 & w_eth), nrow(J) - sum(w_pc1 & w_eth))
)
write.csv(summary_df,
          file      = file.path(outdir, "ancestry_summary.csv"),
          row.names = FALSE, quote = FALSE)

cat("\n--- Ancestry Assignment Summary ---\n")
print(summary_df)
cat("-----------------------------------\n")

cat("STEP 6 complete.\n")
RSCRIPT

# Run the R script
Rscript "${OUTDIR}/ancestry_assignment.R" \
    "${LINKKEY}"  \
    "${PHENOCSV}" \
    "${OUTDIR}/pca.eigenvec" \
    "${OUTDIR}"

echo "[STEP 6] caucasians.txt generated:"
echo "  $(wc -l < ${OUTDIR}/caucasians.txt) lines (including header)"

# ─────────────────────────────────────────────────────────────────────────────
# 8.  STEP 7 — Build PLINK inclusion list from Caucasian IDs
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 7 — Build PLINK inclusion list"
echo " $(date)"
echo "------------------------------------------------------------"

# FID == IID in this dataset (confirmed: cat tmp.fam | awk '$1 != $2' | wc -l == 0)
tail -n +2 "${OUTDIR}/caucasians.txt" \
    | cut -d $'\t' -f 1 \
    | awk 'BEGIN{OFS="\t"}{print $1, $1}' \
    > "${OUTDIR}/include_cauc.txt"

echo "[STEP 7] Inclusion list: $(wc -l < ${OUTDIR}/include_cauc.txt) individuals"

# ─────────────────────────────────────────────────────────────────────────────
# 9.  STEP 8 — Extract Caucasians from original dataset
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 8 — Extract Caucasian Individuals"
echo " $(date)"
echo "------------------------------------------------------------"

${PLINK} \
    --threads ${THREADS}                \
    --bfile   "${BFILE}"               \
    --keep    "${OUTDIR}/include_cauc.txt" \
    --make-bed                          \
    --out     tmp

echo "[STEP 8] Done."

# ─────────────────────────────────────────────────────────────────────────────
# 10. STEP 9 — Final QC: autosomal SNPs, LD pruning, clean dataset
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "------------------------------------------------------------"
echo " STEP 9 — Final QC (autosomes only) → cleaned dataset"
echo " $(date)"
echo "------------------------------------------------------------"

${PLINK} \
    --threads ${THREADS} \
    --bfile   tmp        \
    --maf     0.05       \
    --geno    0.05       \
    --hwe     1e-6       \
    --chr     1-22       \
    --indep-pairwise 50 5 0.2 \
    --out     tmp

echo "[STEP 9] Final tag SNPs: $(wc -l < tmp.prune.in)"

${PLINK} \
    --threads ${THREADS}   \
    --bfile   tmp          \
    --extract tmp.prune.in \
    --make-bed             \
    --out     cleaned

# Clean up temporary files
rm -f tmp.bed tmp.bim tmp.fam \
      tmp.prune.in tmp.prune.out \
      tmp.nosex tmp.log \
      tmp.imiss tmp.lmiss

# ─────────────────────────────────────────────────────────────────────────────
# 11. Final summary
# ─────────────────────────────────────────────────────────────────────────────
N_SNP=$(wc -l < cleaned.bim)
N_IND=$(wc -l < cleaned.fam)

echo ""
echo "============================================================"
echo " PIPELINE COMPLETE — $(date)"
echo "============================================================"
echo ""
echo " FINAL DATASET: cleaned.bed / .bim / .fam"
echo "   SNPs       : ${N_SNP}  (autosomal, LD-pruned)"
echo "   Individuals: ${N_IND}  (unrelated, Caucasian)"
echo ""
echo " KEY OUTPUT FILES:"
echo "   ${OUTDIR}/exclude_ibd.txt       — related individuals removed"
echo "   ${OUTDIR}/caucasians.txt        — Caucasian sample IDs"
echo "   ${OUTDIR}/pca.eigenvec          — PC scores"
echo "   ${OUTDIR}/pca_ancestry.pdf      — PCA plot"
echo "   ${OUTDIR}/ancestry_summary.csv  — classification summary"
echo "   ${OUTDIR}/cleaned.bed/.bim/.fam — final PLINK dataset"
echo "   ${OUTDIR}/pipeline.log          — full run log"
echo "============================================================"
