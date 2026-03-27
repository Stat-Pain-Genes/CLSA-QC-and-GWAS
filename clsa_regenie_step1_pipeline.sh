#!/usr/bin/env bash
# ==============================================================================
#  PIPELINE : CLSA Genotype QC + Ancestry Filtering for REGENIE Step 1
# ==============================================================================
#
#  USAGE:
#    bash clsa_regenie_step1_pipeline.sh [OPTIONS]
#
#  OPTIONS:
#    --bfile      PATH    Input PLINK bfile prefix (required)
#    --out        PATH    Output prefix (default: regenie_step1_input)
#    --pop        STR     Target population label (default: Caucasian)
#    --pop-code   INT     Self-reported ethnicity code to keep (default: 1)
#    --pca-cut    FLOAT   PCA1 cutoff to define population cluster (default: 0.012)
#    --maf        FLOAT   Minor allele frequency threshold (default: 0.05)
#    --geno       FLOAT   SNP missingness threshold (default: 0.05)
#    --hwe        FLOAT   Hardy-Weinberg p-value threshold (default: 1e-6)
#    --ld-r2      FLOAT   LD pruning r2 threshold (default: 0.2)
#    --links      PATH    Path to GWAS linking key CSV
#    --pheno      PATH    Path to phenotype/ethnicity CSV
#    --plink      PATH    Path to PLINK 1.9 executable (default: plink1.9)
#    --viz                Enable visualization at each step (default: off)
#    --help               Show this help message
#
#  EXAMPLE:
#    bash clsa_regenie_step1_pipeline.sh \
#      --bfile /data/clsa_gen_v3 \
#      --links /data/linking_key.csv \
#      --pheno /data/phenotype.csv \
#      --out   /results/regenie_input \
#      --pop   Caucasian --pop-code 1 \
#      --pca-cut 0.012 \
#      --viz
#
# ==============================================================================

set -euo pipefail

# ──────────────────────────────────────────────────────────────────────────────
# DEFAULTS
# ──────────────────────────────────────────────────────────────────────────────
BFILE=""
OUT="regenie_step1_input"
POP="Caucasian"
POP_CODE=1
PCA_CUT=0.012
MAF=0.05
GENO=0.05
HWE=1e-6
LD_R2=0.2
LINKS_FILE=""
PHENO_FILE=""
PLINK="plink1.9"
VIZ=false
WORKDIR="$(pwd)/pipeline_tmp"

# ──────────────────────────────────────────────────────────────────────────────
# COLOUR CODES (for pretty logging)
# ──────────────────────────────────────────────────────────────────────────────
RED='\033[0;31m'
GRN='\033[0;32m'
YLW='\033[1;33m'
BLU='\033[0;34m'
CYN='\033[0;36m'
NC='\033[0m'  # no colour

# ──────────────────────────────────────────────────────────────────────────────
# LOGGING HELPERS
# ──────────────────────────────────────────────────────────────────────────────
log()     { echo -e "${BLU}[INFO]${NC}  $(date +'%H:%M:%S')  $*"; }
ok()      { echo -e "${GRN}[OK]${NC}    $(date +'%H:%M:%S')  $*"; }
warn()    { echo -e "${YLW}[WARN]${NC}  $(date +'%H:%M:%S')  $*"; }
err()     { echo -e "${RED}[ERROR]${NC} $(date +'%H:%M:%S')  $*" >&2; exit 1; }
section() { echo -e "\n${CYN}══════════════════════════════════════════════════${NC}"; \
            echo -e "${CYN}  STEP $1 — $2${NC}"; \
            echo -e "${CYN}══════════════════════════════════════════════════${NC}\n"; }
viz_note(){ $VIZ && echo -e "${YLW}[VIZ]${NC}   $*" || true; }

# ──────────────────────────────────────────────────────────────────────────────
# ARGUMENT PARSING
# ──────────────────────────────────────────────────────────────────────────────
usage() {
  grep '^#  ' "$0" | sed 's/^#  //'
  exit 0
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bfile)    BFILE="$2";      shift 2 ;;
    --out)      OUT="$2";        shift 2 ;;
    --pop)      POP="$2";        shift 2 ;;
    --pop-code) POP_CODE="$2";   shift 2 ;;
    --pca-cut)  PCA_CUT="$2";    shift 2 ;;
    --maf)      MAF="$2";        shift 2 ;;
    --geno)     GENO="$2";       shift 2 ;;
    --hwe)      HWE="$2";        shift 2 ;;
    --ld-r2)    LD_R2="$2";      shift 2 ;;
    --links)    LINKS_FILE="$2"; shift 2 ;;
    --pheno)    PHENO_FILE="$2"; shift 2 ;;
    --plink)    PLINK="$2";      shift 2 ;;
    --viz)      VIZ=true;        shift   ;;
    --help|-h)  usage ;;
    *)          err "Unknown option: $1" ;;
  esac
done

# ──────────────────────────────────────────────────────────────────────────────
# INPUT VALIDATION
# ──────────────────────────────────────────────────────────────────────────────
[[ -z "$BFILE"      ]] && err "--bfile is required."
[[ -z "$LINKS_FILE" ]] && err "--links is required."
[[ -z "$PHENO_FILE" ]] && err "--pheno is required."
[[ -f "${BFILE}.bed" ]] || err "Cannot find ${BFILE}.bed"
[[ -f "$LINKS_FILE"  ]] || err "Cannot find $LINKS_FILE"
[[ -f "$PHENO_FILE"  ]] || err "Cannot find $PHENO_FILE"
command -v "$PLINK" &>/dev/null || err "PLINK not found at: $PLINK"
command -v R        &>/dev/null || err "R is required but not found in PATH."

NBT=$(nproc --all)
mkdir -p "$WORKDIR"

log "Target population : ${POP} (self-reported code = ${POP_CODE})"
log "PCA1 cutoff        : ${PCA_CUT}"
log "QC thresholds      : MAF=${MAF}  GENO=${GENO}  HWE=${HWE}  LD_R2=${LD_R2}"
log "Threads            : ${NBT}"
log "Work directory     : ${WORKDIR}"
log "Visualization      : ${VIZ}"


# ==============================================================================
# STEP 1 — Initial SNP QC + LD pruning (all samples)
# ==============================================================================
section 1 "Initial SNP QC + LD pruning (all samples)"

"$PLINK" \
  --threads "$NBT" \
  --bfile   "$BFILE" \
  --maf  "$MAF"  \
  --geno "$GENO" \
  --hwe  "$HWE"  \
  --indep-pairwise 50 5 "$LD_R2" \
  --out  "${WORKDIR}/s1_prune" \
  > "${WORKDIR}/s1_prune.log" 2>&1

N_IN=$(wc -l  < "${WORKDIR}/s1_prune.prune.in")
N_OUT=$(wc -l < "${WORKDIR}/s1_prune.prune.out")
ok "Tag SNPs kept : ${N_IN}   |   Pruned out : ${N_OUT}"

if $VIZ; then
  viz_note "Pruning summary (STEP 1)"
  echo "  ├─ Kept   : ${N_IN}"
  echo "  └─ Pruned : ${N_OUT}"
fi


# ==============================================================================
# STEP 2 — Extract tag SNPs
# ==============================================================================
section 2 "Extract tag SNPs"

"$PLINK" \
  --threads "$NBT" \
  --bfile   "$BFILE" \
  --extract "${WORKDIR}/s1_prune.prune.in" \
  --make-bed \
  --out  "${WORKDIR}/s2_tagged" \
  > "${WORKDIR}/s2_tagged.log" 2>&1

N_SNPS=$(wc -l < "${WORKDIR}/s2_tagged.bim")
N_SAMP=$(wc -l < "${WORKDIR}/s2_tagged.fam")
ok "Variants: ${N_SNPS}  |  Samples: ${N_SAMP}"


# ==============================================================================
# STEP 3 — Compute sample missingness + IBD, identify related individuals
# ==============================================================================
section 3 "Compute missingness + IBD → identify related individuals"

log "Computing sample missingness..."
"$PLINK" \
  --threads "$NBT" \
  --bfile   "${WORKDIR}/s2_tagged" \
  --missing \
  --out  "${WORKDIR}/s3_miss" \
  > "${WORKDIR}/s3_miss.log" 2>&1

log "Computing pairwise IBD (this may take a while)..."
"$PLINK" \
  --threads "$NBT" \
  --bfile   "${WORKDIR}/s2_tagged" \
  --genome \
  --out  "${WORKDIR}/s3_ibd" \
  > "${WORKDIR}/s3_ibd.log" 2>&1

log "Running IBD QC to identify related individuals..."
perl /home/mparis15/Roel/ZZZ_CPSP/run-IBD-QC.pl "${WORKDIR}/s3_ibd"
mv fail-IBD-QC.txt "${WORKDIR}/exclude_ibd.txt"
rm -f "${WORKDIR}/s3_ibd.genome"

N_REL=$(wc -l < "${WORKDIR}/exclude_ibd.txt")
ok "Related individuals to exclude: ${N_REL}"

if $VIZ; then
  viz_note "Missingness distribution (STEP 3)"
  Rscript - <<'REOF'
    d <- read.table("pipeline_tmp/s3_miss.imiss", header=TRUE)
    cat("  F_MISS summary:\n")
    print(summary(d$F_MISS))
    cat("\n  Individuals with >5% missingness:", sum(d$F_MISS > 0.05), "\n")
REOF
fi


# ==============================================================================
# STEP 4 — Restart from raw data, remove related individuals
# ==============================================================================
section 4 "Remove related individuals + re-prune SNPs"

"$PLINK" \
  --threads "$NBT" \
  --bfile   "$BFILE" \
  --remove  "${WORKDIR}/exclude_ibd.txt" \
  --make-bed \
  --out  "${WORKDIR}/s4_norel" \
  > "${WORKDIR}/s4_norel.log" 2>&1

# Re-prune after sample removal
"$PLINK" \
  --threads "$NBT" \
  --bfile   "${WORKDIR}/s4_norel" \
  --maf  "$MAF"  \
  --geno "$GENO" \
  --hwe  "$HWE"  \
  --indep-pairwise 50 5 "$LD_R2" \
  --out  "${WORKDIR}/s4_prune" \
  > "${WORKDIR}/s4_prune.log" 2>&1

"$PLINK" \
  --threads "$NBT" \
  --bfile   "${WORKDIR}/s4_norel" \
  --extract "${WORKDIR}/s4_prune.prune.in" \
  --make-bed \
  --out  "${WORKDIR}/s4_tagged" \
  > "${WORKDIR}/s4_tagged.log" 2>&1

N_SNPS2=$(wc -l < "${WORKDIR}/s4_tagged.bim")
N_SAMP2=$(wc -l < "${WORKDIR}/s4_tagged.fam")
ok "After removing relatives — Variants: ${N_SNPS2}  |  Samples: ${N_SAMP2}"


# ==============================================================================
# STEP 5 — PCA
# ==============================================================================
section 5 "Run PCA"

log "Running PCA (~100 min on large cohorts)..."
"$PLINK" \
  --threads "$NBT" \
  --bfile   "${WORKDIR}/s4_tagged" \
  --pca \
  --out  "${WORKDIR}/s5_pca" \
  > "${WORKDIR}/s5_pca.log" 2>&1

N_INDIV=$(wc -l < "${WORKDIR}/s5_pca.eigenvec")
ok "PCA complete — ${N_INDIV} individuals, 20 PCs"

if $VIZ; then
  viz_note "PCA variance explained (STEP 5)"
  Rscript - <<'REOF'
    eigenval <- scan("pipeline_tmp/s5_pca.eigenval", quiet=TRUE)
    pve <- eigenval / sum(eigenval) * 100
    cat("  Variance explained per PC:\n")
    for (i in seq_along(pve)) {
      bar <- strrep("█", round(pve[i]))
      cat(sprintf("  PC%02d  %5.2f%%  %s\n", i, pve[i], bar))
    }
REOF
fi


# ==============================================================================
# STEP 6 — Ancestry assignment
# ==============================================================================
section 6 "Ancestry assignment (${POP}, code=${POP_CODE}, PCA1 cut=${PCA_CUT})"

Rscript - \
  "${WORKDIR}/s5_pca.eigenvec" \
  "$LINKS_FILE" \
  "$PHENO_FILE" \
  "${POP_CODE}" \
  "${PCA_CUT}" \
  "${VIZ}" \
  "${WORKDIR}/caucasians.txt" \
  "${WORKDIR}/pca_ancestry.png" \
  <<'REOF'
args      <- commandArgs(trailingOnly=TRUE)
eigenvec  <- read.table(args[1], header=FALSE)
links     <- read.csv(args[2],   header=TRUE,  stringsAsFactors=FALSE)
pheno     <- read.csv(args[3],   header=TRUE,  stringsAsFactors=FALSE)
pop_code  <- as.integer(args[4])
pca_cut   <- as.numeric(args[5])
do_viz    <- (args[6] == "true")
out_ids   <- args[7]
out_png   <- args[8]

# find the ethnicity column (first one matching DXA_ETHNICITY)
eth_col <- grep("DXA_ETHNICITY", colnames(pheno), value=TRUE)[1]
if (is.na(eth_col)) stop("Could not find DXA_ETHNICITY column in phenotype file.")
cat(sprintf("  Using ethnicity column: %s\n", eth_col))

# link by first column of each file
J <- merge(
       merge(links, pheno[, c(1, which(colnames(pheno)==eth_col))],
             by.x=1, by.y=1),
       eigenvec, by.x=2, by.y=1)

cat(sprintf("  Merged dataset: %d individuals\n", nrow(J)))

eth  <- J[[ eth_col ]]
pc1  <- J[, 5]
pc2  <- J[, 6]

# define ancestry: self-report AND genetic cluster
is_target <- (pc1 < pca_cut) & (eth == pop_code)
n_total   <- nrow(J)
n_target  <- sum(is_target)
n_other   <- n_total - n_target

cat(sprintf("  Target (%s)  : %d / %d  (%.1f%%)\n",
            "target", n_target, n_total, n_target/n_total*100))
cat(sprintf("  Other/missing : %d\n", n_other))

# save IDs (FID == IID in CLSA)
ids <- J[is_target, 1]
write.table(data.frame(FID=ids, IID=ids),
            file=out_ids,
            sep="\t", col.names=TRUE, row.names=FALSE, quote=FALSE)

# optional PCA plot
if (do_viz) {
  png(out_png, width=800, height=700)
  cols <- ifelse(is_target, "#E63462", "grey70")
  plot(pc1, pc2,
       col  = cols, pch = 20, cex = 0.4,
       xlab = "PC1", ylab = "PC2",
       main = sprintf("PCA — %s cluster (PCA1 < %.5f)", "target", pca_cut))
  abline(v=pca_cut, col="navy", lty=2, lwd=2)
  legend("topright",
         legend = c("target pop", "Other"),
         col    = c("#E63462", "grey70"), pch=20)
  dev.off()
  cat(sprintf("  PCA plot saved: %s\n", out_png))
}
REOF

N_CAUC=$(( $(wc -l < "${WORKDIR}/caucasians.txt") - 1 ))
ok "Ancestry-filtered individuals saved: ${N_CAUC}"

if $VIZ; then
  viz_note "PCA ancestry plot saved → ${WORKDIR}/pca_ancestry.png"
fi


# ==============================================================================
# STEP 7 — Keep ancestry-filtered individuals, final SNP QC (autosomes only)
# ==============================================================================
section 7 "Final dataset: keep ${POP} + autosomal SNPs only"

# Build keep list (FID IID)
tail -n +2 "${WORKDIR}/caucasians.txt" \
  | awk 'BEGIN{OFS="\t"}{print $1,$1}' \
  > "${WORKDIR}/include_pop.txt"

# Restart from raw genotypes, keep target population
"$PLINK" \
  --threads "$NBT" \
  --bfile   "$BFILE" \
  --keep    "${WORKDIR}/include_pop.txt" \
  --make-bed \
  --out  "${WORKDIR}/s7_pop" \
  > "${WORKDIR}/s7_pop.log" 2>&1

# Final QC: autosomes, MAF, geno, HWE, LD pruning
"$PLINK" \
  --threads "$NBT" \
  --bfile   "${WORKDIR}/s7_pop" \
  --maf  "$MAF"  \
  --geno "$GENO" \
  --hwe  "$HWE"  \
  --chr  1-22 \
  --indep-pairwise 50 5 "$LD_R2" \
  --out  "${WORKDIR}/s7_prune" \
  > "${WORKDIR}/s7_prune.log" 2>&1

"$PLINK" \
  --threads "$NBT" \
  --bfile   "${WORKDIR}/s7_pop" \
  --extract "${WORKDIR}/s7_prune.prune.in" \
  --make-bed \
  --out  "$OUT" \
  > "${WORKDIR}/s7_final.log" 2>&1

N_FINAL_SNP=$(wc -l < "${OUT}.bim")
N_FINAL_IND=$(wc -l < "${OUT}.fam")

ok "Final output prefix : ${OUT}"
ok "Final variants      : ${N_FINAL_SNP}"
ok "Final individuals   : ${N_FINAL_IND}"


# ==============================================================================
# STEP 8 — Final summary report
# ==============================================================================
section 8 "Pipeline Summary"

echo ""
printf "  %-35s %s\n" "Parameter"                 "Value"
printf "  %-35s %s\n" "─────────────────────────" "────────────────────────────────"
printf "  %-35s %s\n" "Input bfile"               "$BFILE"
printf "  %-35s %s\n" "Output prefix"             "$OUT"
printf "  %-35s %s\n" "Target population"         "$POP (code=${POP_CODE})"
printf "  %-35s %s\n" "PCA1 cutoff"               "$PCA_CUT"
printf "  %-35s %s\n" "QC: MAF / GENO / HWE"      "${MAF} / ${GENO} / ${HWE}"
printf "  %-35s %s\n" "LD pruning r2"             "$LD_R2"
printf "  %-35s %s\n" "Related excluded"          "$N_REL"
printf "  %-35s %s\n" "Ancestry-filtered samples" "$N_CAUC"
printf "  %-35s %s\n" "Final SNPs (autosomes)"    "$N_FINAL_SNP"
printf "  %-35s %s\n" "Final samples"             "$N_FINAL_IND"
echo ""

log "Files ready for REGENIE step 1:"
log "  ${OUT}.bed / .bim / .fam"
$VIZ && log "  PCA plot: ${WORKDIR}/pca_ancestry.png"

echo ""
ok "Pipeline complete ✓"
