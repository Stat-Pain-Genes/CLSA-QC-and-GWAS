# CLSA Genomics QC Pipeline — REGENIE Step 1

> **Automated genotype quality control and ancestry filtering pipeline**  
> Prepares CLSA (or any PLINK-format cohort) for REGENIE whole-genome regression analysis.

---

## Table of Contents

- [Overview](#overview)
- [How it works — Pipeline at a glance](#how-it-works)
- [Requirements](#requirements)
- [Input Files](#input-files)
  - [What is the Linking Key?](#what-is-the-linking-key)
  - [What is the Phenotype file?](#what-is-the-phenotype-file)
- [Quick Start](#quick-start)
- [All Options](#all-options)
- [Step-by-Step Explanation](#step-by-step-explanation)
  - [Step 1 — Initial SNP QC + LD pruning](#step-1--initial-snp-qc--ld-pruning)
  - [Step 2 — Extract tag SNPs](#step-2--extract-tag-snps)
  - [Step 3 — Missingness + IBD → related individuals](#step-3--missingness--ibd--related-individuals)
  - [Step 4 — Remove relatives + re-prune](#step-4--remove-relatives--re-prune)
  - [Step 5 — PCA](#step-5--pca)
  - [Step 6 — Ancestry assignment](#step-6--ancestry-assignment)
  - [Step 7 — Final dataset (autosomes only)](#step-7--final-dataset-autosomes-only)
  - [Step 8 — Summary report](#step-8--summary-report)
- [Visualization Mode (--viz)](#visualization-mode---viz)
- [Adapting to Different Populations](#adapting-to-different-populations)
  - [CLSA ethnicity codes](#clsa-ethnicity-codes)
  - [How to choose --pca-cut](#how-to-choose---pca-cut)
  - [Using 1000 Genomes as reference](#using-1000-genomes-as-reference)
- [Output Files](#output-files)
- [Using the Output with REGENIE](#using-the-output-with-regenie)
- [Expected Numbers (CLSA reference)](#expected-numbers-clsa-reference)
- [Troubleshooting](#troubleshooting)
- [Glossary](#glossary)

---

## Overview

This pipeline takes raw PLINK binary genotype files and produces a clean, LD-pruned, ancestry-filtered dataset ready for **REGENIE step 1** (whole-genome regression).

It handles, in order:

1. SNP quality control (MAF, missingness, HWE)
2. LD pruning to remove correlated SNPs
3. Identification and removal of related individuals (IBD)
4. Principal Component Analysis (PCA) for population structure
5. Ancestry assignment combining self-reported ethnicity + genetic clustering
6. Final clean dataset restricted to autosomes

The script is **fully parameterized** — every threshold, population code, and file path is adjustable via command-line flags. It works with CLSA data out of the box and can be adapted to any cohort.

---

## How it works

```
Raw PLINK files (.bed/.bim/.fam)
        │
        ▼
┌─────────────────────┐
│ STEP 1              │  SNP QC: MAF > 5%, missingness < 5%, HWE p > 1e-6
│ SNP QC + LD prune   │  LD pruning: window=50, step=5, r²=0.2
└────────┬────────────┘
         │  ~135,000 tag SNPs
         ▼
┌─────────────────────┐
│ STEP 2              │  Extract only the tag SNPs into a new PLINK file
│ Extract tag SNPs    │
└────────┬────────────┘
         │
         ▼
┌─────────────────────┐
│ STEP 3              │  Compute pairwise IBD across all samples
│ IBD → relatives     │  run-IBD-QC.pl flags related pairs (PI_HAT > 0.1875)
└────────┬────────────┘
         │  ~1,200 individuals flagged
         ▼
┌─────────────────────┐
│ STEP 4              │  Restart from raw data, remove related individuals
│ Remove relatives    │  Re-run SNP QC + LD pruning on the clean set
└────────┬────────────┘
         │
         ▼
┌─────────────────────┐
│ STEP 5              │  Compute top 20 principal components
│ PCA                 │  ~100 min on full CLSA cohort
└────────┬────────────┘
         │  pca.eigenvec / pca.eigenval
         ▼
┌─────────────────────┐
│ STEP 6              │  Merge PCA + self-reported ethnicity + linking key
│ Ancestry assignment │  Keep individuals with: PC1 < cutoff AND ethnicity == code
└────────┬────────────┘
         │  ~19,923 target-population individuals
         ▼
┌─────────────────────┐
│ STEP 7              │  Restart from raw data, keep only target population
│ Final dataset       │  Autosomes only (chr 1-22), final SNP QC + LD pruning
└────────┬────────────┘
         │
         ▼
  OUTPUT.bed / .bim / .fam
  → Ready for REGENIE step 1
```

---

## Requirements

### Software

| Tool | Version | Purpose | Install |
|------|---------|---------|---------|
| **PLINK 1.9** | ≥ 1.9 | Genotype QC, LD pruning, PCA, IBD | [plink.mit.edu](https://www.cog-genomics.org/plink/) |
| **R** | ≥ 4.0 | Ancestry assignment, PCA visualization | [r-project.org](https://www.r-project.org/) |
| **Perl** | ≥ 5 | IBD QC script (`run-IBD-QC.pl`) | Usually pre-installed |
| **bash** | ≥ 4 | Pipeline execution | Pre-installed on Linux/macOS |

### Hardware (recommended for CLSA scale ~26,000 individuals)

| Resource | Minimum | Recommended |
|----------|---------|-------------|
| CPU cores | 8 | 32+ |
| RAM | 32 GB | 64 GB |
| Disk space | 50 GB free | 100 GB free |
| Time | — | ~3–4 hours total |

> The pipeline automatically uses all available CPU cores via `nproc --all`.

---

## Input Files

### Required files

```
--bfile    PLINK binary prefix   (.bed / .bim / .fam must all exist)
--links    Linking key CSV       (GWAS ID ↔ Clinical ID mapping)
--pheno    Phenotype CSV         (contains ethnicity column)
```

---

### What is the Linking Key?

The CLSA uses two separate ID systems:
- **Genomic IDs** — used in the PLINK files (column: `ADM_GWAS3_COM`)
- **Clinical IDs** — used in all phenotype/clinical data files (column: `entity_id`)

The linking key bridges them:

```
ADM_GWAS3_COM  ←→  entity_id
(in .fam file)      (in phenotype CSV)
```

**Where to find it:**

For CLSA data, it is delivered as part of the genomics data package:

```
/mnt/nfs/backup/data/clsa/raw/
  190213_McGill_LDiatchenko_DEC2020/
  190213_McGill_LDiatchenko_Baseline_DRU_DEC2020/
  190213_McGill_LDiatchenko_GWAS3_LinkingKey.csv   ← this file
```

> **This file is provided by CLSA when you receive access to the genomic data.**  
> It cannot be generated — contact `access@clsa-elcv.ca` if it is missing from your package.

**For non-CLSA cohorts:** if your PLINK FIDs already match your phenotype file IDs, you can create a simple linking key yourself:

```bash
# Generate a trivial linking key if FID == phenotype ID
awk 'BEGIN{OFS=","} NR==1{print "gwas_id,clinical_id"} NR>1{print $1,$1}' \
  your_cohort.fam > linking_key.csv
```

---

### What is the Phenotype file?

A CSV file containing at minimum:
1. The individual identifier (same as `entity_id` in the linking key)
2. A column with self-reported ethnicity codes

**CLSA example:**

```
/mnt/nfs/backup/data/clsa/raw/
  190213_McGill_LDiatchenko_DEC2020/
  190213_McGill_LDiatchenko_JULY2020/
  190213_McGill_LDiatchenko_CoP3_FUP1_DRU.csv
```

The pipeline automatically searches for any column named `DXA_ETHNICITY*`.  
For non-CLSA cohorts, rename your ethnicity column to match, or modify the R script inside the pipeline (Step 6, `grep("DXA_ETHNICITY", ...)`).

---

## Quick Start

### Minimal run (CLSA, Caucasians, default parameters)

```bash
bash clsa_regenie_step1_pipeline.sh \
  --bfile /data/clsa/clsa_gen_v3 \
  --links /data/clsa/190213_McGill_LDiatchenko_GWAS3_LinkingKey.csv \
  --pheno /data/clsa/190213_McGill_LDiatchenko_CoP3_FUP1_DRU.csv
```

### With visualization enabled

```bash
bash clsa_regenie_step1_pipeline.sh \
  --bfile /data/clsa/clsa_gen_v3 \
  --links /data/clsa/190213_McGill_LDiatchenko_GWAS3_LinkingKey.csv \
  --pheno /data/clsa/190213_McGill_LDiatchenko_CoP3_FUP1_DRU.csv \
  --out   /results/clsa_caucasian_regenie \
  --viz
```

### Custom population

```bash
bash clsa_regenie_step1_pipeline.sh \
  --bfile     /data/clsa/clsa_gen_v3 \
  --links     /data/clsa/linking_key.csv \
  --pheno     /data/clsa/phenotype.csv \
  --pop       African \
  --pop-code  3 \
  --pca-cut   0.025 \
  --out       /results/clsa_african_regenie \
  --viz
```

### Run in background (recommended for long jobs)

```bash
nohup bash clsa_regenie_step1_pipeline.sh \
  --bfile /data/clsa/clsa_gen_v3 \
  --links /data/clsa/linking_key.csv \
  --pheno /data/clsa/phenotype.csv \
  --viz \
  > pipeline.log 2>&1 &

# Monitor progress
tail -f pipeline.log
```

---

## All Options

| Flag | Type | Default | Description |
|------|------|---------|-------------|
| `--bfile` | PATH | — | **Required.** PLINK binary file prefix |
| `--links` | PATH | — | **Required.** GWAS linking key CSV |
| `--pheno` | PATH | — | **Required.** Phenotype/ethnicity CSV |
| `--out` | PATH | `regenie_step1_input` | Output file prefix |
| `--pop` | STRING | `Caucasian` | Label for the target population (used in logs only) |
| `--pop-code` | INT | `1` | Ethnicity code to keep (see table below) |
| `--pca-cut` | FLOAT | `0.012` | PC1 threshold to define genetic cluster |
| `--maf` | FLOAT | `0.05` | Minor allele frequency cutoff |
| `--geno` | FLOAT | `0.05` | Maximum SNP missingness rate |
| `--hwe` | FLOAT | `1e-6` | Hardy-Weinberg equilibrium p-value cutoff |
| `--ld-r2` | FLOAT | `0.2` | LD pruning r² threshold |
| `--plink` | PATH | `plink1.9` | Path to PLINK 1.9 executable |
| `--viz` | FLAG | off | Enable visualization outputs at each step |
| `--help` | FLAG | — | Show usage message |

---

## Step-by-Step Explanation

### Step 1 — Initial SNP QC + LD pruning

**Why:** Before computing relatedness (IBD) or population structure (PCA), we need high-quality, independent SNPs. Rare variants, SNPs with excessive missing data, or SNPs out of Hardy-Weinberg Equilibrium can distort IBD and PCA calculations. LD pruning ensures that highly correlated SNP blocks (e.g., the HLA region) don't dominate the signal.

**What it does:** PLINK applies three quality filters simultaneously, then runs a sliding-window LD pruning algorithm. It produces two lists: `prune.in` (tag SNPs to keep) and `prune.out` (SNPs removed due to LD).

**Thresholds:**

| Parameter | Value | Meaning |
|-----------|-------|---------|
| `--maf 0.05` | 5% | Exclude SNPs with minor allele frequency < 5% |
| `--geno 0.05` | 5% | Exclude SNPs with > 5% missing genotypes |
| `--hwe 1e-6` | p < 1×10⁻⁶ | Exclude SNPs violating Hardy-Weinberg equilibrium |
| `--indep-pairwise 50 5 0.2` | r² < 0.2 | Sliding window: 50 SNPs, step 5 SNPs, r² threshold 0.2 |

**Typical result on CLSA:** ~135,000 tag SNPs retained from ~380,000 total.

---

### Step 2 — Extract tag SNPs

**Why:** Creates a smaller, cleaner PLINK binary file containing only the tag SNPs. This file is used for all subsequent heavy computations (IBD, PCA) and dramatically reduces runtime.

**What it does:** Reads the `prune.in` list from Step 1 and extracts only those SNPs from the source file.

---

### Step 3 — Missingness + IBD → related individuals

**Why:** REGENIE assumes individuals are unrelated. Related individuals (siblings, parent-child, cousins) violate this assumption and inflate test statistics. IBD (Identity By Descent) measures the proportion of the genome shared between two individuals due to a common ancestor.

**What it does:**
1. Computes per-sample missingness rates (used by the IBD QC script)
2. Computes all pairwise IBD estimates across the cohort (this is N² calculations)
3. Runs `run-IBD-QC.pl` which greedily removes the minimum number of individuals needed to eliminate all pairs with PI_HAT > 0.1875 (2nd-degree relatives or closer)

> **PI_HAT thresholds:**
> - `> 0.5` = duplicates / monozygotic twins
> - `~0.5` = 1st-degree (parent-child, full siblings)
> - `~0.25` = 2nd-degree (half-siblings, grandparent, uncle)
> - `> 0.1875` = threshold used here (between 2nd and 3rd degree)

**Warning:** IBD on ~26,000 individuals produces ~354 million pairs. This step takes approximately 18 minutes and generates a large intermediate file that is deleted afterward.

---

### Step 4 — Remove relatives + re-prune

**Why:** We restart from the raw genotype file (all SNPs) and remove the related individuals identified in Step 3. We then re-run SNP QC and LD pruning because removing individuals slightly changes allele frequencies and HWE statistics.

**What it does:** Three chained PLINK commands: (1) remove related individuals from raw data, (2) re-run QC + LD pruning on the clean set, (3) extract the new tag SNPs.

**Typical result on CLSA:** ~1,200 individuals removed (~4.6% of cohort).

---

### Step 5 — PCA

**Why:** PCA on genotype data reveals population structure. Individuals from the same ancestry cluster together in PCA space. PC1 and PC2 are particularly informative for separating major worldwide populations, and are the basis for our ancestry filter.

**What it does:** PLINK computes the top 20 principal components from the genomic covariance matrix across all unrelated individuals.

**Output files:**
- `s5_pca.eigenvec` — N individuals × 20 PCs (use as covariates in REGENIE step 2)
- `s5_pca.eigenval` — variance explained by each PC

> **Runtime warning:** PCA on ~25,000 individuals and ~135,000 SNPs takes approximately **100 minutes**. Ensure you have at least 32 GB RAM.

---

### Step 6 — Ancestry assignment

**Why:** We combine two independent sources of information to define the target population:
1. **Self-reported ethnicity** (variable `DXA_ETHNICITY_COF1`)
2. **Genetic clustering** (position on PC1)

Using both criteria reduces misclassification errors. A person may self-identify as one ethnicity but have a different genetic ancestry (or vice versa, due to admixture).

**What it does:** An inline R script merges the linking key, phenotype data, and PCA eigenvectors. It classifies each individual as target population if both conditions are met:

```r
is_target <- (PC1 < pca_cut) AND (ethnicity_code == pop_code)
```

If `--viz` is enabled, it also produces a **PNG scatterplot** of PC1 vs PC2 with individuals colored by self-reported ethnicity and a vertical line at `--pca-cut`.

**Typical result on CLSA (Caucasians):** ~19,923 individuals retained out of ~23,582.

---

### Step 7 — Final dataset (autosomes only)

**Why:** The final clean dataset must:
- Contain only the target-population individuals (non-related, ancestry-filtered)
- Contain only autosomal SNPs (chromosomes 1–22) — sex chromosomes have different QC requirements and are handled separately in GWAS
- Pass a final round of SNP QC after sample filtering

**What it does:** Restarts from raw genotypes (all SNPs), applies the target-population sample filter, restricts to autosomes, runs a final QC + LD pruning, and writes the output files.

**Typical result on CLSA:** ~131,000 SNPs × ~19,923 individuals.

---

### Step 8 — Summary report

Prints a formatted table to the terminal with all parameters used and all key counts:

```
  Parameter                           Value
  ─────────────────────────────────   ──────────────────────────────────
  Input bfile                         /data/clsa_gen_v3
  Output prefix                       /results/clsa_caucasian_regenie
  Target population                   Caucasian (code=1)
  PCA1 cutoff                         0.012
  QC: MAF / GENO / HWE               0.05 / 0.05 / 1e-6
  LD pruning r2                       0.2
  Related excluded                    1201
  Ancestry-filtered samples           19923
  Final SNPs (autosomes)              131011
  Final samples                       19923
```

---

## Visualization Mode (`--viz`)

Adding `--viz` activates diagnostic outputs at each key step. These are designed to run in a standard terminal.

| Step | Visualization | What to check |
|------|--------------|---------------|
| 1 | SNP counts: kept vs pruned | ~35% of SNPs should be retained |
| 3 | F_MISS summary (min/mean/max/quartiles) | No individuals with > 10% missingness |
| 5 | Variance explained per PC (ASCII bars) | PC1 >> PC2 indicates population structure |
| 6 | **PCA plot PNG** — colored by ethnicity | Validate your `--pca-cut` threshold visually |
| 6 | % target population vs total | Check group size is sufficient for GWAS |

### Reading the PCA plot

The PNG file is saved at `pipeline_tmp/pca_ancestry.png`:

```
PC2
 │
 │      ● ● ●         ← Other ethnicities (gray)
 │   ●
 │              ████████
 │              ████████  ← Target population (red/pink)
 │              ████████
 │   ▲
 │   └── pca_cut line (navy dashed)
 └─────────────────────── PC1
```

**If the cut line doesn't cleanly separate your cluster:**  
Adjust `--pca-cut` and re-run only Steps 6–7 by commenting out Steps 1–5 temporarily (or re-running the full pipeline with different value).

---

## Adapting to Different Populations

### CLSA ethnicity codes

| `--pop-code` | Population | N in CLSA | Notes |
|-------------|-----------|-----------|-------|
| `1` | White / Caucasian | ~23,121 | Default — largest group |
| `2` | Asian | ~0 | Not present in CLSA |
| `3` | Black / African | ~149 | Very small — GWAS underpowered |
| `4` | Other | ~564 | Heterogeneous group |
| `-88880` | Absent from DCS | ~556 | Missing — cannot use |
| `-88888` | Missing | ~656 | Missing — cannot use |

> **Note:** Groups 3 and 4 in CLSA are too small for independent GWAS (typically need N > 1,000 for reasonable power). Consider combining with external cohorts.

### How to choose `--pca-cut`

The `--pca-cut` value is **cohort-specific** and must be determined visually:

**Step 1:** Run the pipeline with `--viz` (any population code):
```bash
bash clsa_regenie_step1_pipeline.sh \
  --bfile /data/clsa_gen_v3 --links linking_key.csv --pheno phenotype.csv \
  --viz --pop-code 1
```

**Step 2:** Open `pipeline_tmp/pca_ancestry.png`

**Step 3:** Identify the PC1 value that cleanly separates your target cluster from the rest

**Step 4:** Re-run with `--pca-cut <your value>`

| Population | Approximate `--pca-cut` in CLSA |
|-----------|-------------------------------|
| Caucasian (code 1) | `0.012` (default) |
| Black/African (code 3) | `~-0.02` (left of plot) |
| Other (code 4) | Inspect plot — heterogeneous |

---

### Using 1000 Genomes as reference

For a more rigorous, reproducible ancestry assignment (not relying on self-report), the gold standard is to **project your cohort onto 1000 Genomes reference populations**.

**Download 1000 Genomes reference (free):**

```bash
# GRCh37/hg19 — ~60 GB full VCF
wget ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.vcf.gz

# Or use the pre-formatted PLINK files from the Broad Institute (~2 GB)
wget https://www.broadinstitute.org/files/shared/1000genomes/hapmap3_r1_b37_fwd_consensus.qc.poly.recode.bim
```

**The 5 super-populations:**

| Code | Population | N reference individuals |
|------|-----------|------------------------|
| `EUR` | European | 503 |
| `AFR` | African | 661 |
| `EAS` | East Asian | 504 |
| `SAS` | South Asian | 489 |
| `AMR` | Admixed American | 347 |

**Workflow overview:**

```bash
# 1. Find overlapping SNPs between your cohort and 1000 Genomes
plink1.9 --bfile your_cohort --bfile2 1kg_reference \
  --make-bed --extract overlap_snps.txt --out merged_temp

# 2. Merge datasets
plink1.9 --bfile your_cohort_pruned \
  --bmerge 1kg_reference_pruned \
  --make-bed --out merged

# 3. Run PCA on merged dataset
plink1.9 --bfile merged --pca --out merged_pca

# 4. In R: plot PCA, use 1000G individuals as labeled anchors
#    to define cluster boundaries for each super-population
```

This approach lets you define `--pca-cut` based on the known positions of the 1000G reference clusters rather than self-reported ethnicity alone.

---

## Output Files

```
<OUT>.bed                  ← Main output: PLINK binary genotype file
<OUT>.bim                  ← Variant information (chr, pos, alleles)
<OUT>.fam                  ← Sample information (FID, IID, sex, phenotype)

pipeline_tmp/
  exclude_ibd.txt          ← List of related individuals removed (FID IID)
  caucasians.txt           ← List of ancestry-filtered individuals (FID IID)
  s5_pca.eigenvec          ← PCA eigenvectors — use as covariates in REGENIE step 2
  s5_pca.eigenval          ← Variance explained by each PC
  pca_ancestry.png         ← PCA scatter plot colored by ancestry (if --viz)
  *.log                    ← PLINK log files for each step
```

> **Important:** `s5_pca.eigenvec` is computed on the full cohort **before** ancestry filtering. For REGENIE step 2, extract only the rows corresponding to your final sample list, or recompute PCA on the filtered set.

---

## Using the Output with REGENIE

### Step 1 — Fit null model (uses this pipeline's output)

```bash
regenie \
  --step 1 \
  --bed <OUT> \
  --phenoFile phenotypes.txt \
  --covarFile covariates.txt \
  --bsize 1000 \
  --out regenie_step1
```

### Step 2 — Association testing (uses imputed/full genotypes)

```bash
regenie \
  --step 2 \
  --bgen imputed_chr{1..22}.bgen \
  --phenoFile phenotypes.txt \
  --covarFile covariates.txt \
  --pred regenie_step1_pred.list \
  --bsize 400 \
  --out regenie_step2
```

### Recommended covariates file

```
FID  IID  AGE  SEX  PC1  PC2  PC3  PC4  PC5  PC6  PC7  PC8  PC9  PC10
...
```

Extract PCs for your final samples:

```bash
# Get the FIDs from the final .fam file
cut -d' ' -f1 <OUT>.fam > final_samples.txt

# Filter eigenvec to only keep final samples
awk 'NR==FNR{a[$1]=1; next} $1 in a' \
  final_samples.txt pipeline_tmp/s5_pca.eigenvec \
  > covariates_pca.txt
```

---

## Expected Numbers (CLSA reference)

Use these as sanity checks. If your numbers differ substantially, inspect the log files.

| Step | Expected count | What it means |
|------|---------------|---------------|
| Tag SNPs (step 1) | ~135,000 | Normal range: 100k–150k |
| Total SNPs available | ~380,000 | CLSA v3 array |
| Related individuals removed | ~1,200 | ~4–5% of cohort |
| PCA individuals | ~25,400 | After IBD removal |
| Caucasian individuals | ~19,923 | ~83% of genotyped CLSA |
| Final autosomal SNPs | ~131,000 | Ready for REGENIE |

---

## Troubleshooting

**`PLINK not found`**
```bash
# Specify full path
--plink /home/user/tools/plink1.9
# Or add to PATH
export PATH=$PATH:/home/user/tools/
```

**`Cannot find DXA_ETHNICITY column`**
```bash
# Check column names in your phenotype file
head -1 your_phenotype.csv | tr ',' '\n' | grep -i ethn
# Then rename the column or modify the grep in the R section of the script
```

**`IBD step runs out of memory`**
```bash
# The --genome flag is memory-intensive
# If it crashes, try limiting to a subset for testing:
plink1.9 --bfile s2_tagged --genome --min 0.05 --out s3_ibd
# The --min 0.05 flag only outputs pairs with PI_HAT > 0.05 (saves RAM)
```

**`PCA step killed (out of memory)`**
```bash
# Check available RAM
free -h
# PLINK PCA needs ~(N_samples × N_SNPs × 8 bytes) RAM
# For 25,000 × 135,000 ≈ 27 GB
# Reduce SNPs further if needed:
--ld-r2 0.1   # More aggressive LD pruning → fewer SNPs
```

**`PCA plot shows no clear clusters`**
```bash
# Your cohort may already be homogeneous, or PC1 may not be the right axis
# Try plotting PC1 vs PC3, or PC2 vs PC3:
# Modify the R script in Step 6: change J[,5], J[,6] to J[,5], J[,7]
```

**`Very few individuals in target population`**
```bash
# Check the distribution of ethnicity codes:
Rscript -e "
  d <- read.csv('your_phenotype.csv')
  print(table(d[['DXA_ETHNICITY_COF1']]))"
# Also check your --pca-cut: if too strict, most individuals are excluded
# Try --pca-cut 0.05 to be more permissive, then tighten after inspecting the plot
```

**`run-IBD-QC.pl not found`**  
The script path is hardcoded. Update line ~140 in the pipeline:
```bash
perl /your/path/to/run-IBD-QC.pl "${WORKDIR}/s3_ibd"
```

---

## Glossary

| Term | Definition |
|------|-----------|
| **GWAS** | Genome-Wide Association Study — statistical test of association between genetic variants and a phenotype across the genome |
| **REGENIE** | Whole-genome regression software using a mixed-model approach, designed for biobank-scale datasets |
| **PLINK 1.9** | Standard toolkit for manipulation and QC of genotype data |
| **SNP** | Single Nucleotide Polymorphism — a single base-pair variation in the genome |
| **MAF** | Minor Allele Frequency — frequency of the less common allele. Filtering at 5% removes rare variants |
| **GENO** | Per-SNP missingness rate. A SNP with GENO > 5% has too much missing data to be reliable |
| **HWE** | Hardy-Weinberg Equilibrium — the expected genotype frequency distribution in a random-mating population. Deviations suggest genotyping errors |
| **LD Pruning** | Removing SNPs in high linkage disequilibrium to retain independent variants |
| **r²** | Squared correlation between two SNPs — measures linkage disequilibrium |
| **Tag SNP** | A representative SNP for a block of correlated SNPs |
| **IBD** | Identity By Descent — proportion of genome inherited from a common ancestor. Used to measure relatedness |
| **PI_HAT** | Overall IBD estimate between two individuals. > 0.1875 indicates 2nd-degree or closer relationship |
| **PCA** | Principal Component Analysis — decomposes genomic variation into orthogonal axes |
| **PC1 / PC2** | First and second principal components — typically capture the largest axes of population structure |
| **Eigenvector** | Individual coordinates on PCA axes (used as covariates in GWAS to control for population stratification) |
| **Eigenvalue** | Variance explained by each PC |
| **Linking Key** | File mapping GWAS IDs to clinical/phenotype IDs in the CLSA |
| **DXA_ETHNICITY** | CLSA variable for self-reported ethnicity (1=White, 2=Asian, 3=Black, 4=Other) |
| **Autosome** | Chromosomes 1–22 (non-sex chromosomes). Sex chromosomes are excluded here |
| **1000 Genomes** | Public reference panel of 2,504 individuals from 26 worldwide populations, used for ancestry reference |

---

*Pipeline developed based on CLSA genomics data (v3). For questions about CLSA data access: [clsa-elcv.ca](https://www.clsa-elcv.ca).*
