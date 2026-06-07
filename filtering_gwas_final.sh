#!/bin/bash
#SBATCH --cluster=genius
#SBATCH -A lp_edu_evol_quant_genetics
#SBATCH --job-name=vcf_filter_qc
#SBATCH --output=logs/vcf_filter_Wouter_%j.out
#SBATCH --error=logs/vcf_filter_Wouter_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G

# =============================================================================
# GWAS VCF Filtering Pipeline
# Applies genotype-level and variant-level filters to a raw VCF file
#
# Dependencies: bcftools, plink2
# Usage: sbatch gwas_vcf_filter.sh
# =============================================================================

set -euo pipefail

mkdir -p logs

module load cluster/genius/batch
module load GCC/12.3.0
module load HTSlib/1.18-GCC-12.3.0
module load BCFtools/1.18-GCC-12.3.0
module load PLINK/2.0.0-a.6.9-gfbf-2024a

# -----------------------------------------------------------------------------
# INPUT / OUTPUT
# -----------------------------------------------------------------------------
INPUT_VCF="/scratch/leuven/362/vsc36216/Daphnia/GWAS/VCF_pilot/gwas_experiment.vcf.gz"
OUT_PREFIX="/scratch/leuven/362/vsc36216/Daphnia/GWAS/VCF_pilot/changed_wouter"

# -----------------------------------------------------------------------------
# FILTER THRESHOLDS — edit these to suit your cohort
# -----------------------------------------------------------------------------

# Genotype-level mask
GQ_MIN=20           # Minimum genotype quality score
DP_MIN=8            # Minimum read depth per genotype
DP_MAX=200          # Maximum read depth (flags duplicated regions)

# Variant-level
MISS_MAX=0.25       # Maximum missingness per variant (25%)

# -----------------------------------------------------------------------------
# STEP 1: Early biallelic SNP filter
# Restrict to strictly biallelic SNPs right away (-m2 -M2 -v snps)
# This avoids carrying multiallelic or indel sites through the entire pipeline,
# saving compute at every subsequent step. GEMMA is known to behave poorly
# with multiallelic sites even after splitting, so we exclude them outright.
# -----------------------------------------------------------------------------
echo "=== STEP 1: Early biallelic SNP filter ==="

BIALLELIC_VCF="${OUT_PREFIX}.biallelic_snps.vcf.gz"

bcftools view \
  --threads "${SLURM_CPUS_PER_TASK}" \
  -m2 -M2 \
  -v snps \
  -f "PASS,." \
  -O z -o "${BIALLELIC_VCF}" \
  "${INPUT_VCF}"

bcftools index --tbi "${BIALLELIC_VCF}"

N_BEFORE=$(bcftools stats "${BIALLELIC_VCF}" | grep "^SN" | grep "number of SNPs" | cut -f4)
echo "Biallelic SNPs entering pipeline: ${N_BEFORE}"

# -----------------------------------------------------------------------------
# STEP 2: Genotype-level masking with bcftools +setGT
# Mask individual genotypes to missing (./.) per sample where they fail
# DP or GQ thresholds. Sites are retained; only the failing sample's GT
# is nullified. This is the correct per-genotype approach for multi-sample
# VCFs — bcftools filter -e operates at the site level and would drop the
# whole record
# -----------------------------------------------------------------------------
echo ""
echo "=== STEP 2: Genotype-level masking ==="

GENO_FILTERED="${OUT_PREFIX}.geno_filtered.vcf.gz"

bcftools +setGT \
  --threads "${SLURM_CPUS_PER_TASK}" \
  "${BIALLELIC_VCF}" \
  -O z -o "${GENO_FILTERED}" \
  -- \
  -t q \
  -n . \
  -i "FMT/GQ < ${GQ_MIN} || FMT/DP < ${DP_MIN} || FMT/DP > ${DP_MAX}"

bcftools index --tbi "${GENO_FILTERED}"

echo "Genotype-level masking complete: ${GENO_FILTERED}"

# -----------------------------------------------------------------------------
# STEP 3: Convert to PLINK2 format for missingness filters
# -----------------------------------------------------------------------------
echo ""
echo "=== STEP 3: Converting to PLINK2 format ==="

plink2 \
  --vcf "${GENO_FILTERED}" \
  --double-id \
  --vcf-half-call missing \
  --make-pgen \
  --out "${OUT_PREFIX}.plink" \
  --threads "${SLURM_CPUS_PER_TASK}"

# -----------------------------------------------------------------------------
# STEP 4: Variant-level filters in PLINK2
# Missingness
# -----------------------------------------------------------------------------
echo ""
echo "=== STEP 4: Variant-level filters (missingness) ==="

plink2 \
  --pfile "${OUT_PREFIX}.plink" \
  --geno "${MISS_MAX}" \
  --make-pgen \
  --out "${OUT_PREFIX}.filtered" \
  --threads "${SLURM_CPUS_PER_TASK}"

# -----------------------------------------------------------------------------
# STEP 5: Export final filtered VCF
# -----------------------------------------------------------------------------
echo ""
echo "=== STEP 5: Exporting filtered VCF ==="

plink2 \
  --pfile "${OUT_PREFIX}.filtered" \
  --export vcf bgz id-delim=_ \
  --out "${OUT_PREFIX}.final" \
  --threads "${SLURM_CPUS_PER_TASK}"

bcftools index --tbi "${OUT_PREFIX}.final.vcf.gz"

# -----------------------------------------------------------------------------
# STEP 6: Summary statistics
# -----------------------------------------------------------------------------
echo ""
echo "=== STEP 6: Filter summary ==="

N_AFTER=$(bcftools stats "${OUT_PREFIX}.final.vcf.gz" | grep "^SN" | grep "number of SNPs" | cut -f4)
N_SAMPLES=$(bcftools query -l "${OUT_PREFIX}.final.vcf.gz" | wc -l)

echo "----------------------------------------"
echo "  SNPs before filtering : ${N_BEFORE}"
echo "  SNPs after filtering  : ${N_AFTER}"
echo "  Samples retained      : ${N_SAMPLES}"
echo "  Final VCF             : ${OUT_PREFIX}.final.vcf.gz"
echo "----------------------------------------"

# Generate a bcftools stats report for QC review
bcftools stats "${OUT_PREFIX}.final.vcf.gz" > "${OUT_PREFIX}.final.stats.txt"
echo "Full stats written to: ${OUT_PREFIX}.final.stats.txt"

echo ""
echo "=== Pipeline complete ==="