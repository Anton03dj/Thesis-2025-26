#!/bin/bash -l
#SBATCH --cluster=genius
#SBATCH --job-name GWAS_pipeline
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --time=24:00:00
#SBATCH -A lp_svbelleghem
#SBATCH -o logs/%x.%j.out
#SBATCH -e logs/%x.%j.err

set -eo pipefail

########################################
# GLOBAL SETTINGS
########################################
THREADS=${SLURM_CPUS_PER_TASK:-8}
export OMP_NUM_THREADS=$THREADS

PLINK_FLAGS="--allow-extra-chr --allow-no-sex"

LOG_DIR="logs"
TMP_DIR="tmp"
mkdir -p "$LOG_DIR" "$TMP_DIR" kinship_matrix gemma_results

########################################
# LOGGING
########################################
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
die() { echo "[ERROR] $*" >&2; exit 1; }

########################################
# ENVIRONMENT
########################################
module purge
module load cluster/wice/batch
module load BCFtools/1.15.1-GCC-11.3.0
module load PLINK/2.0.0-a.6.9-gfbf-2024a

source /data/leuven/362/vsc36216/miniconda3/etc/profile.d/conda.sh
conda activate bio_env || die "Conda activation failed"

########################################
# INPUTS
########################################
VCF_ORIG="/scratch/leuven/362/vsc36216/Daphnia/GWAS/VCF_pilot/changed_wouter/GWAS_experiment.final.vcf.gz"
VCF_RENAMED="/scratch/leuven/362/vsc36216/Daphnia/GWAS/VCF_pilot/tmp/GWAS_experiment.final.renamed.vcf.gz"
VCF="$VCF_RENAMED"
PHENO="/scratch/leuven/362/vsc36216/Daphnia/GWAS/VCF_pilot/phenotypes/phenotype_file.txt"
PHENO_COL="phenotype"

[ -f "$VCF" ] || die "Renamed VCF not found at $VCF. Run: bcftools reheader -s sample_rename_mapping.txt -o tmp/GWAS_experiment.final.renamed.vcf.gz $VCF_ORIG"
[ -f "$PHENO" ] || die "Phenotype file not found"

# Derive unique run name from phenotype filename
PHENO_BASENAME=$(basename "$PHENO")
PHENO_PREFIX=$(echo "$PHENO_BASENAME" | sed -E 's/\.[^.]*$//')
RESULTS_DIR="$PHENO_PREFIX"
GEMMA_RESULTS_DIR="gemma_results/$RESULTS_DIR"
mkdir -p "$RESULTS_DIR" "$GEMMA_RESULTS_DIR"

log "Pipeline started"
log "Run ID: $RESULTS_DIR | GEMMA output: $GEMMA_RESULTS_DIR"

########################################
# CLEANUP: Remove stale intermediate files
########################################
log "Cleaning up old intermediate files"
rm -f merged_base.* subset_*.* gwas_input_*.* pca_*.* covariates_*.txt basement*.nosex

########################################
# STEP 1: VERIFY RENAMED VCF IS INDEXED
########################################
if [ ! -f "$VCF.csi" ]; then
  log "Indexing renamed VCF"
  bcftools index -t "$VCF" || die "Failed to index VCF"
fi

[ -f "$VCF" ] || die "Renamed VCF file missing"
[ -f "$VCF.csi" ] || die "VCF index missing"

########################################
# STEP 2: SAMPLE VALIDATION
########################################
log "Checking sample overlap"

bcftools query -l "$VCF" | sort > "$TMP_DIR/vcf_samples.txt"
awk '
BEGIN{FS="[ \t]+"}
NR==1{
  for(i=1;i<=NF;i++) if($i=="IID") id=i
  if(!id) id=2
  next
}
{
  sample=$id
  print sample
}
' "$PHENO" | sort > "$TMP_DIR/pheno_samples.txt"

N_COMMON=$(comm -12 "$TMP_DIR/pheno_samples.txt" "$TMP_DIR/vcf_samples.txt" | wc -l)
log "Common samples: $N_COMMON"

[ "$N_COMMON" -gt 10 ] || die "Too few overlapping samples"

########################################
# STEP 3: VCF → PLINK
########################################
if [ ! -f merged_base.bed ]; then
  log "Converting VCF to PLINK"

  plink \
    --vcf "$VCF" \
    $PLINK_FLAGS \
    --const-fid \
    --threads $THREADS \
    --make-bed \
    --out merged_base \
    >> $LOG_DIR/step3_plink.log 2>&1 || die "PLINK conversion failed (see $LOG_DIR/step3_plink.log)"
fi

[ -f merged_base.bed ] || die "PLINK output file not created"

########################################
# STEP 4: CLEAN PHENOTYPE + KEEP
########################################
log "Preparing phenotype + keep file"

awk -v phcol="$PHENO_COL" -v keepfile="keep_${RESULTS_DIR}.txt" '
BEGIN{FS="[ \t]+"; OFS="\t"}
NR==1{
  for(i=1;i<=NF;i++){
    if($i=="IID") id=i
    if($i==phcol) p=i
  }
  if(!id || !p){
    print "Missing IID or phenotype column in phenotype file" > "/dev/stderr"
    exit 1
  }
  print "FID","IID","PHENO"
  next
}
{
  sample=$id
  val=$p
  if(val!="" && val!="NA" && val!="-9"){
    print 0, sample, val
    print 0, sample > keepfile
  }
}
' "$PHENO" > pheno_clean_${RESULTS_DIR}.txt

[ -s keep_${RESULTS_DIR}.txt ] || die "Empty keep file"
[ -s pheno_clean_${RESULTS_DIR}.txt ] || die "Empty phenotype file"

########################################
# STEP 5: SUBSET
########################################
if [ ! -f subset_${RESULTS_DIR}.bed ]; then
  log "Subsetting dataset"

  plink \
    --bfile merged_base \
    --keep keep_${RESULTS_DIR}.txt \
    $PLINK_FLAGS \
    --threads $THREADS \
    --make-bed \
    --out subset_${RESULTS_DIR} \
    &> $LOG_DIR/step5_subset.log
fi

[ -f subset_${RESULTS_DIR}.bed ] || die "Step 5 failed: subset_${RESULTS_DIR}.bed not created (see $LOG_DIR/step5_subset.log)"
[ -f subset_${RESULTS_DIR}.fam ] || die "Step 5 failed: subset_${RESULTS_DIR}.fam not created (see $LOG_DIR/step5_subset.log)"

########################################
# STEP 6: ADD PHENOTYPE
########################################
if [ ! -f gwas_input_${RESULTS_DIR}.bed ]; then
  log "Adding phenotype"

  plink \
    --bfile subset_${RESULTS_DIR} \
    --pheno pheno_clean_${RESULTS_DIR}.txt \
    $PLINK_FLAGS \
    --threads $THREADS \
    --make-bed \
    --out gwas_input_${RESULTS_DIR} \
    &> $LOG_DIR/step6_pheno.log
fi

[ -f gwas_input_${RESULTS_DIR}.bed ] || die "Step 6 failed: gwas_input_${RESULTS_DIR}.bed not created (see $LOG_DIR/step6_pheno.log)"
[ -f gwas_input_${RESULTS_DIR}.fam ] || die "Step 6 failed: gwas_input_${RESULTS_DIR}.fam not created (see $LOG_DIR/step6_pheno.log)"

########################################
# VALIDATION BEFORE PCA
########################################
log "Checking phenotype loaded"

awk '$6 != -9' gwas_input_${RESULTS_DIR}.fam | wc -l > $TMP_DIR/n_pheno.txt
N_PHENO=$(cat $TMP_DIR/n_pheno.txt)

log "Samples with phenotype: $N_PHENO"
[ "$N_PHENO" -gt 10 ] || die "Phenotype not loaded correctly"

########################################
# STEP 7: PCA
########################################
if [ ! -f pca_${RESULTS_DIR}.eigenvec ]; then
  log "Running PCA"

  plink \
    --bfile gwas_input_${RESULTS_DIR} \
    --pca 4 \
    $PLINK_FLAGS \
    --threads $THREADS \
    --out pca_${RESULTS_DIR} \
    &> $LOG_DIR/step7_pca.log
fi

########################################
# STEP 8: COVARIATES (SAFE ALIGNMENT)
########################################
log "Formatting covariates"

paste \
  <(awk '{print $1, $2}' gwas_input_${RESULTS_DIR}.fam) \
  pca_${RESULTS_DIR}.eigenvec | \
awk '{print $5, $6, $7, $8}' > covariates_${RESULTS_DIR}.txt

########################################
# VALIDATION BEFORE GEMMA
########################################
log "Validating GEMMA inputs"

N_FAM=$(wc -l < gwas_input_${RESULTS_DIR}.fam)
N_COV=$(wc -l < covariates_${RESULTS_DIR}.txt)

log "FAM: $N_FAM | COV: $N_COV"

[ "$N_FAM" -eq "$N_COV" ] || die "Covariate mismatch"

########################################
# STEP 9: KINSHIP
########################################
if [ ! -f kinship_matrix/gwas_input_${RESULTS_DIR}.cXX.txt ]; then
  log "Computing kinship"

  gemma \
    -bfile gwas_input_${RESULTS_DIR} \
    -gk 1 \
    -outdir kinship_matrix \
    -o gwas_input_${RESULTS_DIR} \
    &> $LOG_DIR/step9_kinship.log
fi

########################################
# STEP 10: GWAS
########################################
log "Running GEMMA GWAS"

gemma \
  -bfile gwas_input_${RESULTS_DIR} \
  -k kinship_matrix/gwas_input_${RESULTS_DIR}.cXX.txt \
  -c covariates_${RESULTS_DIR}.txt \
  -lmm 4 \
  -outdir "$GEMMA_RESULTS_DIR" \
  -o "$RESULTS_DIR" \
  &> $LOG_DIR/step10_gwas.log

########################################
# DONE
########################################
log "Pipeline completed successfully"