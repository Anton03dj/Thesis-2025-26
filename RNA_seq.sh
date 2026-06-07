# 1. Load Conda Environment
module load cluster/genius/batch
module load Miniconda3/4.12.0
source activate /data/leuven/362/vsc36216/miniconda3/envs/rna_env

# 2. Define Paths
FASTQ_DIR="/scratch/leuven/362/vsc36216/Daphnia/Scopolamine_RNA/fastq"
INDEX="/scratch/leuven/362/vsc36216/Daphnia/REF_genome/new_index/Dmagna_new_index"
OUT_DIR="/scratch/leuven/362/vsc36216/Daphnia/Scopolamine_RNA/aligned"
mkdir -p $OUT_DIR
mkdir -p logs

# 3. Get the Sample ID from the line number matching the Array Task ID
SAMPLE_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $FASTQ_DIR/rna_samples.txt)

echo "Mapping Sample: $SAMPLE_ID"

# 4. Run HISAT2
# We use --dta for downstream compatibility with assembly/quantification
hisat2 -x "$INDEX" \
       -1 "${FASTQ_DIR}/${SAMPLE_ID}_1.fastq.gz" \
       -2 "${FASTQ_DIR}/${SAMPLE_ID}_2.fastq.gz" \
       -p 32 \
       -S "${OUT_DIR}/${SAMPLE_ID}.sam"

# 5. Convert to Sorted BAM
samtools view -bS "${OUT_DIR}/${SAMPLE_ID}.sam" | \
samtools sort -@ 12 -o "${OUT_DIR}/${SAMPLE_ID}_sorted.bam"

# 6. Cleanup and Index
rm "${OUT_DIR}/${SAMPLE_ID}.sam"
samtools index "${OUT_DIR}/${SAMPLE_ID}_sorted.bam"

# 7. Extract alignment statistics and append to summary report
ALIGNMENT_RATE=$(grep "overall alignment rate" logs/hisat_${SLURM_ARRAY_TASK_ID}.err | awk '{print $1}')
echo "${SAMPLE_ID}: ${ALIGNMENT_RATE}" >> alignment_summary.txt
