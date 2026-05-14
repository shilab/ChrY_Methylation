#!/bin/bash
#
# Batch script to run modkit pileup on all BAM files
# Outputs bedMethyl files with per-site methylation fractions
#
# MODIFIED: Added FASTA lookup and CpG-aware pileup.
# - Uses per-sample chrY FASTA from download_Pille_FASTA (required for --cpg).
# - Runs modkit with --cpg --combine-strands --modified-bases C:m for CpG-only 5mC.
# - Writes outputs to a new directory to avoid mixing with non-CpG outputs.
# - Logs reference selection and skips samples missing FASTA/FAI or BAI.
# IMPORTANT LINES:
#   FASTA_DIRS: reference search roots
#   find_fasta(): selects per-sample reference FASTA
#   MODKIT_FLAGS: CpG-only pileup configuration
#

set -euo pipefail
shopt -s nullglob

# Configuration
BAM_DIR="/data/tomoya/251216_Methylation/download_Pille_bam"
OUT_DIR="/data/tomoya/251216_Methylation/modkit_beds_cpg"  # New CpG-only outputs
MODKIT="/data/tomoya/251216_Methylation/temp/dist_modkit_v0.6.0_68b540b/modkit"
FASTA_DIRS=(
  "/data/tomoya/251216_Methylation/download_Pille_FASTA/T2T_scratch_chrY_v2/chrY_assemblies"
  "/data/tomoya/251216_Methylation/download_Pille_FASTA/T2T_scratch_chrY_ceph_v1/chrY_assemblies"
  "/data/tomoya/251216_Methylation/download_Pille_FASTA/T2T_scratch_chrY_hgsvc_v1/chrY_assemblies"
)
THREADS_PER_JOB=4
MAX_PARALLEL=4
OUT_SUFFIX=".bedmethyl"
LOG_FILE="${OUT_DIR}/modkit_batch.log"
MODKIT_FLAGS=(--cpg --combine-strands --modified-bases C:m)  # CpG-only 5mC, per-site merged

# Create output directory
mkdir -p "$OUT_DIR"

# Start logging
echo "========================================" | tee -a "$LOG_FILE"
echo "modkit pileup batch started: $(date)" | tee -a "$LOG_FILE"
echo "========================================" | tee -a "$LOG_FILE"

# Count total BAMs
bam_files=( "$BAM_DIR"/*.bam )
total_bams=${#bam_files[@]}
echo "Found $total_bams BAM files to process" | tee -a "$LOG_FILE"
echo "Running up to $MAX_PARALLEL jobs in parallel" | tee -a "$LOG_FILE"

# Find a per-sample FASTA in the downloaded chrY assemblies.
find_fasta() {
    local sample="$1"
    local match=""
    local dir=""

    for dir in "${FASTA_DIRS[@]}"; do
        if [[ -d "$dir" ]]; then
            match=$(ls "$dir"/"${sample}".fa.gz \
                        "$dir"/"${sample}".fa \
                        "$dir"/"${sample}".fasta.gz \
                        "$dir"/"${sample}".fasta \
                        "$dir"/"${sample}".fna.gz \
                        "$dir"/"${sample}".fna 2>/dev/null | head -n 1 || true)
            if [[ -n "$match" ]]; then
                echo "$match"
                return 0
            fi
        fi
    done

    for dir in "${FASTA_DIRS[@]}"; do
        if [[ -d "$dir" ]]; then
            match=$(find "$dir" -maxdepth 3 -type f \( \
                -name "${sample}.fa.gz" -o -name "${sample}.fa" -o \
                -name "${sample}.fasta.gz" -o -name "${sample}.fasta" -o \
                -name "${sample}.fna.gz" -o -name "${sample}.fna" \
            \) | head -n 1 || true)
            if [[ -n "$match" ]]; then
                echo "$match"
                return 0
            fi
        fi
    done

    return 1
}

# Function to process a single BAM
process_bam() {
    local bam_file="$1"
    local sample=$(basename "$bam_file" .bam)
    local out_file="${OUT_DIR}/${sample}${OUT_SUFFIX}"
    local ref_fasta=""

    # Skip if output already exists
    if [[ -f "$out_file" ]]; then
        echo "[SKIP] $sample - output already exists" >> "$LOG_FILE"
        return 0
    fi

    echo "[START] $sample - $(date '+%H:%M:%S')" >> "$LOG_FILE"

    # Check for BAM index
    if [[ ! -f "${bam_file}.bai" && ! -f "${bam_file%.bam}.bai" ]]; then
        echo "[SKIP] $sample - missing BAM index (.bai)" >> "$LOG_FILE"
        return 0
    fi

    # Find reference FASTA (required for --cpg)
    ref_fasta=$(find_fasta "$sample" || true)
    if [[ -z "$ref_fasta" ]]; then
        echo "[SKIP] $sample - reference FASTA not found" >> "$LOG_FILE"
        return 0
    fi
    # Ensure an index exists for the exact reference filename
    # NOTE: This project uses only the bundled FASTA inputs which already ship with .gz.fai
    # files. If you ever introduce new references, avoid symlinking an uncompressed .fai to
    # a .gz FASTA; the offsets differ and CpG motif lookup can be wrong.
    if [[ ! -f "${ref_fasta}.fai" && ! -f "${ref_fasta%.gz}.fai" ]]; then
        echo "[SKIP] $sample - missing FASTA index (.fai) for $ref_fasta" >> "$LOG_FILE"
        return 0
    fi
    if [[ "${ref_fasta}" == *.gz && ! -f "${ref_fasta}.fai" && -f "${ref_fasta%.gz}.fai" ]]; then
        ln -sf "${ref_fasta%.gz}.fai" "${ref_fasta}.fai"
        echo "[INFO] $sample - linked ${ref_fasta}.fai -> ${ref_fasta%.gz}.fai" >> "$LOG_FILE"
    fi

    echo "[INFO] $sample - reference: $ref_fasta" >> "$LOG_FILE"

    # Run modkit pileup (CpG-only, combined strands, 5mC)
    if "$MODKIT" pileup "$bam_file" "$out_file" \
        --threads "$THREADS_PER_JOB" \
        --reference "$ref_fasta" \
        "${MODKIT_FLAGS[@]}" 2>> "${OUT_DIR}/${sample}.stderr"; then
        echo "[DONE] $sample - $(date '+%H:%M:%S')" >> "$LOG_FILE"
        rm -f "${OUT_DIR}/${sample}.stderr"
    else
        echo "[FAIL] $sample - see ${sample}.stderr" >> "$LOG_FILE"
        rm -f "$out_file"  # Remove partial output
        return 1
    fi
}

# Track running jobs
running_jobs=0
failed=0

for bam_file in "${bam_files[@]}"; do
    # Wait if we have max parallel jobs running
    while [[ $running_jobs -ge $MAX_PARALLEL ]]; do
        wait -n 2>/dev/null || true
        running_jobs=$((running_jobs - 1))
    done

    # Start new job in background
    process_bam "$bam_file" &
    running_jobs=$((running_jobs + 1))
done

# Wait for all remaining jobs
wait

# Summary
echo "========================================" | tee -a "$LOG_FILE"
echo "Batch completed: $(date)" | tee -a "$LOG_FILE"
output_files=( "$OUT_DIR"/*"${OUT_SUFFIX}" )
completed=${#output_files[@]}
echo "Completed: $completed / $total_bams samples" | tee -a "$LOG_FILE"

# Check for failures
stderr_files=( "$OUT_DIR"/*.stderr )
failed_count=${#stderr_files[@]}
if [[ $failed_count -gt 0 ]]; then
    echo "FAILURES: $failed_count samples failed (check .stderr files)" | tee -a "$LOG_FILE"
fi
echo "========================================" | tee -a "$LOG_FILE"
