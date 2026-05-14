#!/bin/bash
# =============================================================================
# DEPRECATED — DO NOT USE
# -----------------------------------------------------------------------------
# This script downloads HPRC methylation BEDs aligned to the *hifiasm*
# assemblies, which use fragmented contigs and do not match the coordinate
# system used by the rest of this project (verkko, from Pille Hallast).
# Outputs from this script (methylation_beds/) are coordinate-incompatible
# with our region annotations and should not be used for analysis.
#
# The current pipeline fetches verkko-assembled BAMs via Globus and processes
# them with run_modkit_pileup.sh to produce modkit_beds_cpg/.
#
# Kept in the repo as a record of the early HPRC-direct approach.
# =============================================================================
# AWSChrYDL.sh - HPRC Y Chromosome Data Download Script
# =============================================================================
#
# DESCRIPTION:
#   Downloads gene annotations, chromosome mappings, and detailed methylation
#   BED files for specified HPRC samples. Designed for Y chromosome methylation
#   analysis - use with samples from ychrIDs.csv (confirmed male samples).
#
# USAGE:
#   ./AWSChrYDL.sh <sample1> [sample2] [sample3] ...
#
#   Examples:
#     ./AWSChrYDL.sh HG02984 HG02647 HG02668 NA19043 HG03225
#     ./AWSChrYDL.sh HG01192 HG01261 HG02015
#
#   To find available samples, probe S3 with:
#     aws s3 ls --no-sign-request s3://human-pangenomics/submissions/DC27718F-5F38-43B0-9A78-270F395F13E8--INT_ASM_PRODUCTION/<SAMPLE_ID>/
#
# INPUT:
#   - Sample IDs as command-line arguments (e.g., HG02984, NA19043)
#   - Sample IDs should be from ychrIDs.csv for Y chromosome analysis
#
# CONTEXT:
#   This script supports gene-level differential methylation analysis
#   between maternal and paternal haplotypes. Direct position-based comparison
#   is NOT possible because each HPRC sample has its own personalized assembly
#   (position X on mat ≠ position X on pat). Instead, we compare methylation
#   by gene name using CAT annotations.
#
# DATA SOURCES (as of Dec 2025):
#   - GFF3 & chromAlias: s3://human-pangenomics/working/HPRC/${sample}/...
#   - Methylation BEDs:  s3://human-pangenomics/submissions/DC27718F-.../
#     (NOT in working/ directory - see notes in section 3)
#
# OUTPUTS:
#   annotations/gff3/           - CAT gene annotations (~60MB each, gzipped)
#   annotations/chrom_alias/    - Contig→chromosome mappings
#   methylation_beds/           - Per-CpG methylation values (~2.9GB each)
#
# LOG FILE: download_YYYYMMDD_HHMMSS.log (created in current directory)
#
# MODIFIED: Dec 2025 - Changed from hardcoded samples to command-line input
# =============================================================================

set -e

# -----------------------------------------------------------------------------
# Usage check
# -----------------------------------------------------------------------------
if [ $# -eq 0 ]; then
    echo "Error: No sample IDs provided."
    echo ""
    echo "Usage: $0 <sample1> [sample2] [sample3] ..."
    echo ""
    echo "Example: $0 HG02984 HG02647 HG02668 NA19043 HG03225"
    echo ""
    echo "Sample IDs should be from ychrIDs.csv for Y chromosome analysis."
    echo "Available Y chromosome samples can be found by probing S3."
    exit 1
fi

# -----------------------------------------------------------------------------
# Logging setup
# -----------------------------------------------------------------------------
LOGFILE="download_$(date +%Y%m%d_%H%M%S).log"

log() {
    local msg="[$(date '+%Y-%m-%d %H:%M:%S')] $1"
    echo "$msg" >> "$LOGFILE"
}

log_both() {
    local msg="$1"
    echo "$msg"
    log "$msg"
}

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------
SAMPLES=("$@")
HAPS=("mat" "pat")

# Counters for summary
GFF3_OK=0; GFF3_SKIP=0; GFF3_FAIL=0
ALIAS_OK=0; ALIAS_SKIP=0; ALIAS_FAIL=0
BED_OK=0; BED_SKIP=0; BED_FAIL=0

# -----------------------------------------------------------------------------
# Initialize
# -----------------------------------------------------------------------------
log "========== SCRIPT START =========="
log "Working directory: $(pwd)"
log "Samples: ${SAMPLES[*]}"
log "Haplotypes: ${HAPS[*]}"

mkdir -p annotations/gff3
mkdir -p annotations/chrom_alias
mkdir -p methylation_beds

echo "=============================================="
echo "HPRC Y Chromosome Data Download"
echo "=============================================="
echo "Log file: $LOGFILE"
echo "Samples: ${SAMPLES[*]}"
echo ""

# -----------------------------------------------------------------------------
# 1. Download CAT Gene Annotations (GFF3)
# -----------------------------------------------------------------------------
# CAT = Comparative Annotation Toolkit - gene annotations lifted to each assembly
# Contains: genes, transcripts, exons, CDS with coordinates in assembly space
# Use gene_id/gene_name to match across haplotypes (coordinates differ)
# -----------------------------------------------------------------------------
echo "[1/3] Downloading CAT gene annotations (GFF3)..."
log "--- Section 1: GFF3 annotations ---"

for sample in "${SAMPLES[@]}"; do
    for hap in "${HAPS[@]}"; do
        outfile="annotations/gff3/${sample}_${hap}_cat_v1.1.gff3.gz"
        s3path="s3://human-pangenomics/working/HPRC/${sample}/assemblies/release2/annotation/cat/${sample}_${hap}_hprc_r2_v1.0.1_cat_v1.1.gff3.gz"

        if [[ -f "$outfile" ]]; then
            echo "  SKIP: $outfile (already exists)"
            log "SKIP ${sample}_${hap} GFF3 - file exists ($(du -h "$outfile" | cut -f1))"
            ((++GFF3_SKIP))
            continue
        fi

        echo "  Downloading: ${sample}_${hap} GFF3..."
        log "DOWNLOADING ${sample}_${hap} GFF3 from $s3path"

        if aws s3 cp --no-sign-request --region us-west-2 "$s3path" "$outfile" 2>/dev/null; then
            log "OK ${sample}_${hap} GFF3 - $(du -h "$outfile" | cut -f1)"
            ((++GFF3_OK))
        else
            echo "    WARNING: Failed to download $s3path"
            log "FAIL ${sample}_${hap} GFF3 - download failed"
            ((++GFF3_FAIL))
        fi
    done
done

echo ""

# -----------------------------------------------------------------------------
# 2. Download Chromosome Alias Files
# -----------------------------------------------------------------------------
# Maps contig names (e.g., HG00408#2#CM085965.1) to chromosome names (e.g., chr2)
# Format: TSV with columns: assembly_name, ucsc_name, genbank_accession
# Needed because BigWig/BED files use assembly contig names, not chr1/chr2/etc.
# IMPORTANT for Y chromosome: Check for chrY mappings to identify male samples
# -----------------------------------------------------------------------------
echo "[2/3] Downloading chromosome alias mappings..."
log "--- Section 2: Chromosome alias files ---"

for sample in "${SAMPLES[@]}"; do
    for hap in "${HAPS[@]}"; do
        outfile="annotations/chrom_alias/${sample}_${hap}.chromAlias.txt"
        s3path="s3://human-pangenomics/working/HPRC/${sample}/assemblies/release2/annotation/chrom_assignment/${sample}_${hap}_hprc_r2_v1.0.1.chromAlias.txt"

        if [[ -f "$outfile" ]]; then
            echo "  SKIP: $outfile (already exists)"
            log "SKIP ${sample}_${hap} chromAlias - file exists ($(du -h "$outfile" | cut -f1))"
            ((++ALIAS_SKIP))
            continue
        fi

        echo "  Downloading: ${sample}_${hap} chromAlias..."
        log "DOWNLOADING ${sample}_${hap} chromAlias from $s3path"

        if aws s3 cp --no-sign-request --region us-west-2 "$s3path" "$outfile" 2>/dev/null; then
            log "OK ${sample}_${hap} chromAlias - $(du -h "$outfile" | cut -f1)"
            ((++ALIAS_OK))
        else
            echo "    WARNING: Failed to download $s3path"
            log "FAIL ${sample}_${hap} chromAlias - download failed"
            ((++ALIAS_FAIL))
        fi
    done
done

echo ""

# -----------------------------------------------------------------------------
# 3. Download Detailed Methylation BED Files
# -----------------------------------------------------------------------------
#
# PATH DISCOVERY NOTES (Dec 2025):
# --------------------------------
# EXPECTED PATH (per HPRC documentation pattern for BigWigs):
#   s3://human-pangenomics/working/HPRC/${sample}/assemblies/release2/annotation/methylation/ont/${sample}_${hap}_..._CpG_pileup.bed.gz
#
# ACTUAL RESULT: This path does NOT exist. The working/HPRC/.../methylation/ont/
# directory only contains BigWig files (.5mC.bigwig), NOT the detailed BED files.
#
# ACTUAL PATH FOUND (via recursive S3 search):
#   s3://human-pangenomics/submissions/DC27718F-5F38-43B0-9A78-270F395F13E8--INT_ASM_PRODUCTION/${sample}/assemblies/freeze_2/annotation/methylation/ont/${sample}_${hap}_hprc_r2_v1.0.1.R941_minimap2_2.28.CpG_pileup.bed
#
# KEY DIFFERENCES:
#   1. Base path is "submissions/" not "working/HPRC/"
#   2. Has UUID prefix: DC27718F-5F38-43B0-9A78-270F395F13E8--INT_ASM_PRODUCTION
#   3. Uses "freeze_2" not "release2"
#   4. Files are UNCOMPRESSED (~2.9GB each), not .bed.gz
#
# BED FILE FORMAT (13+ columns):
#   chrom start end mod_type coverage strand thick_start thick_end color
#   coverage2 meth_pct mod_count unmod_count ...
#   Each row = one CpG site with methylation level
#
# -----------------------------------------------------------------------------
echo "[3/3] Downloading detailed methylation BED files (CpG pileup)..."
echo ""
echo "  NOTE: These files are ~2.9GB each (uncompressed)."
echo "        Total download: ~$(( ${#SAMPLES[@]} * 2 * 3 ))GB for ${#SAMPLES[@]} samples."
echo "        Download may take a while depending on connection speed."
echo ""
log "--- Section 3: Methylation BED files ---"

S3_BASE="s3://human-pangenomics/submissions/DC27718F-5F38-43B0-9A78-270F395F13E8--INT_ASM_PRODUCTION"

for sample in "${SAMPLES[@]}"; do
    for hap in "${HAPS[@]}"; do
        outfile="methylation_beds/${sample}_${hap}.CpG_pileup.bed"
        s3path="${S3_BASE}/${sample}/assemblies/freeze_2/annotation/methylation/ont/${sample}_${hap}_hprc_r2_v1.0.1.R941_minimap2_2.28.CpG_pileup.bed"

        if [[ -f "$outfile" ]]; then
            echo "  SKIP: $outfile (already exists)"
            log "SKIP ${sample}_${hap} BED - file exists ($(du -h "$outfile" | cut -f1))"
            ((++BED_SKIP))
            continue
        fi

        echo "  Downloading: ${sample}_${hap} methylation BED (~2.9GB)..."
        log "DOWNLOADING ${sample}_${hap} BED from $s3path"

        if aws s3 cp --no-sign-request --region us-west-2 "$s3path" "$outfile"; then
            log "OK ${sample}_${hap} BED - $(du -h "$outfile" | cut -f1)"
            ((++BED_OK))
        else
            echo "    WARNING: Failed to download methylation BED for ${sample}_${hap}"
            log "FAIL ${sample}_${hap} BED - download failed from $s3path"
            ((++BED_FAIL))
        fi
    done
done

echo ""

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------
log "--- SUMMARY ---"
log "GFF3:      OK=$GFF3_OK  SKIP=$GFF3_SKIP  FAIL=$GFF3_FAIL"
log "chromAlias: OK=$ALIAS_OK  SKIP=$ALIAS_SKIP  FAIL=$ALIAS_FAIL"
log "BED:       OK=$BED_OK  SKIP=$BED_SKIP  FAIL=$BED_FAIL"
log "========== SCRIPT END =========="

echo "=============================================="
echo "Download Complete!"
echo "=============================================="
echo ""
echo "Summary:"
echo "  GFF3:       $GFF3_OK downloaded, $GFF3_SKIP skipped, $GFF3_FAIL failed"
echo "  chromAlias: $ALIAS_OK downloaded, $ALIAS_SKIP skipped, $ALIAS_FAIL failed"
echo "  BED:        $BED_OK downloaded, $BED_SKIP skipped, $BED_FAIL failed"
echo ""
echo "Directory structure:"
echo ""
echo "annotations/"
echo "├── gff3/                    # CAT gene annotations"
find annotations/gff3 -name "*.gff3.gz" 2>/dev/null | wc -l | xargs -I{} echo "│   └── {} files"
echo "└── chrom_alias/             # Contig → Chromosome mappings"
find annotations/chrom_alias -name "*.txt" 2>/dev/null | wc -l | xargs -I{} echo "    └── {} files"
echo ""
echo "methylation_beds/            # Detailed per-CpG methylation (~2.9GB each)"
find methylation_beds -name "*.bed" 2>/dev/null | wc -l | xargs -I{} echo "└── {} files"
echo ""
echo "Log file: $LOGFILE"
echo ""
echo "Next steps for Y chromosome analysis:"
echo "  1. Check chromAlias files for chrY mappings (paternal haplotypes)"
echo "  2. Extract Y chromosome CpG sites from methylation BEDs"
echo "  3. Run y_chromosome_methylation_eda.ipynb for analysis"
