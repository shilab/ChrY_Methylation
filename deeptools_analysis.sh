#!/bin/bash
# DeepTools-based methylation analysis
# ====================================
#
# This script uses deeptools to analyze BigWig methylation files.
# Requires: conda activate methylation
#
# Analyses:
# 1. Multi-sample correlation
# 2. Sample fingerprinting
# 3. Summary statistics
# 4. Profile comparisons

set -e

DOWNLOADS_DIR="downloads"
OUTPUT_DIR="deeptools_results"

mkdir -p $OUTPUT_DIR

echo "=== DeepTools Methylation Analysis ==="
echo ""

# Get all BigWig files
BIGWIG_FILES=$(ls $DOWNLOADS_DIR/*.bigwig | tr '\n' ' ')
echo "Found BigWig files:"
ls $DOWNLOADS_DIR/*.bigwig | xargs -n1 basename
echo ""

# 1. Multi-sample summary
echo "1. Computing summary statistics..."
multiBigwigSummary bins \
    -b $BIGWIG_FILES \
    -o $OUTPUT_DIR/methylation_summary.npz \
    --labels HG00408_mat HG00408_pat HG00597_mat HG00597_pat \
             HG01192_mat HG01192_pat HG01261_mat HG01261_pat \
             HG02015_mat HG02015_pat \
    --binSize 50000 \
    --numberOfProcessors max/2 \
    2>&1 | tail -5

echo "   Saved: $OUTPUT_DIR/methylation_summary.npz"

# 2. Correlation heatmap
echo ""
echo "2. Generating correlation heatmap..."
plotCorrelation \
    -in $OUTPUT_DIR/methylation_summary.npz \
    -c spearman \
    -p heatmap \
    --colorMap RdYlBu_r \
    --plotNumbers \
    --skipZeros \
    -o $OUTPUT_DIR/correlation_heatmap.pdf \
    --outFileCorMatrix $OUTPUT_DIR/correlation_matrix.tab

echo "   Saved: $OUTPUT_DIR/correlation_heatmap.pdf"
echo "   Saved: $OUTPUT_DIR/correlation_matrix.tab"

# 3. PCA plot
echo ""
echo "3. Generating PCA plot..."
plotPCA \
    -in $OUTPUT_DIR/methylation_summary.npz \
    -o $OUTPUT_DIR/pca_plot.pdf \
    --plotTitle "Methylation PCA"

echo "   Saved: $OUTPUT_DIR/pca_plot.pdf"

# 4. Sample fingerprint (coverage quality)
echo ""
echo "4. Computing sample fingerprints..."
plotFingerprint \
    -b $BIGWIG_FILES \
    --labels HG00408_mat HG00408_pat HG00597_mat HG00597_pat \
             HG01192_mat HG01192_pat HG01261_mat HG01261_pat \
             HG02015_mat HG02015_pat \
    --numberOfProcessors max/2 \
    -o $OUTPUT_DIR/fingerprint.pdf \
    --outRawCounts $OUTPUT_DIR/fingerprint_counts.tab \
    2>&1 | tail -3

echo "   Saved: $OUTPUT_DIR/fingerprint.pdf"

# 5. Scatterplot for selected pairs
echo ""
echo "5. Generating correlation scatterplots..."

# Mat vs Pat for HG00408
plotCorrelation \
    -in $OUTPUT_DIR/methylation_summary.npz \
    -c spearman \
    -p scatterplot \
    --skipZeros \
    -o $OUTPUT_DIR/scatterplot_all.pdf

echo "   Saved: $OUTPUT_DIR/scatterplot_all.pdf"

# 6. Profile at specific regions (if BED file available)
# This would require a BED file of regions of interest
# Example:
# computeMatrix scale-regions -S $BIGWIG_FILES -R regions.bed \
#     --beforeRegionStartLength 3000 --afterRegionStartLength 3000 \
#     -o $OUTPUT_DIR/matrix.gz
# plotProfile -m $OUTPUT_DIR/matrix.gz -o $OUTPUT_DIR/profile.pdf

echo ""
echo "=== Analysis Complete ==="
echo ""
echo "Output files in $OUTPUT_DIR/:"
ls -la $OUTPUT_DIR/
