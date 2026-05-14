#!/usr/bin/env python3
"""
Extract Y chromosome regions of interest (TSPY, AZFc genes) for methylation analysis.

This script:
1. Extracts TSPY gene family coordinates from GFF3 annotations
2. Extracts AZFc region genes (DAZ, RBMY, CDY, BPY, PRY) from GFF3
3. Outputs BED files for downstream methylation analysis

Usage:
    python extract_y_regions.py --sample HG02015 --haplotype pat
    python extract_y_regions.py --all  # Process all samples

Author: Generated for methylation analysis pipeline
Date: 2024-12
"""

import argparse
import gzip
import re
from pathlib import Path
from typing import List, Tuple

# Base directories
BASE_DIR = Path("/data/tomoya/251216_Methylation")
GFF3_DIR = BASE_DIR / "annotations" / "gff3"
ALIAS_DIR = BASE_DIR / "annotations" / "chrom_alias"
OUTPUT_DIR = BASE_DIR / "annotations" / "regions"

# Gene patterns to extract from GFF3
TSPY_PATTERN = re.compile(r"gene_name=TSPY\d*[A-Z]?P?;", re.IGNORECASE)
AZFC_GENE_PATTERNS = [
    re.compile(r"gene_name=DAZ\d*;", re.IGNORECASE),
    re.compile(r"gene_name=RBMY[^;]*;", re.IGNORECASE),
    re.compile(r"gene_name=CDY[^;]*;", re.IGNORECASE),
    re.compile(r"gene_name=BPY[^;]*;", re.IGNORECASE),
    re.compile(r"gene_name=PRY[^;]*;", re.IGNORECASE),
]


def load_y_contigs(sample: str, haplotype: str) -> set:
    """Load contigs that map to Y chromosome from alias file."""
    alias_file = ALIAS_DIR / f"{sample}_{haplotype}.chromAlias.txt"
    y_contigs = set()

    if not alias_file.exists():
        print(f"Warning: Alias file not found: {alias_file}")
        return y_contigs

    with open(alias_file, "r") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2 and "chrY" in parts[1]:
                # First column is the full contig name used in GFF3
                y_contigs.add(parts[0])
                # Third column is the short contig name
                if len(parts) >= 3:
                    y_contigs.add(parts[2])

    return y_contigs


def extract_gene_name(attributes: str) -> str:
    """Extract gene_name from GFF3 attributes."""
    match = re.search(r"gene_name=([^;]+)", attributes)
    return match.group(1) if match else "unknown"


def extract_gene_id(attributes: str) -> str:
    """Extract gene_id from GFF3 attributes."""
    match = re.search(r"gene_id=([^;]+)", attributes)
    return match.group(1) if match else "unknown"


def parse_gff3_for_y_genes(
    gff3_path: Path, y_contigs: set
) -> Tuple[List[dict], List[dict]]:
    """
    Parse GFF3 file to extract TSPY and AZFc genes on Y chromosome.

    Returns:
        Tuple of (tspy_genes, azfc_genes)
    """
    tspy_genes = []
    azfc_genes = []

    open_func = gzip.open if str(gff3_path).endswith(".gz") else open
    mode = "rt" if str(gff3_path).endswith(".gz") else "r"

    with open_func(gff3_path, mode) as f:
        for line in f:
            if line.startswith("#"):
                continue

            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue

            chrom, source, feature, start, end, score, strand, phase, attributes = parts

            # Only process gene features
            if feature != "gene":
                continue

            # Check if on Y chromosome contig
            contig_short = chrom.split("#")[-1] if "#" in chrom else chrom
            if chrom not in y_contigs and contig_short not in y_contigs:
                continue

            gene_name = extract_gene_name(attributes)
            gene_id = extract_gene_id(attributes)

            gene_info = {
                "chrom": chrom,
                "start": int(start),
                "end": int(end),
                "name": gene_name,
                "gene_id": gene_id,
                "strand": strand,
            }

            # Check for TSPY genes
            if TSPY_PATTERN.search(attributes) or "TSPY" in gene_name.upper():
                tspy_genes.append(gene_info)

            # Check for AZFc genes
            for pattern in AZFC_GENE_PATTERNS:
                if pattern.search(attributes):
                    azfc_genes.append(gene_info)
                    break

    return tspy_genes, azfc_genes


def write_bed_file(genes: List[dict], output_path: Path, region_type: str):
    """Write genes to BED format file."""
    with open(output_path, "w") as f:
        f.write(f"# {region_type} regions extracted from GFF3\n")
        f.write("# chrom\tstart\tend\tname\tscore\tstrand\n")
        for gene in sorted(genes, key=lambda x: (x["chrom"], x["start"])):
            # BED is 0-based, GFF3 is 1-based
            f.write(
                f"{gene['chrom']}\t{gene['start']-1}\t{gene['end']}\t"
                f"{gene['name']}\t0\t{gene['strand']}\n"
            )
    print(f"  Written {len(genes)} {region_type} regions to {output_path}")


def write_combined_bed(
    tspy_genes: List[dict],
    azfc_genes: List[dict],
    output_path: Path,
    sample: str,
    haplotype: str,
):
    """Write combined BED file with all Y chromosome regions of interest."""
    with open(output_path, "w") as f:
        f.write(f"# Y chromosome regions of interest for {sample}_{haplotype}\n")
        f.write("# Extracted from GFF3 annotations\n")
        f.write("# chrom\tstart\tend\tname\tscore\tstrand\tregion_type\n")

        # Write TSPY genes
        for gene in sorted(tspy_genes, key=lambda x: (x["chrom"], x["start"])):
            f.write(
                f"{gene['chrom']}\t{gene['start']-1}\t{gene['end']}\t"
                f"{gene['name']}\t0\t{gene['strand']}\tTSPY\n"
            )

        # Write AZFc genes
        for gene in sorted(azfc_genes, key=lambda x: (x["chrom"], x["start"])):
            f.write(
                f"{gene['chrom']}\t{gene['start']-1}\t{gene['end']}\t"
                f"{gene['name']}\t0\t{gene['strand']}\tAZFc_gene\n"
            )

    total = len(tspy_genes) + len(azfc_genes)
    print(f"  Written {total} total regions to {output_path}")


def process_sample(sample: str, haplotype: str):
    """Process a single sample/haplotype combination."""
    print(f"\nProcessing {sample}_{haplotype}...")

    # Find GFF3 file
    gff3_pattern = f"{sample}_{haplotype}_cat_v1.1.gff3.gz"
    gff3_files = list(GFF3_DIR.glob(gff3_pattern))

    if not gff3_files:
        print(f"  Warning: No GFF3 file found matching {gff3_pattern}")
        return

    gff3_path = gff3_files[0]

    # Load Y chromosome contigs
    y_contigs = load_y_contigs(sample, haplotype)
    if not y_contigs:
        print(f"  Warning: No Y chromosome contigs found for {sample}_{haplotype}")
        return

    print(f"  Found {len(y_contigs)} Y chromosome contigs")

    # Extract genes
    tspy_genes, azfc_genes = parse_gff3_for_y_genes(gff3_path, y_contigs)
    print(f"  Found {len(tspy_genes)} TSPY genes, {len(azfc_genes)} AZFc genes")

    # Create output directory for sample
    sample_dir = OUTPUT_DIR / f"{sample}_{haplotype}"
    sample_dir.mkdir(parents=True, exist_ok=True)

    # Write individual BED files
    if tspy_genes:
        write_bed_file(tspy_genes, sample_dir / "tspy_genes.bed", "TSPY")

    if azfc_genes:
        write_bed_file(azfc_genes, sample_dir / "azfc_genes.bed", "AZFc")

    # Write combined BED file
    if tspy_genes or azfc_genes:
        write_combined_bed(
            tspy_genes, azfc_genes,
            sample_dir / "y_regions_of_interest.bed",
            sample, haplotype
        )


def get_available_samples() -> List[Tuple[str, str]]:
    """Get list of available sample/haplotype combinations from GFF3 files."""
    samples = []
    for gff3_file in GFF3_DIR.glob("*_cat_v1.1.gff3.gz"):
        # Parse filename: HG02015_pat_cat_v1.1.gff3.gz
        parts = gff3_file.stem.replace("_cat_v1.1.gff3", "").split("_")
        if len(parts) >= 2:
            sample = parts[0]
            haplotype = parts[1]
            samples.append((sample, haplotype))
    return sorted(samples)


def main():
    parser = argparse.ArgumentParser(
        description="Extract Y chromosome regions of interest for methylation analysis"
    )
    parser.add_argument("--sample", help="Sample ID (e.g., HG02015)")
    parser.add_argument("--haplotype", choices=["mat", "pat"], help="Haplotype")
    parser.add_argument("--all", action="store_true", help="Process all available samples")
    parser.add_argument("--list", action="store_true", help="List available samples")

    args = parser.parse_args()

    # Ensure output directory exists
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    if args.list:
        samples = get_available_samples()
        print("Available samples:")
        for sample, haplotype in samples:
            print(f"  {sample}_{haplotype}")
        return

    if args.all:
        samples = get_available_samples()
        print(f"Processing {len(samples)} sample/haplotype combinations...")
        for sample, haplotype in samples:
            process_sample(sample, haplotype)
    elif args.sample and args.haplotype:
        process_sample(args.sample, args.haplotype)
    else:
        # Default: process male samples (paternal haplotype has Y)
        print("No sample specified. Processing paternal haplotypes (likely to have Y chromosome)...")
        samples = get_available_samples()
        pat_samples = [(s, h) for s, h in samples if h == "pat"]
        for sample, haplotype in pat_samples:
            process_sample(sample, haplotype)

    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    print(f"Output directory: {OUTPUT_DIR}")
    print("\nGenerated files:")
    print("  - <sample>_<hap>/tspy_genes.bed (TSPY gene family)")
    print("  - <sample>_<hap>/azfc_genes.bed (AZFc region genes)")
    print("  - <sample>_<hap>/y_regions_of_interest.bed (combined)")


if __name__ == "__main__":
    main()
