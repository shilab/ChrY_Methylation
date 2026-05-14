# Y Chromosome Methylation Analysis

Exploratory analysis of CpG methylation across Y chromosome regions (**TSPY**, **AZFc**, **DYZ19**) using long-read ONT data from HPRC, CEPH, and HGSVC samples (140 usable male samples).

> **Status:** Exploratory / in-progress research code. Notebooks reflect the actual analysis path — including dead ends and reworks — rather than a polished pipeline. Treat scripts as references, not turnkey tools.

## Data dependency — please read

This analysis is built on **verkko-assembled per-sample chrY references** produced by Pille Hallast and collaborators as part of their ongoing Y chromosome project. **Those assemblies have not been publicly released yet.** Without them, the alignments, coordinate files, and modkit pileups in this repo cannot be reproduced.

If you are trying to reproduce this work:
- Contact Pille Hallast's group for access to the verkko chrY assemblies and the ONT alignments.
- The hifiasm-based HPRC public release uses fragmented contigs and **different coordinates**; it is not a drop-in substitute. The deprecated `AWSChrYDL.sh` exists in the repo for historical context only — see the banner at the top of that file.

The download scripts that actually fetch the verkko data (BAMs via Globus, FASTAs via S3) are intentionally **not** included here because they encode collaborator-specific Globus endpoint UUIDs.

## Pipeline overview

```
verkko chrY FASTAs ─┐
                    ├──► modkit pileup ──► per-sample bedMethyl ──► notebook analysis
ONT chrY BAMs ──────┘    (run_modkit_pileup.sh)   (modkit_beds_cpg/)        (EDA/*.ipynb)
```

1. **Fetch** verkko chrY BAMs + FASTAs from collaborator (scripts not shared).
2. **Pileup** with [modkit](https://github.com/nanoporetech/modkit) using `--cpg --combine-strands --modified-bases C:m` → CpG-only, strand-merged 5mC bedMethyl. See `run_modkit_pileup.sh`.
   - The script currently has absolute paths hardcoded to one machine (`/data/tomoya/...`). Edit `BAM_DIR`, `OUT_DIR`, `MODKIT`, and `FASTA_DIRS` for your environment.
3. **Analyze** in Jupyter notebooks under `EDA/`. The main entry points are the GIGA notebook (haplogroup × region overview), the TSPY copy-number/methylation notebook, and the DAZ methylation notebook.

## bedMethyl format

The downstream code expects modkit's bedMethyl with these columns:

| Col | Name | Description |
|----|------|-------------|
| 1 | chrom | e.g. `HG00126_chrY` |
| 2–3 | start / end | 0-based position |
| 10 | N_valid_cov | total coverage |
| 11 | percent_mod | methylation % |
| 12 | N_mod | methylated reads |
| 13 | N_canonical | unmethylated reads |

## Repository layout

```
.
├── EDA/                                      # Analysis notebooks (Jupyter)
├── coordinates/                              # Region coordinates (TSPY, AZFc, DYZ19)
├── QC_passed_IDs_from_collaborators/         # Per-region passing-sample lists (from Pille's group)
├── scripts/                                  # Small utility scripts
├── run_modkit_pileup.sh                      # Core pipeline: BAMs → bedMethyl
├── deeptools_analysis.sh                     # Additional analysis hooks
├── AWSChrYDL.sh                              # DEPRECATED — see banner inside
├── environment.yml                           # Conda environment
└── legend.tsv                                # Sample → haplogroup mapping
```

Large data directories (BAMs, FASTAs, bedMethyl outputs, cached intermediates) are **not** committed — see `.gitignore`.

## Notebooks (EDA/)

| Notebook | Purpose |
|----------|---------|
| `TSPY_AZFc_DYZ19_HAPLOGROUP_GIGA.ipynb` | Multi-region methylation × haplogroup overview |
| `TSPY_CopyNumber_Methylation.ipynb` | TSPY tandem-array copy number vs methylation |
| `DAZ_Methylation.ipynb` | DAZ1–4 gene-body methylation (AZFc) |
| `HG00358_three_regions.ipynb` | Single-sample deep dive across all three regions |
| `CpG_Islands_Shores_Shelves.ipynb` | CpG island / shore / shelf annotation analysis |
| `y_chromosome_unified_eda.ipynb` | Broad chrY-wide methylation EDA |
| `tspy_methylation_analysis.ipynb` | Earlier-pass TSPY analysis (largely superseded by GIGA + CopyNumber) |
| `TEMP_TSPY_DiffMeth.ipynb` | Scratch / differential methylation experiments |
| others | Earlier exploration of bedMethyl/bigwig formats |

Notebooks are paired with jupytext `.py` twins locally; only the `.ipynb` versions are committed here so GitHub renders them directly.

## Region biology — quick notes

- **TSPY**: Tandem array of ~20–40 copies on chrYp. Repeat unit ≈ 20kb (gene body ~2.8kb, ~86 CpGs per copy, all on the + strand). Liftoff labels paralogs as TSPY1/3/4/8/9/10 in the main array; TSPY2 sits at two non-tandem loci; TSPYxP are pseudogenes.
- **AZFc**: Palindromic region on chrYq with color-block annotation (blue/teal/green/red/yellow/gray). DAZ1–4 protein-coding genes live in the red palindromic amplicons. Variable presence of DAZ3 in particular; ~80–90% of samples carry each of DAZ1/2/4.
- **DYZ19**: A single ~250–400kb satellite array per sample.

## Environment

```bash
conda env create -f environment.yml
conda activate methylation
```

Notebooks rely on the same env. `modkit` itself is shipped as a binary (see the path in `run_modkit_pileup.sh`); the conda env doesn't install it.

## Acknowledgements

- **Pille Hallast** and the JAX Y chromosome group — verkko assemblies, ONT alignments, region annotations, per-region QC sample lists.
- **Dr. Mindy Shi** — PI.
- HPRC, CEPH, and HGSVC consortia for the underlying sample material.
