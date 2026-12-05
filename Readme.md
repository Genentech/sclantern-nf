# scrnallt-nf

# Introduction

🚧 🛠️ 🏗️ 👷

This repo provides the bioinformatics pipeline, implemented in Nextflow, for our [preprint](https://www.biorxiv.org/content/10.64898/2026.08.25.747112v1). It converts BAM files from scisoseq into tables of allele counts in single cells, to be used for downstream lineage tracing. 

# Prerequisites

Requirements:
* Slurm
* Nextflow
* Conda

Setup the conda environment:
```
conda create -n sclantern-nf
conda activate sclantern-nf
```

## Environment

Create and activate the conda env:

```
conda create -n sclantern_nf
conda activate sclantern_nf
conda install "python>=3.10" samtools minimap2 bcftools tabix biopython numpy pandas pysam gatk4 vcflib trgt=5 vcflib
```

### R dependencies

The optional flag `--cluster_rerun_calling N` (number of cluster/recall
passes, 0-5, default 0) requires that R additionally be installed, along with the
[sclanternR](https://github.com/Genentech/sclanternR) package.

To install into the conda environment, you can do:

```
conda install r r-devtools r-remotes
Rscript -e 'devtools::install_github("Genentech/sclanternR")'
```

## Run (example)

### HPC (SLURM)

Request an interactive node if your site requires it, load Nextflow, then run:
```
nextflow run main.nf -profile shpc -resume \
  -w "${SCRATCH:-$PWD}/nxf-work" \
  --sample_sheet examples/sample_sheet.csv \
  --ref_fa /path/to/GRCh38_no_alt_analysis_set.fasta \
  --repeats_bed /path/to/platinumTRs-v1.0.trgt.bed \
  --outdir examples/output
```

### Local (laptop / workstation)

For local development, lower the resource defaults to fit your machine and disable variant callers you don’t need:

```
conda activate sclantern_nf

nextflow run main.nf -profile local -resume \
  -w nxf-work \
  --sample_sheet examples/sample_sheet.csv \
  --ref_fa ~/data/taol9/mas/singularity/reference/GRCh38_no_alt_analysis_set.fasta \
  --outdir examples/output \
  --runTrgt false --runDeepv false \
  --veryParallelCores 9 --highMem 32G
```

Adjust `--veryParallelCores` and `--highMem` to match your available CPU cores and RAM.

# Additional links

* [TRGT repeats file](https://zenodo.org/records/13178746) (used for `--repeats_bed`)
