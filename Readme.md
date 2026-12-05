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

## Environment

Create and activate the conda env:

```
conda create -n sclantern_nf
conda activate sclantern_nf
conda install "python>=3.10" samtools minimap2 bcftools tabix biopython numpy pandas pysam gatk4 vcflib trgt=5 vcflib
```

Verify `trgt --version` prints v5. [TRGT v5](https://github.com/PacificBiosciences/trgt) adds phased / haplotagged BAM handling. This pipeline merges per-chromosome VCFs with `bcftools merge` in `workflows/merge_and_count.nf` (not TRGT’s `trgt merge`).

Nextflow must be installed separately (see [nextflow.io](https://www.nextflow.io/docs/latest/install.html)).

### R dependencies

The optional flag `--cluster_rerun_calling N` (number of cluster/recall
passes, 0-5, default 0) requires that R additionally be installed, along with the
[sclanternR](https://github.com/Genentech/sclanternR) package.

To install into the conda environment, you can do:

```
conda install r r-devtools r-remotes
Rscript -e 'devtools::install_github("Genentech/sclanternR")'
```

However, in some HPC cluster environments, it may be beneficial to use
a separate R installation outside of conda. In that case, you can
adjust the `beforeR` parameter in `nextflow.config` to load the
appropriate modules; for example,
```
beforeR = "export LMOD_CACHED_LOADS=no; ml purge && ml R"
```
replacing `ml R` with the appropriate module(s) on your cluster.

## Run (example)

### HPC (SLURM)

Request an interactive node if your site requires it, load Nextflow, then run from the **project root** (so `examples/` paths resolve):

Run nextflow:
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

### Work directory

`-w "${SCRATCH:-$PWD}/nxf-work"` uses `$SCRATCH` when set (common on clusters), otherwise a `nxf-work` folder under the current directory. You can instead set `export NXF_WORK=/path/to/work` and drop `-w`, or pass any explicit path to `-w`.

The work directory can grow large. After a successful run, clean it with:

```
nextflow clean -f
```

Or to keep the most recent run’s cache (for `-resume`):

```
nextflow clean -f -but last
```

## Notes

**Sample sheet:** CSV with columns **`sample_name`**, **`path`**, and **`gender`**. Values for **`gender`** must be **`male`** or **`female`** (case-insensitive; surrounding whitespace is trimmed). Internally, **`female`** maps to karyotype **`XX`** and **`male`** to **`XY`** for TRGT (`--karyotype`), DeepVariant haploid sex-chromosome calling (`--haploid_contigs` when XY), and DeepVariant VCF filtering.

If **`gender`** is missing or empty for a row, **`params.trgt_karyotype`** is used (**`XX`** by default in `nextflow.config`). **`params.trgt_karyotype`** must remain **`XX`** or **`XY`** when used as this fallback.

The repo ships `examples/sample_sheet.csv` and small test BAMs under `examples/bam/` (~4 MB each; includes 10k reads from chrX and 10k from chrY per sample for sex-chromosome coverage, plus indexed `.bai` files).

**DeepVariant (XY samples):** When karyotype is **`XY`**, `run_deepvariant` receives **`--haploid_contigs`** from **`params.deepvariant_haploid_contigs`** (default `chrX,chrY`). Optionally set **`params.deepvariant_par_regions_bed`** to a PAR BED path on the host to pass **`--par_regions_bed`** into DeepVariant (staging is handled by Nextflow). The DeepVariant image tag is **`params.deepvariant_version`** (default **`1.10.0`**).

**Variant callers:** **`--runTrgt`** and **`--runDeepv`** (both default to `true`) control which downstream branches run. Set either to `false` to skip it. Shared preprocess (sort/split/remap through `flag_correction`) always runs. Use **`--runDeepv false -resume`** with the same `-w` work directory to re-run TRGT after tuning repeats BED without re-submitting DeepVariant jobs. Set both to `false` to run preprocessing only.

# Additional links

* [TRGT repeats file](https://zenodo.org/records/13178746) (used for `--repeats_bed`)
