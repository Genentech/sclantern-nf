# scrnallt-nf

Nextflow pipeline for single-cell / bulk TR (tandem repeat) genotyping (TRGT, DeepVariant) and merge/count workflows.

## Prerequisites

Set up and activate a conda environment. Two options:

**From the environment file:**
```
conda env create -f environment.yaml
conda activate scrnalltpre2
```

**Or create the env manually:**
```
conda create -n scrnalltpre2
conda activate scrnalltpre2

mamba install -c bioconda -c conda-forge \
      python r \
      samtools minimap2 \
      vcftools bcftools tabix \
      bioconductor-rsamtools r-foreach r-doparallel \
      biopython numpy pandas pysam \
      gatk4 trgt=2.0
```

## TRGT5 environment (optional)

To use [TRGT v5](https://github.com/PacificBiosciences/trgt) (phased BAM support, improved VCF merge):

From the environment file:
```
conda env create -f environment_trgt5.yaml
```

Or create manually:
```
conda create -n scrnalltpre2_trgt5
conda activate scrnalltpre2_trgt5

mamba install -c bioconda -c conda-forge \
      python r \
      samtools minimap2 \
      vcftools bcftools tabix \
      bioconductor-rsamtools r-foreach r-doparallel \
      biopython numpy pandas pysam \
      gatk4 trgt=5.0
```

Use `conda activate scrnalltpre2_trgt5` when running the pipeline with TRGT v5.

## Running

Start an interactive session (e.g. on an HPC cluster):
```
salloc --qos=desktop --partition=interactive_cpu -c 2 --mem 16G
```

Load modules and activate the conda env (use `scrnalltpre2` or `scrnalltpre2_trgt5` for TRGT v5):
```
ml Nextflow
ml Micromamba
conda activate scrnalltpre2
```

Run the pipeline (from the project directory):
```
nextflow run main.nf \
         -profile shpc \
         --resume \
         --sample_sheet /PATH/TO/SAMPLE/SHEET.csv \
         --ref_fa /gstore/data/ctgbioinfo/taol9/mas/singularity/reference/GRCh38_no_alt_analysis_set.fasta \
         --repeats_bed /gstore/data/ctgbioinfo/taol9/mas/repeats/human_GRCh38_no_alt_analysis_set.platinumTRs-v1.0.trgt.bed \
         --outdir /PATH/TO/OUT/DIR
```

**TRGT karyotype (preset only):** Pass `--trgt_karyotype XX` (default) or `--trgt_karyotype XY` to set TRGT’s `--karyotype` preset. Custom per-chromosome ploidy files are not passed through the pipeline; use TRGT standalone if you need a ploidy file.

The sample sheet must be a CSV with columns `sample_name` and `path`. Example:
```
sample_name,path
cells,/gstore/data/omni/biostat/lineage_tracing/hct116_cells_scisoseq_test.bam
nuclei,/gstore/data/omni/biostat/lineage_tracing/hct116_nuclei_scisoseq_test.bam
```

## Caveats

Tested on small examples only. Resource settings (CPU/memory) may need adjustment for larger runs. Chromosome-level splitting is planned for scalability.
