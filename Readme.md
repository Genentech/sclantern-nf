# scrnallt-nf

Nextflow pipeline for single-cell / bulk TR (tandem repeat) genotyping (TRGT, DeepVariant) and merge/count workflows.

The default conda environment pins **TRGT 2.x** (`environment.yaml`). For **TRGT 5.x**, use the separate environment below—same pipeline entrypoint (`main.nf`), different `trgt` binary.

## Prerequisites

Set up and activate a conda environment.

### Default environment (TRGT 2)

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

### TRGT 5 environment (optional)

Use this when you want [TRGT v5](https://github.com/PacificBiosciences/trgt) (e.g. **phased / haplotagged BAM** handling and other v5 improvements). TRGT 5.0 also improves standalone `trgt merge` (threading, indexing flags); **this pipeline still merges per-chromosome VCFs with `bcftools merge`** in `workflows/merge_and_count.nf`, unchanged from the TRGT 2 path.

**From the environment file:**
```
conda env create -f environment_trgt5.yaml
conda activate scrnalltpre2_trgt5
```

**Or create manually:**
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

Confirm the active version with `trgt --version` before running Nextflow.

Always `conda activate scrnalltpre2_trgt5` (not `scrnalltpre2`) when running the pipeline with TRGT 5.

## Running

Start an interactive session (e.g. on an HPC cluster):
```
salloc --qos=desktop --partition=interactive_cpu -c 2 --mem 16G
```

Load modules and activate the conda environment matching your TRGT version:
```
bash
ml Nextflow
ml Micromamba
conda activate scrnalltpre2
# or, for TRGT 5: conda activate scrnalltpre2_trgt5
```

Run the pipeline (from the project directory). Put the Nextflow **work directory** on scratch so tasks do not fill the project or home disks (default would be `./work` under the current directory):

```
nextflow run main.nf \
         -w /scratch/site/u/taol9/nxf-work \
         -profile shpc \
         -resume \
         --sample_sheet /PATH/TO/SAMPLE/SHEET.csv \
         --ref_fa /gstore/data/ctgbioinfo/taol9/mas/singularity/reference/GRCh38_no_alt_analysis_set.fasta \
         --repeats_bed /gstore/data/ctgbioinfo/taol9/mas/repeats/human_GRCh38_no_alt_analysis_set.platinumTRs-v1.0.trgt.bed \
         --outdir /PATH/TO/OUT/DIR
```

Use your own scratch path if different, e.g. `-w $SCRATCH/nxf-work` when `$SCRATCH` is set, or `export NXF_WORK=/path/to/nxf-work` instead of `-w`.

**TRGT karyotype (preset only):** Pass `--trgt_karyotype XX` (default) or `--trgt_karyotype XY` to set TRGT’s `--karyotype` preset. Custom per-chromosome ploidy files are not passed through the pipeline; use TRGT standalone if you need a ploidy file.

The sample sheet must be a CSV with columns `sample_name` and `path`. Example:
```
sample_name,path
cells,/gstore/data/omni/biostat/lineage_tracing/hct116_cells_scisoseq_test.bam
nuclei,/gstore/data/omni/biostat/lineage_tracing/hct116_nuclei_scisoseq_test.bam
```

For TRGT 5 smoke tests, the repository includes `examples/sample_sheet.csv` and two tiny paired-end chunk BAMs under `examples/bam/` (~1.4 MB total). Run Nextflow from the project directory so those relative paths resolve.

## Caveats

Tested on small examples only. Resource settings (CPU/memory) may need adjustment for larger runs. Chromosome-level splitting is planned for scalability.
