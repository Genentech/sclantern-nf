# scrnallt-nf

Nextflow pipeline for single-cell / bulk tandem-repeat genotyping (TRGT, DeepVariant) and merge/count workflows. The supported stack here is **TRGT 5** via `environment_trgt5.yaml` and the `scrnalltpre2_trgt5` environment.

## Environment (TRGT 5)

Create and activate the env, then confirm the binary:

```
conda env create -f environment_trgt5.yaml
conda activate scrnalltpre2_trgt5
trgt --version
```

[TRGT v5](https://github.com/PacificBiosciences/trgt) adds phased / haplotagged BAM handling and other v5 behavior. This pipeline still merges per-chromosome VCFs with `bcftools merge` in `workflows/merge_and_count.nf` (not TRGT’s `trgt merge`).

## Run (example)

Request an interactive node if your site requires it, load Nextflow, then run from the **project root** (so `examples/` paths resolve):

```
salloc --qos=desktop --partition=interactive_cpu -c 2 --mem 16G
```

```
bash
ml Nextflow
ml Micromamba
conda activate scrnalltpre2_trgt5
```

```
nextflow run main.nf -profile shpc -resume \
  -w "${SCRATCH:-$PWD}/nxf-work" \
  --sample_sheet examples/sample_sheet.csv \
  --ref_fa /gstore/data/ctgbioinfo/taol9/mas/singularity/reference/GRCh38_no_alt_analysis_set.fasta \
  --repeats_bed /gstore/data/ctgbioinfo/taol9/mas/repeats/human_GRCh38_no_alt_analysis_set.platinumTRs-v1.0.trgt.bed \
  --outdir examples/output 
```

Work directory: `-w "${SCRATCH:-$PWD}/nxf-work"` uses `$SCRATCH` when set (common on clusters), otherwise a `nxf-work` folder under the current directory. You can instead set `export NXF_WORK=/path/to/work` and drop `-w`, or pass any explicit path to `-w`.

**Sample sheet:** CSV with columns **`sample_name`**, **`path`**, and **`gender`**. Values for **`gender`** must be **`male`** or **`female`** (case-insensitive; surrounding whitespace is trimmed). Internally, **`female`** maps to karyotype **`XX`** and **`male`** to **`XY`** for TRGT (`--karyotype`), DeepVariant haploid sex-chromosome calling (`--haploid_contigs` when XY), and DeepVariant VCF filtering.

If **`gender`** is missing or empty for a row, **`params.trgt_karyotype`** is used (**`XX`** by default in `nextflow.config`). **`params.trgt_karyotype`** must remain **`XX`** or **`XY`** when used as this fallback.

The repo ships `examples/sample_sheet.csv` and small test BAMs under `examples/bam/` (~4 MB each; includes 10k reads from chrX and 10k from chrY per sample for sex-chromosome coverage, plus indexed `.bai` files).

**DeepVariant (XY samples):** When karyotype is **`XY`**, `run_deepvariant` receives **`--haploid_contigs`** from **`params.deepvariant_haploid_contigs`** (default `chrX,chrY`). Optionally set **`params.deepvariant_par_regions_bed`** to a PAR BED path on the host to pass **`--par_regions_bed`** into DeepVariant (staging is handled by Nextflow). The DeepVariant image tag is **`params.deepvariant_version`** (default **`1.10.0`**).

**Run mode:** **`--mode`** selects which downstream branches run: **`trgt`** (TRGT genotyping only), **`deepv`** (DeepVariant only), or **`both`** (default). Shared preprocess (sort/split/remap through `flag_correction`) still runs for any mode that needs it. Use **`--mode trgt -resume`** with the same `-w` work directory to re-run TRGT after tuning repeats BED or fixing TRGT failures without re-submitting DeepVariant jobs.

## Caveats

Tested on small examples only; tune CPU/memory for larger runs.
