# CLAUDE.md — sclantern-nf

## What this is

Nextflow pipeline for single-cell and bulk tandem-repeat genotyping from PacBio long-read sequencing data. Two variant-calling branches:

- **TRGT v5** — specialized tandem-repeat genotyper
- **DeepVariant v1.10.0** — general-purpose variant caller (runs in Docker/Singularity container)

Input: PacBio MAS-seq/Kinnex BAMs aligned with pbmm2, with cell barcodes (CB) and UMI (XM) tags.
Output: filtered VCFs, flag-corrected BAMs, and per-cell allele read-count matrices (cell x variant TSVs).

## Repo layout

```
main.nf                   Main pipeline (all processes + workflow block)
nextflow.config           Params, resource labels, SLURM profiles
modules/
  samtools_sort_index.nf  Reusable sort+index (included twice as sort_index_orig, sort_index_remapped)
  filter_vcf.nf           VCF quality filtering (mode: trgt or dv)
workflows/
  merge_and_count.nf      Merge per-chr VCFs, count allele reads, produce per-sample TSVs
bin/
  allele_read_count.py    Assign reads to alleles via pairwise alignment (BioPython)
  bam_for_cv.py           Tag reads with CB/UMI in qname for variant calling
  read_name_tag.py        Helper: embed BAM tags into read qnames
  flagCorrection.py       Restore original flags after GATK SplitNCigarReads
  vcf_filter.py           TRGT and DeepVariant VCF record filtering
  rbind_df_tsvs.py        Concatenate per-chromosome allele count TSVs
assets/
  NO_PAR.bed              Empty placeholder PAR BED for DeepVariant
examples/
  sample_sheet.csv        Two male HCT116 samples (cells, nuclei)
  bam/                    Small test BAMs (~4 MB each, chrX+chrY reads)
  output/                 Expected pipeline outputs
environment_trgt5.yaml    Conda env spec (active env: scrnalltpre2_trgt5)
```

## Pipeline flow

1. Sort/index input BAMs
2. Split by chromosome (24-way parallelism)
3. Tag reads with CB/UMI in qnames (`bam_for_cv.py`)
4. BAM -> FASTQ -> minimap2 remap (regenerates base qualities stripped by pbmm2)
5. GATK SplitNCigarReads (split at splice junctions)
6. Flag correction (restore original alignment flags)
7. Merge flag-corrected BAMs per sample (published output)
8. **TRGT branch**: split BED into chunks -> TRGT genotype -> concat chunks -> filter VCF -> merge + allele count
9. **DeepVariant branch**: per-chr DeepVariant -> filter VCF -> merge + allele count

Steps 8-9 are controlled by `--mode trgt|deepv|both` (default: both).

## Running

```bash
# Conda env
conda activate scrnalltpre2_trgt5

# Example run
nextflow run main.nf -profile shpc -resume \
  -w "${SCRATCH:-$PWD}/nxf-work" \
  --sample_sheet examples/sample_sheet.csv \
  --ref_fa /path/to/GRCh38.fasta \
  --repeats_bed /path/to/platinumTRs-v1.0.trgt.bed \
  --outdir examples/output
```

Sample sheet: CSV with columns `sample_name`, `path`, `gender` (male/female, maps to XY/XX karyotype).

## Key params (nextflow.config)

| Param | Default | Purpose |
|-------|---------|---------|
| `mode` | `both` | `trgt`, `deepv`, or `both` |
| `chroms` | `1,...,22,X,Y` | Chromosomes to process |
| `trgt_karyotype` | `XX` | Fallback karyotype when gender column is empty |
| `trgt_loci_per_chunk` | `500000` | BED loci per TRGT chunk (parallelism tuning) |
| `deepvariant_version` | `1.10.0` | DeepVariant Docker image tag |
| `deepvariant_haploid_contigs` | `chrX,chrY` | Passed to DV for XY samples |
| `deepvariant_par_regions_bed` | `null` | Optional PAR BED for DeepVariant |

## Profiles

- `local` — local executor
- `shpc` — SLURM with `--qos=3h` default, `--qos=1d` for `longJob` processes

## Resource labels

Processes are tagged with resource labels defined in nextflow.config:
- Memory: `tinyMem` (4G), `lowMem` (16G), `midMem` (32G), `highMem` (64G)
- CPU: `parallel` (4 cores), `veryParallel` (16 cores)
- Time: `shortJob` (15min), `longJob` (1d QOS on SLURM)
- The `trgt` process has a special override: 16 CPUs, 128->256->256 GB across retries

## Conventions

- Nextflow DSL2 with `include` for modules/subworkflows
- Sample metadata flows as a `meta` map (keys: `sample`, `karyotype`, `chrom`) through channels
- Python scripts in `bin/` are on PATH automatically in Nextflow processes
- `split_bed_chunks` and `trgt` processes use `beforeScript` to activate the conda env on compute nodes via Lmod + Micromamba
- Singularity is enabled globally; DeepVariant uses its own Docker container pulled by Nextflow
- `cleanup = false` in nextflow.config to prevent symlink breakage across long-running jobs

## Working with the code

- Test changes with the example data: `examples/sample_sheet.csv` with the two small BAMs
- Use `--mode trgt` or `--mode deepv` to test only one branch
- Use `-resume` to reuse cached preprocessing when iterating on downstream steps
- The `trgt` process requires the `scrnalltpre2_trgt5` conda env (activated via `beforeScript`)
- DeepVariant requires Singularity to pull its Docker container

## Caveats

- The pipeline is HPC-oriented: resource settings assume a SLURM cluster with large-memory nodes
- `beforeScript` blocks in `split_bed_chunks` and `trgt` hardcode a site-specific Lmod path (`/apps/rocs/...`) — adapt for other clusters
- MAPQ degrades after minimap2 remap vs original pbmm2 alignment; remapping exists only to regenerate base qualities for DeepVariant
- `allele_read_count.py` currently has no read quality filtering (no MAPQ threshold, no ic/mg tag filtering)
- The remap step could potentially be skipped for the TRGT branch (TRGT doesn't use base qualities), but this hasn't been validated yet
