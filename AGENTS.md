# CLAUDE.md — sclantern-nf

## What this is

Nextflow pipeline for single-cell and bulk tandem-repeat genotyping from PacBio long-read sequencing data. Four variant-calling branches:

- **TRGT v5** — specialized tandem-repeat genotyper
- **DeepVariant v1.10.0** — general-purpose variant caller (runs in Docker/Singularity container)
- **bcftools mpileup/call** — flexible caller for rare/somatic variant detection (uses ploidy trick for sub-1% MAF sensitivity)
- **LoFreq** — somatic variant caller with statistical model for low-frequency variants (Bonferroni-corrected p-values, strand bias FDR)

Input: PacBio MAS-seq/Kinnex BAMs aligned with pbmm2, with cell barcodes (CB) and UMI (XM) tags.
Output: filtered VCFs, flag-corrected BAMs, and per-cell allele read-count matrices (cell x variant TSVs).

## Repo layout

```
main.nf                   Main pipeline (all processes + workflow block)
nextflow.config           Params, resource labels, SLURM profiles
modules/
  samtools_sort_index.nf  Reusable sort+index (included twice as sort_index_orig, sort_index_remapped)
  filter_vcf.nf           VCF quality filtering (mode: trgt, dv, bcftools, or lofreq)
workflows/
  call_variants.nf        TRGT, DeepVariant, bcftools, and LoFreq branches
  merge_and_count.nf      Merge per-chr VCFs, count allele reads, produce per-sample TSVs
  cluster_pseudobulks.nf  Cluster cells on counts, split BAMs into per-cluster pseudobulks
  cluster_iteration.nf    One cluster/recall pass; included once per pass (max 5)
bin/
  allele_read_count.py    Assign reads to alleles via pairwise alignment (BioPython)
  flagCorrection.py       Restore primary flags after GATK SplitNCigarReads
  merge_sample_bams.py    Standalone: merge per-lineage BAMs into one sample (not run by main.nf)
  vcf_filter.py           TRGT, DeepVariant, bcftools, and LoFreq VCF record filtering
  lofreq_add_sample.py    Convert LoFreq INFO-only VCF to standard single-sample VCF
  rbind_df_tsvs.py        Concatenate per-chromosome allele count TSVs
assets/
  NO_PAR.bed              Empty placeholder PAR BED for DeepVariant
examples/
  sample_sheet.csv        Two male HCT116 samples (cells, nuclei)
  bam/                    Small test BAMs (~4 MB each, chrX+chrY reads)
  output/                 Expected pipeline outputs
environment.yaml    Conda env spec (see Environment setup below)
```

## Pipeline flow

1. Sort/index input BAMs
2. Split by chromosome (24-way parallelism)
3. Drop reads lacking CB or XM
4. BAM -> FASTQ -> minimap2 remap (regenerates base qualities stripped by pbmm2). CB/XM are
   carried through as tags (`samtools fastq -T CB,XM` + `minimap2 -y`); qnames are unchanged
5. GATK SplitNCigarReads (split at splice junctions)
6. Flag correction (clear the supplementary flag SplitNCigarReads sets on split pieces)
7. Merge flag-corrected BAMs per sample (published output)
8. Variant calling:
   a. **TRGT branch**: split BED into chunks -> TRGT genotype -> concat chunks -> filter VCF
   b. **DeepVariant branch**: per-chr DeepVariant -> filter VCF
   c. **bcftools branch**: per-chr bcftools mpileup/call (ploidy trick for rare variants) -> filter VCF
   d. **LoFreq branch**: per-chr lofreq indelqual + lofreq call (statistical model for rare variants) -> filter VCF (passthrough)
9. Merge variants + produce UMI variant table
10. (Optional, `--cluster_rerun_calling N`) N times: run sclanternR clustering on the previous counts, construct pseudobulk BAMs, repeat steps 8 and 9 using the pseudobulk BAMs for variant calling.

Step 8 is controlled by `--runTrgt`, `--runDeepv`, `--runBcftools`, and `--runLofreq`. TRGT and DeepVariant default to true; bcftools and LoFreq default to false. Set any to false to skip that branch. The bcftools and LoFreq branches do not require `--repeats_bed`.

## Environment setup

```bash
conda create -n sclantern_nf
conda activate sclantern_nf
mamba install "python>=3.10" samtools minimap2 bcftools tabix biopython numpy pandas pysam gatk4 trgt=5 lofreq
```

Nextflow must be installed separately.

## Running

```bash
conda activate sclantern_nf

# HPC (SLURM)
nextflow run main.nf -profile shpc -resume \
  -w ~/scratch/sclantern/work \
  --sample_sheet examples/sample_sheet.csv \
  --ref_fa /path/to/GRCh38.fasta \
  --repeats_bed /path/to/platinumTRs-v1.0.trgt.bed \
  --outdir ~/scratch/sclantern/example_output

# Local (preprocessing only, reduced resources)
nextflow run main.nf -profile local -resume \
  -w ~/scratch/sclantern/work \
  --sample_sheet examples/sample_sheet.csv \
  --ref_fa ~/data/taol9/mas/singularity/reference/GRCh38_no_alt_analysis_set.fasta \
  --outdir ~/scratch/sclantern/example_output \
  --runTrgt false --runDeepv false \
  --veryParallelCores 9 --highMem 32G
```

Adjust `--veryParallelCores` and `--highMem` to fit your machine.

Sample sheet: CSV with columns `sample_name`, `path`, `gender` (male/female, maps to XY/XX karyotype).

Clean the work directory after a successful run with `nextflow clean -f` (or `nextflow clean -f -but last` to keep the most recent cache for `-resume`).

## Key params (nextflow.config)

| Param | Default | Purpose |
|-------|---------|---------|
| `runTrgt` | `true` | Enable TRGT variant calling branch |
| `runDeepv` | `true` | Enable DeepVariant variant calling branch |
| `runBcftools` | `false` | Enable bcftools mpileup/call variant calling branch |
| `runLofreq` | `false` | Enable LoFreq variant calling branch (statistical model, no manual thresholds) |
| `chroms` | `1,...,22,X,Y` | Chromosomes to process |
| `trgt_karyotype` | `XX` | Fallback karyotype when gender column is empty |
| `trgt_loci_per_chunk` | `500000` | BED loci per TRGT chunk (parallelism tuning) |
| `deepvariant_version` | `1.10.0` | DeepVariant Docker image tag |
| `deepvariant_haploid_contigs` | `chrX,chrY` | Passed to DV for XY samples |
| `deepvariant_par_regions_bed` | `null` | Optional PAR BED for DeepVariant |
| `bcftools_ploidy` | `100` | Ploidy trick for rare variant sensitivity (100 ≈ 1% MAF) |
| `bcftools_min_alt_count` | `3` | Min alt allele supporting reads (VCF filter) |
| `bcftools_min_alt_fraction` | `0.01` | Min alt allele fraction (VCF filter) |
| `lofreq_min_bq` | `6` | LoFreq min base quality (`-q`/`--min-bq`) |
| `lofreq_min_mq` | `0` | LoFreq min mapping quality (`-m`/`--min-mq`) |
| `lofreq_filter_large_ins` | `true` | Filter reads with >100bp insertions before LoFreq (workaround for [CSB5/lofreq#158](https://github.com/CSB5/lofreq/issues/158)) |
| `cluster_rerun_calling` | `0` | Number of cluster/recall passes (0-5), each clustering on the previous pass's counts (`true`/`false` = 1/0) |
| `cluster_n_clusters` | `8` | Initial model clusters, capped to available cells |
| `cluster_min_cells` | `30` | Merge small clusters toward this minimum; a whole sample may be smaller |
| `cluster_n_loci` | `30` | Informative loci selected by the model |
| `cluster_reestimate_fmm` | `5` | Number of model refits |
| `cluster_filter_all_transitions` | `false` | Also collapse G>A and C>T for clustering |
| `cluster_seed` | `1` | Random seed |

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
- Use `--runTrgt false`, `--runDeepv false`, `--runBcftools false`, or `--runLofreq false` to skip a branch; set all to false for preprocessing only
- Use `--runBcftools true` to enable rare variant calling; adjust `--bcftools_ploidy` for MAF sensitivity (100 ≈ 1%, 1000 ≈ 0.1% but slower)
- Use `--runLofreq true` to enable LoFreq rare variant calling; LoFreq uses its own statistical model (Bonferroni-corrected p-values) with no manual count/fraction thresholds
- Use `-resume` to reuse cached preprocessing when iterating on downstream steps
- DeepVariant requires Singularity to pull its Docker container

### Merging lineage BAMs for benchmarking

When lineages are sequenced separately, calling each one as its own sample makes
lineage-specific variants unrealistically easy to find. `bin/merge_sample_bams.py` merges
them into one sample first. It runs outside the pipeline:

```bash
mamba run -n sclantern_nf python bin/merge_sample_bams.py \
  --sample_sheet lineages.csv --merged_name lineages --outdir merged/ --threads 4
```

The input uses the pipeline's sample sheet format, and each `sample_name` labels one BAM.
CB tags become `{sample_name}_{CB}`, so barcodes can't collide. Inputs need identical
`@SQ` lines, coordinate sorting, and one shared `gender`. The script writes:
- `lineages.bam` (+ `.bai`);
- `lineages.barcodes.tsv` (`source_sample, original_cb, cell, n_reads`), whose `cell`
  matches the count tables and cluster assignments;
- `lineages.sample_sheet.csv`, to pass as `--sample_sheet`.

## Tests

Run `mamba run -n sclantern_nf python -m unittest discover -s tests -v`.
Tests exercise BAM preservation, barcode routing, clustering edge cases,
reproducibility, and cross-caller variant unions. R tests require the optional
clustering dependencies. Use the example pipeline (e.g. `--cluster_rerun_calling 2`)
to exercise the cluster loop with installed variant callers.

## Outputs

Outputs under `--outdir`:

- `<sample>.flag_corrected.bam` and `.bai`: merged flag-corrected BAMs, with original qnames
  and CB/XM tags.
- `combined.<sample>.allele_read_count.tsv`: final counts, with columns `sample, cell, umi,
  allele, locus, allele_type, count`; `cell` is the raw CB tag value. With
  `--cluster_rerun_calling N > 0` these come from the last cluster pass; otherwise from the
  first pass.

Intermediate results (VCF catalogs, cluster assignments, pseudobulk BAMs, earlier passes'
counts) are not published; find them in the work directory via `.nextflow.log`.

### Cluster passes

Each pass runs `workflows/cluster_iteration.nf` and counts all samples against
only that pass's pseudobulk calls. A workflow can only be called once, so
`main.nf` includes it under five aliases (`cluster_iteration1`-`5`) and chains
them with `if (n_rerun >= k)`; raise the maximum by adding an alias and a block.

First-pass caller tasks keep their process names and inputs, so `-resume`
reuses them; raising N reuses earlier passes.

## Caveats

- The pipeline is HPC-oriented: resource settings assume a SLURM cluster with large-memory nodes
- MAPQ degrades after minimap2 remap vs original pbmm2 alignment; remapping exists only to regenerate base qualities for DeepVariant
- `allele_read_count.py` currently has no read quality filtering (no MAPQ threshold, no ic/mg tag filtering)
- The remap step could potentially be skipped for the TRGT branch (TRGT doesn't use base qualities), but this hasn't been validated yet
