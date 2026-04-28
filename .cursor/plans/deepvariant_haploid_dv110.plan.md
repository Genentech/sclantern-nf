---
name: DeepVariant haploid DV1.10
overview: Keep `deepv` on google/deepvariant:1.10.0; pass `--haploid_contigs` / optional `--par_regions_bed` when `trgt_karyotype` is XY; align `vcf_filter.py` DV mode with haploid sex-chromosome genotypes. Optional contig override and version param.
todos:
  - id: config-params
    content: Add deepvariant_haploid_contigs, deepvariant_par_regions_bed (and optional deepvariant_version default 1.10.0) to nextflow.config
    status: pending
  - id: deepv-process
    content: Keep container at DV 1.10.0; conditional --haploid_contigs/--par_regions_bed in deepv script; optional PAR path input
    status: pending
  - id: workflow-wire
    content: Combine PAR file into deepv input channel when param set
    status: pending
  - id: vcf-filter-dv-xy
    content: Align DV VCF filter with XY haploid DV output (vcf_filter.py + filter_vcf.nf CLI/param pass-through)
    status: pending
  - id: readme
    content: Document DeepVariant haploid behavior and overrides in Readme.md
    status: pending
isProject: true
---

# Add DeepVariant haploid (karyotype) options (container stays 1.10.0)

**Canonical plan file (repo):** [`.cursor/plans/deepvariant_haploid_dv110.plan.md`](deepvariant_haploid_dv110.plan.md) (this file) — safe to commit; resume work here. A copy may also exist under `~/.cursor/plans/` for Cursor UI history.

## Goal

Enable correct sex-chromosome variant calling and filtering for **XY** samples using DeepVariant **1.10** (`--haploid_contigs`, optional PAR BED) while leaving **XX** default behavior unchanged. Ensure downstream **DV VCF filtering** does not strip haploid chrX/chrY calls after this change.

## Context

- [`main.nf`](../../main.nf): `deepv` runs `run_deepvariant` with only `--model_type PACBIO`, ref/reads/output, `--sample_name`, `--num_shards`. Container is **`docker://google/deepvariant:1.10.0`** — **keep this version** (no change to the DeepVariant image for this feature).
- DeepVariant does not use a `--karyotype` flag; for **XY** samples you pass **`--haploid_contigs`** (and optionally **`--par_regions_bed`** for PAR). These flags are supported in **`run_deepvariant` for current releases including 1.10** (same mechanism as documented for earlier releases, e.g. [haploid support](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-haploid-support.md)).
- Your workflow already validates **`params.trgt_karyotype`** as `XX` or `XY` ([lines 309–311](../../main.nf)) and uses it for TRGT only. **`trgt_karyotype`** defaults to **`XX`** in [`nextflow.config`](../../nextflow.config); **do not change that default** as part of this work — haploid DeepVariant flags apply only when the user explicitly sets **`--trgt_karyotype XY`**.

## Design choices (recommended)

| Topic | Recommendation |
|--------|----------------|
| **Default karyotype** | Keep **`params.trgt_karyotype = 'XX'`** as the pipeline default. With **XX**, DeepVariant runs **without** `--haploid_contigs` / PAR (same as today). |
| **Reuse karyotype** | Drive DeepVariant haploid behavior from **`params.trgt_karyotype`**: **XY** → add `--haploid_contigs`; **XX** → omit (matches current README mental model: one sample sex preset). |
| **Contig names** | Default haploid list **`chrX,chrY`** (consistent with `params.chroms` using `chr` prefixes and typical `GRCh38_no_alt_analysis_set.fasta`). Add **`params.deepvariant_haploid_contigs`** (string) to override e.g. **`X,Y`** for GRCh37-style refs without editing Groovy. |
| **PAR BED** | Add optional **`params.deepvariant_par_regions_bed`** (path to a file on the host). When set and karyotype is **XY**, pass **`--par_regions_bed`** with that path staged into the task (standard `path(...)` input). When unset, omit the flag (DeepVariant treats PAR as optional). |
| **Version pin** | Keep **`container "docker://google/deepvariant:1.10.0"`** as today. Optionally expose **`params.deepvariant_version = '1.10.0'`** and use **`docker://google/deepvariant:${params.deepvariant_version}`** so patch bumps are a one-line config change — default must remain **1.10.0** unless you explicitly choose otherwise later. |

**Note:** This work **does not** change the DeepVariant image tag; it only adds CLI flags. Calls remain comparable to previous 1.10 runs aside from haploid/PAR behavior when **XY** (and PAR) are enabled.

## Implementation steps

1. **[`nextflow.config`](../../nextflow.config)**  
   - Add params: `deepvariant_haploid_contigs` (default `chrX,chrY`), `deepvariant_par_regions_bed` (default `null`).  
   - If using a version param: `deepvariant_version = '1.10.0'` (must match the pinned image you use).

2. **[`main.nf`](../../main.nf) — `process deepv`**  
   - Set `container` to **`docker://google/deepvariant:1.10.0`** (or `:${params.deepvariant_version}` with default **1.10.0**).  
   - Extend inputs: optional staged PAR file, e.g. `path(par_bed, optional: true)` **only if** you use Nextflow’s optional path pattern; alternatively pass `par_bed` only when the param is non-null via a small channel/each pattern — simplest is **one process** with optional input (NF supports `optional: true` on path inputs in recent DSL2).  
   - In `script:`, build `run_deepvariant` command:  
     - Always: existing flags.  
     - If `params.trgt_karyotype == 'XY'`: append `--haploid_contigs "${params.deepvariant_haploid_contigs}"`.  
     - If XY **and** PAR path provided: append `--par_regions_bed <staged_name>`.  
   - Use a **shell block** or **Groovy string** for conditional fragments so you do not pass empty flags.

3. **Workflow channel wiring**  
   - Today `deepv` is invoked with `.combine(split_bed.out, by: 0)` ([lines 412–423](../../main.nf)). Add combination with a channel that carries the optional PAR file (e.g. `Channel.value(params.deepvariant_par_regions_bed).map { it ? file(it) : ... }`) or use explicit **`path` input** so Nextflow hashes/stages the file.

4. **[`Readme.md`](../../Readme.md)**  
   - Extend the **Karyotype** bullet: default remains **XX** (omit DeepVariant haploid flags); **`--trgt_karyotype XY`** enables DeepVariant **`--haploid_contigs`** (and optional PAR); pointers to override params and GRCh37 **`X,Y`** naming. Mention container remains **1.10.0**.

5. **Downstream VCF filter — [`bin/vcf_filter.py`](../../bin/vcf_filter.py) + [`modules/filter_vcf.nf`](../../modules/filter_vcf.nf)** (required for coherent XY results)  
   - Today **`DV_record_filter`** keeps only rows where **`GT` is heterozygous** (`genotype[0] != genotype[1]` after the None check). That matches filtering “heterozygous STR carriers” for autosomes but **drops** typical **haploid chrX/chrY** DeepVariant calls, which are represented as **hom-ref / hom-alt** (or equivalent non-HET encodings), not HET.  
   - After **`--haploid_contigs`** is enabled for XY, sex-chromosome rows will follow that haploid representation — **the same filter logic would remove almost all chrX/chrY DV calls** unless updated.  
   - **Align with TRGT’s pattern:** extend DV filtering so that when **`params.trgt_karyotype == 'XY'`** and the record is on a **sex chromosome** (`chrX` / `chrY` or `X` / `Y`), apply rules that **do not require HET** (e.g. keep variant sites with depth/QUAL thresholds only; optionally still exclude hom-ref if you only want carriers — product choice). PAR regions may still be diploid: DeepVariant excludes PAR from haploid adjustment when **`--par_regions_bed`** is set; for filtering, optionally treat PAR like autosomes (require HET) if you need strict parity — document the chosen rule.  
   - **Mechanism:** add a CLI flag to `vcf_filter.py` for DV mode, e.g. **`--karyotype XX|XY`** (or **`--dv_xy`** boolean), and pass it from **`filter_vcf`** via `nextflow.config` / **same param as TRGT** so one preset controls TRGT + DV + filter. Prefer **one source of truth** (`trgt_karyotype`) forwarded into the filter process.

## Validation (manual)

- Dry run / small example: **XX** → command has **no** `--haploid_contigs`.  
- **XY** → command includes `--haploid_contigs chrX,chrY` (or override).  
- **XY** + PAR path → `--par_regions_bed` present.  
- Optional: `docker run google/deepvariant:1.10.0 /opt/deepvariant/bin/run_deepvariant --help` to confirm flags match expectations.
- **XY + DV:** spot-check a chrX/chrY VCF after **`filter_vcf`**: variants should **not** all disappear vs raw `deepv` VCF when haploid calling is enabled.

## Out of scope (unless you ask)

- Per-sample karyotype from `sample_sheet.csv` (would require schema + channel reshape).  
- Custom ploidy beyond XX/XY for DeepVariant (would need different tooling than `haploid_contigs`).  
- Switching the DeepVariant image to **1.6.x** or any tag other than **1.10.0** — not part of this plan unless requested separately.

## Open questions

- **PAR vs strict HET on filtered DV output:** if **`par_regions_bed`** is supplied to DeepVariant, should `vcf_filter` treat PAR intervals as autosome-like (HET required) on XY runs? Default recommendation: **yes** if you can pass or intersect the same BED in Python; otherwise document “PAR rows follow sex-chrom rules” as a known approximation.
