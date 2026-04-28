---
name: DeepVariant haploid DV1.10
overview: Add sample_sheet column gender → per-sample XX/XY for TRGT, DeepVariant (--haploid_contigs / optional PAR), and DV VCF filtering; keep DV 1.10.0; optional params for PAR BED and contig overrides.
todos:
  - id: sample-sheet-gender
    content: Add gender column to CSV schema, examples/sample_sheet.csv, README; map values to XX/XY (validation)
    status: pending
  - id: channel-meta-karyotype
    content: Parse gender in main.nf into meta.karyotype (XX|XY); carry through channels to trgt, deepv, filter_vcf
    status: pending
  - id: config-params
    content: Add deepvariant_haploid_contigs, deepvariant_par_regions_bed (and optional deepvariant_version default 1.10.0) to nextflow.config; define fallback when gender absent
    status: pending
  - id: deepv-process
    content: Keep container at DV 1.10.0; conditional --haploid_contigs/--par_regions_bed from meta.karyotype; optional PAR path input
    status: pending
  - id: workflow-wire
    content: Combine PAR file into deepv input channel when param set; remove global-only Channel.value(trgt_karyotype) for TRGT
    status: pending
  - id: vcf-filter-dv-xy
    content: Align DV VCF filter with XY haploid DV output using per-sample karyotype (vcf_filter.py + filter_vcf.nf)
    status: pending
  - id: readme
    content: Document gender column, mapping to XX/XY, param fallback, DeepVariant haploid behavior in Readme.md
    status: pending
isProject: true
---

# DeepVariant haploid + per-sample karyotype from `gender` (DV 1.10.0)

**Canonical plan file (repo):** [`.cursor/plans/deepvariant_haploid_dv110.plan.md`](deepvariant_haploid_dv110.plan.md) (this file) — safe to commit; resume work here. A copy may also exist under `~/.cursor/plans/` for Cursor UI history.

## Goal

Use a **`gender` column on the sample sheet** to set **per-sample** sex karyotype (**`XX`** vs **`XY`**) for **TRGT** (`--karyotype`), **DeepVariant** (`--haploid_contigs`, optional **`--par_regions_bed`**), and **`vcf_filter`** DV mode — so males get haploid sex-chromosome handling without a single global `--trgt_karyotype` for the whole run.

## Context

- [`main.nf`](../../main.nf): `deepv` runs `run_deepvariant` with only `--model_type PACBIO`, ref/reads/output, `--sample_name`, `--num_shards`. Container **`docker://google/deepvariant:1.10.0`** — **keep this version**.
- Today the workflow validates **`params.trgt_karyotype`** as `XX` or `XY` and passes **`Channel.value(params.trgt_karyotype)`** into **`trgt`** for **every** sample/chrom — **no per-sample sex**.
- [`examples/sample_sheet.csv`](../../examples/sample_sheet.csv) has **`sample_name`** and **`path`** only ([Readme](../../Readme.md)).
- DeepVariant haploid sex-chromosome behavior uses **`--haploid_contigs`** (optional **`--par_regions_bed`**); see [haploid support](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-haploid-support.md).

## Design choices (recommended)

### Sample sheet: `gender` column

| Topic | Recommendation |
|--------|----------------|
| **Column name** | **`gender`** (required for new runs). |
| **Allowed values (normalize in Groovy)** | Accept **`XX`** / **`XY`** (passthrough) and common synonyms, e.g. **`female`** / **`male`**, **`F`** / **`M`** — map to **`XX`** / **`XY`**. Reject unknown values with a clear **error** listing allowed tokens. |
| **Internal representation** | Store on **`meta`** as **`karyotype`** (values **`XX`** \| **`XY`**) so TRGT and DV share one field (TRGT’s `--karyotype` expects these strings). |
| **Backward compatibility** | If **`gender`** is missing from CSV or empty for a row: use **`params.trgt_karyotype`** (still **`XX`** default in [`nextflow.config`](../../nextflow.config)) as **fallback**, and document that behavior. Optionally deprecate relying on the global alone once all sheets include **`gender`**. |

### DeepVariant / PAR / filter (unchanged intent, karyotype source updates)

| Topic | Recommendation |
|--------|----------------|
| **When to pass haploid flags** | **`meta.karyotype == 'XY'`** → **`--haploid_contigs`** (+ optional **`--par_regions_bed`**); **`XX`** → omit those flags. |
| **Contig names** | **`params.deepvariant_haploid_contigs`** default **`chrX,chrY`**; override for GRCh37-style **`X,Y`**. |
| **PAR BED** | **`params.deepvariant_par_regions_bed`** optional; stage as **`path`** when set and karyotype is **XY**. |
| **Version pin** | Keep **`1.10.0`**; optional **`params.deepvariant_version`**. |
| **DV filter** | Pass **per-sample** karyotype into **`vcf_filter`** (from **`meta`**, not global param only). |

**Note:** Image tag stays **1.10.0** unless you explicitly bump later.

## Implementation steps

1. **Sample sheet + docs**  
   - Add **`gender`** to **[`examples/sample_sheet.csv`](../../examples/sample_sheet.csv)** (example values).  
   - **[`Readme.md`](../../Readme.md):** document column, allowed values, mapping to **`XX`**/**`XY`**, and fallback to **`params.trgt_karyotype`** when absent.

2. **[`main.nf`](../../main.nf) — parse and propagate karyotype**  
   - After **`splitCsv(header: true)`**, build **`meta`** with **`sample`**, paths, and **`karyotype`** derived from **`row.gender`** (normalization + validation).  
   - Remove use of **`Channel.value(params.trgt_karyotype)`** for **`trgt`**; pass **`meta.karyotype`** (or equivalent) into the **`trgt`** combine so **`--karyotype`** is per-sample.  
   - Keep **`params.trgt_karyotype`** validation at workflow start **or** narrow it to “fallback default when **`gender`** missing” — document chosen behavior.

3. **[`nextflow.config`](../../nextflow.config)**  
   - Add **`deepvariant_haploid_contigs`**, **`deepvariant_par_regions_bed`** (default **`null`**), optional **`deepvariant_version`**.

4. **`process deepv`**  
   - Conditional **`--haploid_contigs`** / **`--par_regions_bed`** from **`meta.karyotype`** (not global **`params`** alone). Optional PAR **`path`** input + channel wiring.

5. **Workflow channel wiring**  
   - Ensure **`deepv`** (and **`trgt`**) receives **`meta`** including **`karyotype`** along chrom/ref/bed arms; combine optional PAR channel as in prior plan.

6. **`filter_vcf` + [`bin/vcf_filter.py`](../../bin/vcf_filter.py)**  
   - Forward **per-sample** **`karyotype`** into DV filter mode (CLI flag or env); **`DV_record_filter`** XY sex-chrom rules when **`karyotype == 'XY'`**.

## Validation (manual)

- Rows with **`gender`** **male** / **XY** → **`trgt`** sees **`--karyotype XY`**; **`deepv`** includes **`--haploid_contigs`** when enabled.  
- Rows with **female** / **XX** → no haploid DV flags; TRGT **XX**.  
- Mixed sheet (one male, one female sample) → each sample gets correct behavior.  
- Omit **`gender`** → fallback matches **`params.trgt_karyotype`** (document + test).  
- Invalid **`gender`** → fail fast with helpful message.  
- **XY + DV:** filtered chrX/chrY VCF still contains expected calls vs raw **`deepv`**.

## Out of scope (unless you ask)

- Custom ploidy beyond **XX**/**`XY`** for DeepVariant.  
- Switching DeepVariant image off **1.10.0** without a separate decision.

## Open questions

- **PAR vs strict HET on filtered DV output:** if **`par_regions_bed`** is supplied to DeepVariant, should **`vcf_filter`** treat PAR intervals as autosome-like (HET required) on XY runs? Default recommendation: **yes** if the same BED can be passed or intersected in Python; else document approximation.  
- **Synonyms for `gender`:** confirm whether to accept only **`XX`**/**`XY`**/**`male`**/**`female`**/**`F`**/**`M`** or additional tokens (e.g. **`unknown`** → error vs fallback).
