---
name: DeepVariant haploid DV1.10
overview: Add sample_sheet column gender (male|female) → per-sample XX/XY for TRGT, DeepVariant (--haploid_contigs / optional PAR), and DV VCF filtering; keep DV 1.10.0; explicit TRGT pipeline changes.
todos:
  - id: sample-sheet-gender
    content: Add gender column (male|female) to CSV schema, examples/sample_sheet.csv, README; map to XX/XY with validation
    status: completed
  - id: channel-meta-karyotype
    content: Parse gender in main.nf into meta.karyotype (female→XX, male→XY); carry meta through all downstream channels
    status: completed
  - id: trgt-per-sample-karyotype
    content: Update process trgt + workflow wiring — per-sample --karyotype from meta; drop Channel.value(params.trgt_karyotype)
    status: completed
  - id: config-params
    content: Add deepvariant_haploid_contigs, deepvariant_par_regions_bed (and optional deepvariant_version default 1.10.0) to nextflow.config; fallback when gender absent
    status: completed
  - id: deepv-process
    content: Keep container at DV 1.10.0; conditional --haploid_contigs/--par_regions_bed from meta.karyotype; optional PAR path input
    status: completed
  - id: workflow-wire-par
    content: Combine PAR file into deepv input channel when param set
    status: completed
  - id: vcf-filter-dv-xy
    content: Align DV VCF filter with XY haploid DV output using per-sample karyotype (vcf_filter.py + filter_vcf.nf); TRGT filter already sex-aware via trgt mode
    status: completed
  - id: readme
    content: Document gender male|female, mapping to XX/XY, param fallback, TRGT + DeepVariant behavior in Readme.md
    status: completed
isProject: true
---

# DeepVariant haploid + per-sample karyotype from `gender` (DV 1.10.0)

**Canonical plan file (repo):** [`.cursor/plans/deepvariant_haploid_dv110.plan.md`](deepvariant_haploid_dv110.plan.md) (this file) — safe to commit; resume work here. A copy may also exist under `~/.cursor/plans/` for Cursor UI history.

## Goal

Use a **`gender`** column on the sample sheet with values **`male`** or **`female`** only, mapped to **`meta.karyotype`** **`XY`** or **`XX`**, to drive **TRGT** (`--karyotype`), **DeepVariant** (`--haploid_contigs`, optional **`--par_regions_bed`**), and **`vcf_filter`** DV mode **per sample**.

## Context

- [`main.nf`](../../main.nf): **`process trgt`** invokes **`trgt genotype --karyotype $trgt_karyotype`** ([lines ~233–266](../../main.nf)); today **`trgt_karyotype`** comes from **`Channel.value(params.trgt_karyotype)`** — **one value for all samples**.
- **`deepv`** runs DeepVariant **1.10.0** without haploid flags today.
- [`examples/sample_sheet.csv`](../../examples/sample_sheet.csv) has **`sample_name`** and **`path`** only ([Readme](../../Readme.md)).

## Design choices

### Sample sheet: `gender` column

| Topic | Recommendation |
|--------|----------------|
| **Column name** | **`gender`**. |
| **Allowed values** | **`male`** or **`female`** only (normalize with **trim** + **case-insensitive** compare, then emit canonical lowercase in errors). **No** **`XX`**/**`XY`** in the sheet — mapping is **`female` → XX**, **`male` → XY**. |
| **Internal representation** | **`meta.karyotype`** ∈ **`{XX, XY}`** for TRGT’s **`--karyotype`** and downstream DV/filter logic. |
| **Fallback** | If **`gender`** is missing or empty: use **`params.trgt_karyotype`** (default **`XX`** in [`nextflow.config`](../../nextflow.config)); document. |

### TRGT (explicit)

| Topic | Recommendation |
|--------|----------------|
| **Process signature** | Keep **`process trgt`** script as **`--karyotype $karyotype`** (or rename input **`val(trgt_karyotype)`** → **`val(karyotype)`**) where the value is **`meta.karyotype`** per emission — **not** a global channel. |
| **Workflow combine** | Replace **`.combine(Channel.value(params.trgt_karyotype))`** with karyotype carried on **`meta`** so each **`trgt`** task gets the correct **`XX`**/**`XY`** for that sample’s chromosomes. |
| **Params** | **`params.trgt_karyotype`** remains as **fallback** when **`gender`** absent; optional: keep workflow-level validation or validate only fallback path. |
| **Downstream TRGT VCF** | **`filter_vcf`** mode **`trgt`** / **`vcf_filter.py`** TRGT branch already branches on sex chromosomes using **`_is_sex_chromosome`** — ensure **`TRGT_record_filter`** behavior stays consistent when karyotype is per-sample (**male** → hemizygous chrX/chrY handling already intended). No change required unless manual testing shows gaps. |

### DeepVariant / PAR / DV filter

| Topic | Recommendation |
|--------|----------------|
| **Haploid DV flags** | **`meta.karyotype == 'XY'`** → **`--haploid_contigs`** (+ optional **`--par_regions_bed`**); **`XX`** → omit. |
| **Config** | **`deepvariant_haploid_contigs`**, optional **`deepvariant_par_regions_bed`**, optional **`deepvariant_version`**. |
| **DV filter** | Pass **`meta.karyotype`** into **`vcf_filter`** for mode **`dv`**. |

## Implementation steps

1. **Sample sheet + docs** — Add **`gender`** (**`male`**/**`female`**) to **[`examples/sample_sheet.csv`](../../examples/sample_sheet.csv)**; **[`Readme.md`](../../Readme.md)** documents column, mapping, fallback.

2. **`main.nf` — parse `gender` → `meta.karyotype`** — **`female`→`XX`**, **`male`→`XY`**; error on any other non-empty value; empty/missing → **`params.trgt_karyotype`**.

3. **TRGT — [`main.nf`](../../main.nf) `process trgt` + workflow**  
   - Inputs: pass **`val(karyotype)`** from **`meta`** (adjust **`combine`** so each tuple supplies per-sample karyotype; remove **`Channel.value(params.trgt_karyotype)`**).  
   - Script: **`--karyotype ${karyotype}`** (equivalent to today’s variable wired per sample).

4. **`nextflow.config`** — **`deepvariant_*`** params as above.

5. **`process deepv` + workflow** — **`--haploid_contigs`** / **`--par_regions_bed`** from **`meta.karyotype`**; PAR staging channel.

6. **`filter_vcf` / [`bin/vcf_filter.py`](../../bin/vcf_filter.py)** — Per-sample karyotype for **`dv`** mode; verify **`trgt`** mode with per-sample **XX**/**`XY`** if any logic assumed global karyotype (likely none).

## Validation (manual)

- **`gender=female`** → **`trgt`** **`--karyotype XX`**; **`deepv`** without haploid flags.  
- **`gender=male`** → **`trgt`** **`--karyotype XY`**; **`deepv`** with **`--haploid_contigs`** (and PAR when configured).  
- Mixed sheet → each sample correct for TRGT and DV.  
- **`Male`**/**`MALE`** whitespace → accepted after normalization.  
- Invalid string → clear error.  
- Missing **`gender`** → **`params.trgt_karyotype`** fallback.

## Out of scope (unless you ask)

- **`XX`**/**`XY`** literals in the sample sheet (use **`male`**/**`female`** only).  
- Custom ploidy beyond **XX**/**`XY`**.  
- DeepVariant image other than **1.10.0** without a separate decision.

## Open questions

- **PAR vs strict HET on filtered DV output** (XY runs): same as before — intersect PAR BED in **`vcf_filter`** vs document approximation.
