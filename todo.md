# todo — scrnallt-nf

Work in progress and planned improvements. Updated 2026-06-16.

---

## In progress

- [~] **pub_10K TRGT5 v4b pipeline run** — allele_read_count matrix for pub_10K still pending.
  `count_read_alleles` OOMed at 48 GB for chrX; bumped to 64→128→192 GB in overrides.config.
  Currently re-running from minimap (cache invalidated by partial v4 run).
  tmux: `immunefitness-trgt5-pub10k-v4b`

---

## Read quality / variant filtering improvements

Investigated 2026-06-16. See `tutorials.md#read-quality-in-mas-seq-bams` for background.

- [ ] **Add MAPQ filter to `allele_read_count.py`** — currently zero read filtering.
  Add `if read.mapping_quality < min_mapq: continue` inside `loci_assign_reads()`.
  Use MAPQ from the **remapped** BAM (minimap2), threshold ≥ 1 (lenient) or ≥ 20 (strict).
  Even minimap2's conservative MAPQ=0 usefully flags definitively ambiguous loci.
  File: `bin/allele_read_count.py:70` (`loci_assign_reads` → `bam.fetch` loop).

- [ ] **Carry `ic` (CCS pass count) tag through bam2fq → remap → allele_read_count** —
  `ic` is stripped by `samtools bam2fq`. Options:
  (a) embed `ic` value in read name alongside CB/UMI in `bam_for_cv.py` / `read_name_tag.py`
  (b) pass original BAM alongside remapped BAM and join by qname at count step.
  Threshold: `ic ≥ 2` removes ~36% of reads (single-pass) with ~1.5× higher error rate.

- [ ] **Add `mg` (mean CCS quality) filter** — `mg` tag also present in input BAM, also stripped.
  Same carry-through options as `ic`. Threshold: `mg ≥ 99%` (removes ~6% tail).
  Less impactful than `ic` filter alone; most reads are already high-quality.

- [ ] **Cell-barcode filter: restrict to `RealCell = cell` barcodes** —
  `bcstats_report.tsv.gz` (in `2-DeduplicatedReads/`) has per-barcode `RealCell` column.
  About 9% of reads come from non-cell barcodes.
  Join on `CB` tag before pileup in `allele_read_count.py`.
  File: `bin/allele_read_count.py` — pass whitelist as `--cell_barcodes` arg.

- [ ] **`pass_pigeon_filter` transcript-level gate** —
  `scisoseq.annotated.info.csv` (from `4-SeuratMatrix/`) is keyed by read qname (`molecule/...`)
  and has `pass_pigeon_filter = PASS/FAIL`.
  Reads from poorly-assembled transcripts (FAIL) could have chimeric sequence near variant loci.
  Join by qname in `allele_read_count.py`; pass CSV path as `--pigeon_info` arg.
  Moderate impact — depends on fraction of FAIL reads at variant loci.

- [ ] **Evaluate skipping bam2fastq + remapping for TRGT and allele_read_count** —
  The remap exists to regenerate base qualities (pbmm2 strips them).
  TRGT doesn't use base qualities. `allele_read_count.py` doesn't use base qualities.
  Only `gatk_ncigar` (SplitNCigarReads, needed for DeepVariant) truly requires the remapped BAM.
  Feasibility: pass original `scisoseq.mapped.bam` directly to TRGT + allele_read_count,
  keep remap only for the DeepVariant branch.
  Benefit: saves ~1 hr of minimap2 + GATK wall time per sample.
  Risk: pbmm2 and minimap2 splice alignments differ slightly; need to verify TRGT spanning BAM
  quality is equivalent.

---

## Pipeline architecture

- [x] **`--runTrgt` / `--runDeepv`** — independent boolean flags (default true) to enable each variant-calling branch.
  Use `--runDeepv false -resume` to re-genotype with TRGT only (cached preprocess reused).
  Set both to false for preprocessing only.

- [ ] **NXF cache backup before risky resumes** — when scratch fills mid-run, NXF writes
  incomplete/corrupt task entries into the RocksDB journal, overwriting previously good cached
  entries. The v4 run (scratch filled) corrupted the v3 cache, forcing full re-run of minimap
  through allele_read_count (~3 hr lost). **Mitigation:** before resuming after a
  scratch-full failure, either:
  (a) `cp -r .nextflow/cache/<uuid>/db .nextflow/cache/<uuid>/db.bak` before launching, or
  (b) `nextflow clean -f -but last` to prune stale entries first.
  Cache DB lives at: `<workdir>/.nextflow/cache/<uuid>/db/`

- [ ] **`samtools merge` for concat_trgt_chunks** — fixed in commit `026a20f` (2026-06-16).
  `samtools cat` produced unsorted spanning BAMs at chunk boundaries; replaced with
  `samtools merge -f -b`. ✅ Verified working for all 24 chroms.

- [ ] **TRGT BED chunk size tuning** — current `trgt_loci_per_chunk = 500000`.
  Confirmed 5–6× speedup on chr1 (6 chunks). Consider reducing to 300K for smaller chroms
  to improve parallelism on samples with many cells (pub_10K: ~10K cells vs 16 pilot samples).

- [ ] **Merge TRGT5 branch → main** — pending pub_10K pipeline validation.
  Once `merge_and_count_trgt` matrix is verified, squash-merge TRGT5 → main in scrnallt-nf.

---

## Quality and correctness

- [ ] **Validate allele_read_count matrix for pub_10K** — compare per-cell VAF at known
  CHIP loci (SRSF2, TET2, ASXL1) to WES bulk VAF from dataset.md. Expect concordance ±0.1.

- [ ] **HG002 negative control** — run pub_10K pipeline on HG002 BAM.
  HG002 has no somatic CHIP variants; any CHIP calls are pipeline artifacts.
  Use to calibrate false-positive rate for allele_read_count.py.

- [ ] **Investigate MAPQ distribution difference between pbmm2 and minimap2** —
  pbmm2 input BAM: 80% MAPQ=60, flat distribution 1–59, ~10% MAPQ=0.
  After remapping with `minimap2 -ax splice`: MAPQ distribution collapses — many more MAPQ=0.
  Quantify the loss per sample and assess impact on allele assignment accuracy.
  Script: compare MAPQ histograms between `scisoseq.mapped.bam` and `*.flag_corrected.bam`.
