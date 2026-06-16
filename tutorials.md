# tutorials — scrnallt-nf

Concepts and methods used in this pipeline. Wiki-style — each section explains the idea,
why we use it here, how it works, and what to watch out for.

**Table of contents**

1. [TRGT BED parallelization by equal-loci chunks](#trgt-bed-parallelization-by-equal-loci-chunks)
2. [Read quality in MAS-seq / Kinnex BAMs](#read-quality-in-mas-seq--kinnex-bams)
3. [Why bam2fastq + remapping exists — and when it can be skipped](#why-bam2fastq--remapping-exists--and-when-it-can-be-skipped)
4. [MAPQ in pbmm2 vs minimap2 spliced alignments](#mapq-in-pbmm2-vs-minimap2-spliced-alignments)
5. [Allele assignment by pairwise alignment score](#allele-assignment-by-pairwise-alignment-score)
6. [samtools merge vs cat for coordinate-sorted BAMs](#samtools-merge-vs-cat-for-coordinate-sorted-bams)

---

## TRGT BED parallelization by equal-loci chunks

### What it is
Instead of running TRGT genotyping once per chromosome (24 tasks), we split each
per-chromosome BED file into N equal-loci chunks and run N tasks per chromosome.
The results are concatenated afterward with `bcftools concat -a` (VCF) and `samtools merge` (BAM).

### Why we use it here
TRGT runtime scales roughly linearly with loci count. Large chromosomes (chr1: ~2.8M loci)
took 3–5 hours with a single task. At 500K loci/chunk, chr1 becomes 6 parallel tasks,
reducing wall time from ~4 hr to ~45 min (~5× speedup confirmed in practice).

### How it works
`split_bed_chunks` (Python, `main.nf:137`) splits the BED using `find_clean_splits()`:

1. Compute `k = ceil(n / max_loci)` chunks.
2. Walk forward from approximate split point (`i * n/k`) until no locus straddles the boundary
   (tracking `max_end` of all loci seen so far). This ensures no tandem repeat locus is cut mid-entry.
3. Write zero-padded chunk files: `chunk.000.bed`, `chunk.001.bed`, ... so `ls | sort` gives
   correct order for concatenation.

Chunk sizes are nearly equal: max imbalance observed ≤ 1.08× across all chroms.

### How we applied it
`params.trgt_loci_per_chunk = 500000` in `nextflow.config`.
The Nextflow channel flattens chunks via `flatMap`, so each chunk gets its own `trgt` task.
`groupTuple(by: [0, 1])` collects by `(chrom, chunk_idx)` for concat.

Confirmed speedups (pub_10K, June 2026):

| Chunks | Speedup |
|--------|---------|
| 1 | 1.0× |
| 2 | 1.6–3.0× |
| 3 | 2.3–2.7× |
| 4 | 2.8–3.6× |
| 6 (chr1) | ~5.1× |

### Gotchas
- **`bcftools concat -a`** is required (not plain `concat`) — chunked VCFs can have overlapping
  position ranges at boundaries. `-a` = allow overlaps.
- **`samtools merge`** is required (not `cat`) — chunk BAMs are sorted internally but reads
  near split boundaries from adjacent chunks interleave in coordinate space. `cat` produces
  unsorted output; `merge` does a coordinate-aware merge. See commit `026a20f`.
- Very small chromosomes (chrY, chr21, chr22) get k=1 — no parallelism, minimal overhead.

---

## Read quality in MAS-seq / Kinnex BAMs

### What it is
PacBio MAS-seq / Kinnex single-cell RNA-seq produces CCS (Circular Consensus Sequence) reads,
each assembled from multiple subreads of the same ZMW (Zero-Mode Waveguide). The pipeline
produces a `scisoseq.mapped.bam` with per-read quality metadata in BAM tags.

### Why we use it here
Understanding which tags carry meaningful quality information tells us which reads to trust
for variant assignment (`allele_read_count.py`) and which to filter.

### Key tags in `scisoseq.mapped.bam` (pbmm2-aligned)

| Tag | Type | Meaning | Useful threshold |
|-----|------|---------|-----------------|
| MAPQ field | int 0–60 | pbmm2 alignment uniqueness | ≥ 20 for unique; 0 = multi-mapper |
| `ic` | int | Number of CCS subreads (passes) used | ≥ 2 (single-pass has ~1.5× higher error rate) |
| `mg` | float % | Mean CCS quality (0–100%) | ≥ 99% (removes ~6% low-quality tail) |
| `NM` | int | Edit distance vs reference | ≤ 5 for well-aligned |
| `CB` | string | Cell barcode (corrected) | Must be in cell whitelist |
| `XM` | string | UMI | — |
| `zm` | int | ZMW hole number | Links back to raw HiFi BAM via `np`/`rq` tags |
| `im` | string | Source molecule IDs (comma-sep) | For dedup tracing |
| qual | — | **Absent** — pbmm2 strips base qualities | Use `mg` instead |

### Observed distribution (S41, 50k read sample, June 2026)
- MAPQ=60: **80.3%** of reads — uniquely mapping, high confidence
- MAPQ=0: **9.6%** — multi-mappers (repetitive regions, paralogous genes)
- `ic` distribution: 64% single-pass (ic=1), 24% two-pass, 8% three-pass
- `mg`: median 99.84%, min 83.9%; ~6% below 99%
- MAPQ=0 reads are NOT lower quality by `mg` or `ic` — they map ambiguously, not noisily

### Gotchas
- **No base quality scores** (`qual = None` for all reads) — pbmm2 strips them.
  This is why `bam_for_cv.py` remaps via minimap2: to regenerate base qualities.
  But `allele_read_count.py` never uses base qualities (uses pairwise alignment score instead).
- **`ic` and `mg` are lost after `bam_to_fq`** — `samtools bam2fq` outputs sequence + quality only.
  To use these for filtering, carry them through the read name (like CB/UMI) or pass the original BAM.
- **Don't conflate MAPQ=0 with low-quality reads** — they are independent axes.

---

## Why bam2fastq + remapping exists — and when it can be skipped

### What it is
The pipeline converts `scisoseq.mapped.bam` → FASTQ → remaps with `minimap2 -ax splice`
before variant calling. This is the `bam_to_fq → run_minimap → gatk_ncigar` chain.

### Why it was introduced
`bam_for_cv.py` (line 71) explicitly states: "no sequence quality, would do remapping to
generate a uniform sequence quality." pbmm2 strips base quality scores from aligned BAMs.
Some downstream tools (GATK SplitNCigarReads) require base qualities to be present.

### Who actually needs the remapped BAM

| Consumer | Needs remap? | Reason |
|----------|-------------|--------|
| `gatk_ncigar` (SplitNCigarReads) | ✅ Yes | Requires base qualities for indel realignment |
| DeepVariant | ✅ Yes (via gatk_ncigar output) | Base qualities used for variant quality scoring |
| TRGT genotyping | ❌ No | Uses spanning reads only; base quality irrelevant |
| `allele_read_count.py` | ❌ No | Uses pairwise alignment score, not base quality or MAPQ |

### Implication: potential optimization
For the TRGT + allele_read_count branch, the original pbmm2 BAM could be used directly,
saving ~1 hr of minimap2 + GATK wall time per sample. The DeepVariant branch must keep the
remap. This would require splitting the workflow into two BAM tracks after `bam_for_cv`.

### Gotchas
- **MAPQ degrades after remap**: pbmm2 gives 80% MAPQ=60; minimap2 `-ax splice` gives many
  more MAPQ=0 due to conservative splice-junction scoring. Filtering on remapped MAPQ discards
  more reads than filtering on pbmm2 MAPQ for the same threshold.
- **`bam_for_cv.py` has a dead code path**: the remap logic in `bam_process()` is never
  actually executed — the function calls `add_tags()` then returns without remapping even
  when `qual_flag = False`. The remapping happens downstream in a separate NXF process.

---

## MAPQ in pbmm2 vs minimap2 spliced alignments

### What it is
MAPQ (mapping quality) encodes the probability that a read is misaligned:
`MAPQ = -10 * log10(P(wrong position))`. MAPQ=60 means P < 10⁻⁶; MAPQ=0 means ambiguous.

### pbmm2 (input BAM)
pbmm2 is PacBio's minimap2 wrapper tuned for long-read CCS/HiFi. It gives a well-calibrated
MAPQ distribution: 80% MAPQ=60 (unique), ~10% MAPQ=0 (multi-mappers in repetitive regions),
flat distribution 1–59. MAPQ=0 here is meaningful: the read genuinely maps to multiple places.

### minimap2 `-ax splice` (after remapping)
The spliced preset for long-read RNA-seq cannot distinguish "ambiguous because multi-mapped"
from "ambiguous because this read spans a novel junction". It conservatively assigns MAPQ=0 to
many reads that pbmm2 confidently places at MAPQ=60. The resulting MAPQ distribution is much
less useful as a quality filter.

### Practical consequence
- If filtering on MAPQ, use the **pbmm2 input BAM** MAPQ (tag: original MAPQ field), not
  the remapped BAM MAPQ. The input MAPQ is available in `scisoseq.mapped.bam` before any
  pipeline processing.
- For `allele_read_count.py`: even the remapped MAPQ=0 flag is useful as a last-resort
  filter (definitively ambiguous reads), but MAPQ thresholds above 1 will silently discard
  good reads that pbmm2 would have kept.

---

## Allele assignment by pairwise alignment score

### What it is
`allele_read_count.py` assigns each read overlapping a variant locus to an allele by running
a pairwise global alignment (Biopython `PairwiseAligner`) between the read subsequence and
each possible allele sequence (ref + all alts, flanked). The allele with the highest alignment
score wins.

### Why we use it here
Unlike SNP pileup, pairwise alignment handles indel variants correctly — a deletion in the
read still aligns to the reference allele without counting as a mismatch. This is important
for CHIP variants like ASXL1 frameshift insertions.

### How it works
1. `ref_to_alt(seq, ref, alts, pos)` builds all allele sequences (sorted longest-first to
   avoid length-biased scoring).
2. For each read overlapping the locus: extract the subsequence at the variant position ± flank.
3. Align each allele sequence; assign the allele with the highest positive score.
4. Reads where all scores ≤ 0 are discarded (no confident alignment).
5. Cell barcode and UMI are parsed from the read qname
   (`molecule/ID_CB_UMI_SAMPLE` → fields by `_` split).

### Gotchas
- **No read quality filtering** — all reads that fetch from the locus are used, including
  MAPQ=0, secondary-adjacent, and low-quality reads. This is the main improvement target (see todo.md).
- **Flank = 0 by default** — the assignment uses only the variant position bases with no
  flanking context. Increasing flank improves disambiguation for complex indels.
- **Cell barcode in qname, not CB tag** — `add_tags()` in `read_name_tag.py` encodes CB and UMI
  into the read name. If the encoding format changes, the regex in `assignments_to_counts()` breaks.

---

## samtools merge vs cat for coordinate-sorted BAMs

### What it is
Both `samtools cat` and `samtools merge` combine multiple BAM files into one. They behave
differently with respect to coordinate order.

### `samtools cat`
Byte-level concatenation. The output BAM contains the reads in the same order as the inputs,
one file after another. If input files are individually coordinate-sorted, the output is only
coordinate-sorted if the last coordinate of file N ≤ first coordinate of file N+1 for all N.

### `samtools merge`
Performs a k-way merge using a priority queue. The output is coordinate-sorted regardless
of the relationship between input files. Much slower for large files.

### Why this matters for TRGT chunks
TRGT spanning reads from a chunk can span the chunk boundary. A read at position 47,472,131
(end of chunk 0) and a read at 47,472,132 (start of chunk 1) may originate from reads on
both sides of the split. `samtools cat` places all chunk-0 reads before all chunk-1 reads,
producing an output where 47,472,131 is followed by earlier chunk-1 coordinates — not sorted.
`samtools index` then fails: `[E::hts_idx_push] Unsorted positions`.

`samtools merge -f -b bam_list.txt` solves this correctly. Cost: ~10–30s extra per concat job.

### Lesson
Always use `samtools merge` when concatenating BAMs whose coordinate ranges can overlap or
interleave (chunked data, scattered reads). Use `samtools cat` only when you are certain
the inputs are non-overlapping and ordered.

Fixed in: commit `026a20f` (2026-06-16).
