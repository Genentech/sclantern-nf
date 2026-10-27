include { sort_index as sort_index_orig } from './modules/samtools_sort_index.nf'

/**
 * Map sample_sheet `gender` (male|female) to TRGT/DV karyotype XX|XY.
 * Empty/missing gender uses params.trgt_karyotype as fallback.
 */
String row_karyotype(row) {
    if (!row.containsKey('gender') || row.gender == null || row.gender.toString().trim().isEmpty()) {
        return params.trgt_karyotype
    }
    def g = row.gender.toString().trim().toLowerCase()
    if (g == 'female') {
        return 'XX'
    }
    if (g == 'male') {
        return 'XY'
    }
    throw new IllegalArgumentException(
        "gender must be 'male' or 'female' (or empty for params.trgt_karyotype fallback), got: ${row.gender}")
}

process split_bam_by_chrom {
    label "shortJob"
    label "tinyMem"
    
    input:
    tuple val(meta), path(in_bam), path(in_bam_bai)
    each chrom

    output:
    tuple(val(meta), val(chrom),
          path("${meta.sample}.${chrom}.bam"))

    script:
    """
    samtools view \
        -o "${meta.sample}.${chrom}.bam" \
        ${in_bam} \
        ${chrom}
    """
}

process bam_for_cv {
    label "lowMem"
    label "parallel"

    input:
    tuple val(meta), path(in_bam)
    path ref_fa

    output:
    tuple(val(meta), path("${in_bam.baseName}.tagged.bam"))

    script:
    """
    bam_for_cv.py \
        --sample_name ${meta.sample} \
        --bam $in_bam \
        --genome $ref_fa  \
        --outbam ${in_bam.baseName}.tagged.bam \
        --thread $task.cpus
    """
}

process bam_to_fq {
    label "tinyMem"
    label "shortJob"

    input:
    tuple(val(meta), path(in_bam))

    output:
    tuple(val(meta), path("${in_bam.baseName}.fq.gz"))

    script:
    """
    samtools bam2fq $in_bam > ${in_bam.baseName}.fq
    gzip ${in_bam.baseName}.fq
    """
}

process index_orig_fasta {
    label "tinyMem"
    label "shortJob"

    input:
    path(ref_fa)

    output:
    path("${ref_fa}.fai")

    script:
    """
    samtools faidx ${ref_fa}
    """
}

process split_fasta {
    label "tinyMem"
    label "shortJob"

    input:
    path(ref_fa)
    path(ref_fa_fai)
    each chrom

    output:
    tuple(val(chrom),
          path("${ref_fa.baseName}.${chrom}.fasta"),
          path("${ref_fa.baseName}.${chrom}.fasta.fai"))

    script:
    """
    samtools faidx ${ref_fa} ${chrom} > ${ref_fa.baseName}.${chrom}.fasta
    samtools faidx ${ref_fa.baseName}.${chrom}.fasta
    """
}

process split_bed {
    label "tinyMem"
    label "shortJob"

    input:
    path(repeats_bed)
    each chrom

    output:
    tuple(val(chrom),
          path("${repeats_bed.baseName}.${chrom}.bed"))

    script:
    """
    grep '^${chrom}[[:space:]]' ${repeats_bed} > ${repeats_bed.baseName}.${chrom}.bed
    """
}

process split_bed_chunks {
    label "tinyMem"
    label "shortJob"

    input:
    tuple(val(chrom), path(chrom_bed))
    val(max_loci)

    output:
    tuple(val(chrom), path("chunk.*.bed"))

    script:
    """
    python3 -c "
import math, sys

max_loci = int(sys.argv[1])
loci = []
with open(sys.argv[2]) as f:
    for line in f:
        p = line.split('\\t')
        loci.append((int(p[1]), int(p[2]), line))

n = len(loci)
if n == 0:
    open('chunk.000.bed', 'w').close()
    sys.exit(0)

k = max(1, math.ceil(n / max_loci))

def find_clean_splits(loci, k):
    n = len(loci)
    splits = []
    for i in range(1, k):
        approx = int(round(n / k * i))
        lo = max(0, approx - 1000)
        max_end = max(l[1] for l in loci[lo:approx + 1])
        j = approx
        while j < n and loci[j][0] <= max_end:
            max_end = max(max_end, loci[j][1])
            j += 1
        if j >= n:
            break
        splits.append(j)
    return splits

splits = find_clean_splits(loci, k)
bounds = [0] + splits + [n]

for idx in range(len(bounds) - 1):
    fname = f'chunk.{idx:03d}.bed'
    with open(fname, 'w') as out:
        for _, _, line in loci[bounds[idx]:bounds[idx + 1]]:
            out.write(line)
" "${max_loci}" "${chrom_bed}"
    """
}

process run_minimap {
    label "highMem"
    label "veryParallel"

    input:
    tuple(val(chrom), val(meta), path(in_fq), path(ref_fa), path(ref_fa_fai))

    output:
    tuple(val(meta), path("${in_fq.baseName}.remapped.bam"))

    script:
    """
    minimap2 \
        -ax splice -uf -C5 \
        -t $task.cpus \
        --secondary=no \
        $ref_fa \
        $in_fq \
        | samtools view -bSh -F 2308 \
        > ${in_fq.baseName}.remapped.bam
    """
}

include { sort_index as sort_index_remapped } from './modules/samtools_sort_index.nf'

process gatk_ref_dict {
    label "lowMem"

    input:
    tuple(val(chrom), path(in_fa), path(in_fa_fai))

    output:
    tuple(val(chrom), path(in_fa), path(in_fa_fai), path("${in_fa.baseName}.dict"))

    script:
    """
    gatk CreateSequenceDictionary -R $in_fa
    """
}

// TODO: is gatk still needed now that minimap2 has preset options for
// scisoseq?

process gatk_ncigar {
    label "veryParallel"
    label "highMem"

    input:
    tuple(
        val(chrom),
        val(meta), path(sorted_bam), path(sorted_bam_bai),
        path(ref_fa), path(ref_faidx), path(ref_dict)
    )

    output:
    tuple(val(meta), path(sorted_bam), path(sorted_bam_bai),
          path("${sorted_bam.baseName}.sncr.bam"),
          path("${sorted_bam.baseName}.sncr.bai"))

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}G -XX:+UseParallelGC -XX:ParallelGCThreads=${task.cpus}" \
        SplitNCigarReads \
        -R $ref_fa \
        -I $sorted_bam \
        -O ${sorted_bam.baseName}.sncr.bam
    """
}

process flag_correction {
    label "veryParallel"
    label "highMem"
    
    input:
    tuple(val(meta),
          path(orig_bam), path(orig_bam_bai),
          path(sncr_bam), path(sncr_bam_bai))

    output:
    tuple(val(meta),
          path("${sncr_bam.baseName}.fc.bam"),
          path("${sncr_bam.baseName}.fc.bam.bai"))

    script:
    """
    flagCorrection.py $orig_bam $sncr_bam ${sncr_bam.baseName}.fc.bam $task.cpus
    samtools index -@ $task.cpus ${sncr_bam.baseName}.fc.bam
    """
}

process samtools_merge_flag_correction {
    label "lowMem"
    label "parallel"

    publishDir params.outdir, mode: 'copy'

    input:
    tuple(val(sample),
          path(bam_files),
          path(bai_files))

    output:
    path("${sample}.flag_corrected.bam")
    path("${sample}.flag_corrected.bam.bai")
         
    
    script:
    """
    samtools merge -@ $task.cpus -o tmp.bam ${bam_files}
    samtools sort -@ $task.cpus -o ${sample}.flag_corrected.bam tmp.bam
    rm tmp.bam
    samtools index -@ $task.cpus ${sample}.flag_corrected.bam
    """
}

process publish_counts {
    label "tinyMem"
    label "shortJob"

    publishDir params.outdir, mode: 'copy'

    input:
    tuple(val(sample), path(counts))

    output:
    path("combined.${sample}.allele_read_count.tsv")

    script:
    """
    cp $counts combined.${sample}.allele_read_count.tsv
    """
}

include { merge_and_count } from "./workflows/merge_and_count.nf"
include { call_variants } from './workflows/call_variants.nf'
// A workflow can only be called once, so each cluster/recall pass has its own alias.
include {
    cluster_iteration as cluster_iteration1;
    cluster_iteration as cluster_iteration2;
    cluster_iteration as cluster_iteration3;
    cluster_iteration as cluster_iteration4;
    cluster_iteration as cluster_iteration5
} from './workflows/cluster_iteration.nf'

workflow {
    if ( !(params.trgt_karyotype in ['XX', 'XY']) ) {
        error "params.trgt_karyotype must be 'XX' or 'XY' (TRGT preset strings), got: ${params.trgt_karyotype}"
    }

    def run_trgt = params.runTrgt.toString().toBoolean()
    def run_deepv = params.runDeepv.toString().toBoolean()
    def run_bcftools = params.runBcftools.toString().toBoolean()
    def run_lofreq = params.runLofreq.toString().toBoolean()
    // Number of cluster/recall passes; true/false are accepted as 1/0.
    def rerun = params.cluster_rerun_calling.toString()
    if (!(rerun ==~ /true|false|[0-5]/)) {
        error "--cluster_rerun_calling must be an integer from 0 to 5, got: ${rerun}"
    }
    def n_rerun = rerun == 'true' ? 1 : rerun == 'false' ? 0 : rerun.toInteger()
    if (n_rerun > 0 && !(run_trgt || run_deepv || run_bcftools || run_lofreq)) {
        error '--cluster_rerun_calling requires at least one enabled variant caller.'
    }

    def missing = []
    if (!params.sample_sheet) {
        missing << '--sample_sheet'
    }
    if (!params.ref_fa) {
        missing << '--ref_fa'
    }
    if (!params.outdir) {
        missing << '--outdir'
    }
    if (missing) {
        error "Missing required parameter(s): ${missing.join(', ')}. If you used line continuations (backslash), keep each flag on the same logical line as its value (e.g. --ref_fa /path/to/ref.fasta \\)."
    }
    if ((run_trgt || run_deepv) && !params.repeats_bed) {
        error "Missing --repeats_bed (required when --runTrgt or --runDeepv is enabled)."
    }

    chroms = params.chroms.split(',').collect { "chr$it" }
    
    samples_split = Channel.fromPath(params.sample_sheet).splitCsv(header: true)
    in_bam_ch = samples_split.map { row ->
        tuple([sample: row.sample_name, karyotype: row_karyotype(row)], file(row.path))
    }

    par_bed_for_deepv = params.deepvariant_par_regions_bed
        ? Channel.value(file(params.deepvariant_par_regions_bed, checkIfExists: true))
        : Channel.value(file("${projectDir}/assets/NO_PAR.bed", checkIfExists: true))

    sort_index_orig(in_bam_ch)
    
    split_bam_by_chrom(sort_index_orig.out, chroms)

    bam_for_cv(split_bam_by_chrom.out.map{
        meta, chrom, bam ->
        tuple(meta + [chrom: chrom], bam)
    }, params.ref_fa)

    bam_to_fq(bam_for_cv.out)

    index_orig_fasta(params.ref_fa)
    split_fasta(params.ref_fa, index_orig_fasta.out, chroms)

    run_minimap(
        bam_to_fq.out.map{
            meta, fq ->
            tuple(meta.chrom, meta, fq)
        }.combine(
            split_fasta.out,
            by: 0
        )
    )

    sort_index_remapped(run_minimap.out)

    gatk_ref_dict(split_fasta.out)

    gatk_ncigar(
        sort_index_remapped.out.map{
            meta, bam, bai ->
            tuple(meta.chrom, meta, bam, bai)
        }.combine(
            gatk_ref_dict.out,
            by: 0
        )
    )

    flag_correction(gatk_ncigar.out)

    flag_correction_bam = flag_correction.out.map{
        meta, bam, bai ->
        tuple(meta.sample, bam)
    }.groupTuple()

    flag_correction_bai = flag_correction.out.map{
        meta, bam, bai ->
        tuple(meta.sample, bai)
    }.groupTuple()

    samtools_merge_flag_correction(
        flag_correction_bam.combine(
            flag_correction_bai,
            by: 0
        )
    )

    caller_bed = Channel.empty()
    if (run_trgt || run_deepv) {
        split_bed(params.repeats_bed, chroms)
        caller_bed = split_bed.out
    }

    trgt_bed_chunks = Channel.empty()
    if (run_trgt) {
        // Split each per-chr BED into equal-loci chunks for parallelism
        split_bed_chunks(split_bed.out, params.trgt_loci_per_chunk)

        // Flatten chunks: (chrom, path) -> (chrom, chunk_idx, path) per chunk file
        trgt_bed_chunks = split_bed_chunks.out.flatMap { chrom, chunk_beds ->
            def beds = chunk_beds instanceof List ? chunk_beds : [chunk_beds]
            beds.sort { it.name }.withIndex().collect { bed, idx -> tuple(chrom, idx, bed) }
        }

    }
    if (run_trgt || run_deepv || run_bcftools || run_lofreq) {
        call_variants(flag_correction.out, gatk_ref_dict.out, caller_bed,
                      trgt_bed_chunks, par_bed_for_deepv)
        // Count every sample against the same cross-caller variant catalog.
        // Full BAMs include loci outside TRGT's repeat-spanning read subset.
        merge_and_count(
            call_variants.out.vcfs,
            flag_correction.out,
            gatk_ref_dict.out
        )

        // Each pass reclusters on the previous pass's counts.

        // NOTE: we could instead use "proper" iteration via run-until
        // with topic channels, or via Nextflow's experimental feature
        // recurse(). However these have other limitations, such as
        // not allowing reduction operators like .collect(), which
        // requires some gymnastics to avoid; for now, we opt for the
        // ugly, but simpler approach of hard-coded iterations
        counts = merge_and_count.out.counts
        if (n_rerun >= 1) {
            counts = cluster_iteration1(counts, flag_correction.out, gatk_ref_dict.out,
                                         caller_bed, trgt_bed_chunks, par_bed_for_deepv)
        }
        if (n_rerun >= 2) {
            counts = cluster_iteration2(counts, flag_correction.out, gatk_ref_dict.out,
                                         caller_bed, trgt_bed_chunks, par_bed_for_deepv)
        }
        if (n_rerun >= 3) {
            counts = cluster_iteration3(counts, flag_correction.out, gatk_ref_dict.out,
                                         caller_bed, trgt_bed_chunks, par_bed_for_deepv)
        }
        if (n_rerun >= 4) {
            counts = cluster_iteration4(counts, flag_correction.out, gatk_ref_dict.out,
                                         caller_bed, trgt_bed_chunks, par_bed_for_deepv)
        }
        if (n_rerun >= 5) {
            counts = cluster_iteration5(counts, flag_correction.out, gatk_ref_dict.out,
                                         caller_bed, trgt_bed_chunks, par_bed_for_deepv)
        }
        // Only the last pass's counts are published.
        publish_counts(counts)
    }
}
