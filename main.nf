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

    beforeScript """
source /apps/rocs/2024.04/x86_64/prefix/usr/share/Lmod/init/bash
module load Micromamba
eval "\$(micromamba shell hook --shell bash)"
micromamba activate scrnalltpre2_trgt5
"""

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

process concat_trgt_chunks {
    label "lowMem"

    publishDir "${params.outdir}/vcf/trgt_raw", mode: 'copy', pattern: "*.vcf.gz*"

    input:
    tuple(val(sample), val(chrom),
          path(vcfs), path(csis),
          path(bams), path(bais),
          val(meta))

    output:
    tuple(val(meta),
          path("${sample}.${chrom}.trgt.spanning.sorted.bam"),
          path("${sample}.${chrom}.trgt.spanning.sorted.bam.bai"),
          path("${sample}.${chrom}.trgt.sorted.vcf.gz"),
          path("${sample}.${chrom}.trgt.sorted.vcf.gz.csi"))

    script:
    """
    # Sort by chunk index embedded in filename as chunkNNN (zero-padded → lexicographic = numeric)
    ls *.trgt.sorted.vcf.gz | sort > vcf_list.txt
    bcftools concat -a -Ob -o ${sample}.${chrom}.trgt.sorted.vcf.gz -f vcf_list.txt
    bcftools index ${sample}.${chrom}.trgt.sorted.vcf.gz

    # merge (not cat) to maintain coordinate sort across chunk boundaries
    ls *.trgt.spanning.sorted.bam | sort > bam_list.txt
    samtools merge -f -b bam_list.txt ${sample}.${chrom}.trgt.spanning.sorted.bam
    samtools index ${sample}.${chrom}.trgt.spanning.sorted.bam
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

process trgt {
    label "veryParallel"
    label "highMem"
    label "longJob"

    input:
    tuple(val(chrom), val(chunk_idx),
          val(meta), path(fc_bam), path(fc_bam_bai),
          path(ref_fa), path(ref_faidx), path(ref_dict),
          path(repeats_bed))

    output:
    tuple(val(meta.sample), val(chrom),
          path("${fc_bam.baseName}.chunk${chunk_idx}.trgt.sorted.vcf.gz"),
          path("${fc_bam.baseName}.chunk${chunk_idx}.trgt.sorted.vcf.gz.csi"),
          path("${fc_bam.baseName}.chunk${chunk_idx}.trgt.spanning.sorted.bam"),
          path("${fc_bam.baseName}.chunk${chunk_idx}.trgt.spanning.sorted.bam.bai"),
          val(meta))

    script:
    """
    trgt genotype \
        --threads ${task.cpus} \
        --genome $ref_fa \
        --repeats $repeats_bed \
        --reads $fc_bam \
        --karyotype ${meta.karyotype} \
        --output-prefix trgt

    bcftools sort -Ob -o ${fc_bam.baseName}.chunk${chunk_idx}.trgt.sorted.vcf.gz trgt.vcf.gz
    bcftools index ${fc_bam.baseName}.chunk${chunk_idx}.trgt.sorted.vcf.gz

    samtools sort -o ${fc_bam.baseName}.chunk${chunk_idx}.trgt.spanning.sorted.bam trgt.spanning.bam
    samtools index ${fc_bam.baseName}.chunk${chunk_idx}.trgt.spanning.sorted.bam
    """
}

process deepv {
    //NOTE memory usage grows with num threads
    //label "veryParallel"
    label "parallel"
    label "highMem"
    label "longJob"

    publishDir "${params.outdir}/vcf/dv_raw", mode: 'copy', pattern: "*.vcf.gz*"

    container "docker://google/deepvariant:${params.deepvariant_version}"

    input:
    tuple(val(chrom),
          val(meta), path(fc_bam), path(fc_bam_bai),
          path(ref_fa), path(ref_faidx), path(ref_dict),
          path(repeats_bed),
          path(par_regions_bed))

    output:
    tuple(val(meta),
          path("${fc_bam.baseName}.deepv.vcf.gz"),
          path("${fc_bam.baseName}.deepv.vcf.gz.tbi"))

    script:
    def haploid_arg = (meta.karyotype == 'XY') ? "--haploid_contigs \"${params.deepvariant_haploid_contigs}\"" : ''
    def par_arg = ''
    if (meta.karyotype == 'XY' && params.deepvariant_par_regions_bed) {
        par_arg = "--par_regions_bed \"${par_regions_bed}\""
    }
    """
    /opt/deepvariant/bin/run_deepvariant \
        --model_type PACBIO \
        --ref "${ref_fa}" \
        --reads "${fc_bam}" \
        --output_vcf "${fc_bam.baseName}.deepv.vcf.gz" \
        --sample_name ${meta.sample} \
        --num_shards "$task.cpus" \
        ${haploid_arg} ${par_arg}
    """
}

process bcftools_call {
    label "parallel"
    label "lowMem"

    publishDir "${params.outdir}/vcf/bcftools_raw", mode: 'copy', pattern: "*.vcf.gz*"

    input:
    tuple(val(chrom),
          val(meta), path(fc_bam), path(fc_bam_bai),
          path(ref_fa), path(ref_faidx), path(ref_dict))

    output:
    tuple(val(meta),
          path("${fc_bam.baseName}.bcftools.vcf.gz"),
          path("${fc_bam.baseName}.bcftools.vcf.gz.csi"))

    script:
    """
    echo "* * * * ${params.bcftools_ploidy}" > ploidy.txt

    bcftools mpileup \
        -f $ref_fa \
        -B \
        -q ${params.bcftools_min_mq} \
        -Q ${params.bcftools_min_bq} \
        -d ${params.bcftools_max_depth} \
        -a "AD,ADF,ADR,DP,SP" \
        --threads $task.cpus \
        $fc_bam \
    | bcftools call \
        -m \
        --ploidy-file ploidy.txt \
        -Oz -o ${fc_bam.baseName}.bcftools.vcf.gz

    bcftools index ${fc_bam.baseName}.bcftools.vcf.gz
    """
}

process lofreq_call {
    label "parallel"
    label "midMem"

    publishDir "${params.outdir}/vcf/lofreq_raw", mode: 'copy', pattern: "*.vcf.gz*"

    input:
    tuple(val(chrom),
          val(meta), path(fc_bam), path(fc_bam_bai),
          path(ref_fa), path(ref_faidx), path(ref_dict))

    output:
    tuple(val(meta),
          path("${fc_bam.baseName}.lofreq.vcf.gz"),
          path("${fc_bam.baseName}.lofreq.vcf.gz.csi"))

    script:
    // Workaround for LoFreq 2.1.5 buffer overflow bug (CSB5/lofreq#158):
    // reads with very large insertions (>100bp) crash lofreq call after
    // indelqual preprocessing. Disable with --lofreq_filter_large_ins false
    // once the bug is fixed upstream.
    def filter_large_ins = params.lofreq_filter_large_ins.toString().toBoolean()
    def call_bam = filter_large_ins ? 'indelqual.filtered.bam' : 'indelqual.bam'
    """
    lofreq indelqual --dindel -f $ref_fa -o indelqual.bam $fc_bam
    samtools index indelqual.bam

    if ${filter_large_ins}; then
        python3 -c "
import re, pysam
bam_in = pysam.AlignmentFile('indelqual.bam', 'rb')
bam_out = pysam.AlignmentFile('indelqual.filtered.bam', 'wb', template=bam_in)
for read in bam_in:
    cigar = read.cigarstring or ''
    max_ins = max((int(x) for x in re.findall(r'(\\d+)I', cigar)), default=0)
    if max_ins <= 100:
        bam_out.write(read)
bam_in.close()
bam_out.close()
"
        samtools index indelqual.filtered.bam
    fi

    lofreq call \
        -f $ref_fa \
        -B \
        --call-indels \
        -m ${params.lofreq_min_mq} \
        -q ${params.lofreq_min_bq} \
        -o raw.vcf \
        $call_bam

    lofreq_add_sample.py raw.vcf ${meta.sample} with_sample.vcf
    bgzip with_sample.vcf
    mv with_sample.vcf.gz ${fc_bam.baseName}.lofreq.vcf.gz
    bcftools index ${fc_bam.baseName}.lofreq.vcf.gz
    """
}

include { filter_vcf as filter_vcf_trgt } from './modules/filter_vcf.nf'
include { filter_vcf as filter_vcf_deepv } from './modules/filter_vcf.nf'
include { filter_vcf as filter_vcf_bcftools } from './modules/filter_vcf.nf'

include {merge_and_count as merge_and_count_trgt} from "./workflows/merge_and_count.nf"

include {merge_and_count as merge_and_count_deepv} from "./workflows/merge_and_count.nf"

include {merge_and_count as merge_and_count_bcftools} from "./workflows/merge_and_count.nf"

include { filter_vcf as filter_vcf_lofreq } from './modules/filter_vcf.nf'

include {merge_and_count as merge_and_count_lofreq} from "./workflows/merge_and_count.nf"

workflow {
    if ( !(params.trgt_karyotype in ['XX', 'XY']) ) {
        error "params.trgt_karyotype must be 'XX' or 'XY' (TRGT preset strings), got: ${params.trgt_karyotype}"
    }

    def run_trgt = params.runTrgt.toString().toBoolean()
    def run_deepv = params.runDeepv.toString().toBoolean()
    def run_bcftools = params.runBcftools.toString().toBoolean()
    def run_lofreq = params.runLofreq.toString().toBoolean()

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

    // FIXME is adding the sample to the qname really necessary?
    // Worried about downstream issues if we iteratively rerun this on
    // clustered cells (and keep appending the new sample names)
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

    if (run_trgt || run_deepv) {
        split_bed(params.repeats_bed, chroms)
    }

    if (run_trgt) {
        // Split each per-chr BED into equal-loci chunks for parallelism
        split_bed_chunks(split_bed.out, params.trgt_loci_per_chunk)

        // Flatten chunks: (chrom, path) -> (chrom, chunk_idx, path) per chunk file
        trgt_bed_chunks = split_bed_chunks.out.flatMap { chrom, chunk_beds ->
            def beds = chunk_beds instanceof List ? chunk_beds : [chunk_beds]
            beds.sort { it.name }.withIndex().collect { bed, idx -> tuple(chrom, idx, bed) }
        }

        trgt(
            flag_correction.out.map{
                meta, bam, bai ->
                tuple(meta.chrom, meta, bam, bai)
            }.combine(
                gatk_ref_dict.out,
                by: 0
            ).combine(trgt_bed_chunks, by: 0)
             .map { chrom, meta, bam, bai, ref_fa, ref_faidx, ref_dict, chunk_idx, chunk_bed ->
                tuple(chrom, chunk_idx, meta, bam, bai, ref_fa, ref_faidx, ref_dict, chunk_bed)
            }
        )

        // Group chunks by (sample, chrom) and concat into per-chr VCF + BAM
        concat_trgt_chunks(
            trgt.out.groupTuple(by: [0, 1])
                 .map { sample, chrom, vcfs, csis, bams, bais, metas ->
                    tuple(sample, chrom, vcfs, csis, bams, bais, metas[0])
                 }
        )

        filter_vcf_trgt("trgt", concat_trgt_chunks.out.map{
            meta, bam, bai, vcf, csi ->
            tuple(meta, vcf, csi)
        })

        merge_and_count_trgt(
            filter_vcf_trgt.out,
            concat_trgt_chunks.out.map{
                meta, bam, bai, vcf, csi ->
                tuple(meta, bam, bai)
            },
            gatk_ref_dict.out,
            "trgt"
        )
    }

    if (run_deepv) {
        deepv(
            flag_correction.out.map{
                meta, bam, bai ->
                tuple(meta.chrom, meta, bam, bai)
            }.combine(
                gatk_ref_dict.out,
                by: 0
            ).combine(
                split_bed.out,
                by: 0
            ).combine(
                par_bed_for_deepv
            )
        )

        filter_vcf_deepv("dv", deepv.out)

        merge_and_count_deepv(
            filter_vcf_deepv.out,
            flag_correction.out,
            gatk_ref_dict.out,
            "deepv"
        )
    }

    if (run_bcftools) {
        bcftools_call(
            flag_correction.out.map{
                meta, bam, bai ->
                tuple(meta.chrom, meta, bam, bai)
            }.combine(
                gatk_ref_dict.out,
                by: 0
            )
        )

        filter_vcf_bcftools("bcftools", bcftools_call.out)

        merge_and_count_bcftools(
            filter_vcf_bcftools.out,
            flag_correction.out,
            gatk_ref_dict.out,
            "bcftools"
        )
    }

    if (run_lofreq) {
        lofreq_call(
            flag_correction.out.map{
                meta, bam, bai ->
                tuple(meta.chrom, meta, bam, bai)
            }.combine(
                gatk_ref_dict.out,
                by: 0
            )
        )

        filter_vcf_lofreq("lofreq", lofreq_call.out)

        merge_and_count_lofreq(
            filter_vcf_lofreq.out,
            flag_correction.out,
            gatk_ref_dict.out,
            "lofreq"
        )
    }
}
