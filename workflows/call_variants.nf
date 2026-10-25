process concat_trgt_chunks {
    label "lowMem"

    //publishDir "${params.outdir}/vcf/trgt_raw", mode: 'copy', pattern: "*.vcf.gz*"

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

    //publishDir "${params.outdir}/vcf/dv_raw", mode: 'copy', pattern: "*.vcf.gz*"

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

    //publishDir "${params.outdir}/vcf/bcftools_raw", mode: 'copy', pattern: "*.vcf.gz*"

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

    //publishDir "${params.outdir}/vcf/lofreq_raw", mode: 'copy', pattern: "*.vcf.gz*"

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

include { filter_vcf as filter_vcf_trgt } from '../modules/filter_vcf.nf'
include { filter_vcf as filter_vcf_deepv } from '../modules/filter_vcf.nf'
include { filter_vcf as filter_vcf_bcftools } from '../modules/filter_vcf.nf'

include { filter_vcf as filter_vcf_lofreq } from '../modules/filter_vcf.nf'

workflow call_variants {
    take:
    bam_bai_ch
    ref_ch
    bed_ch
    trgt_bed_chunks
    par_bed_for_deepv

    main:
    def run_trgt = params.runTrgt.toString().toBoolean()
    def run_deepv = params.runDeepv.toString().toBoolean()
    def run_bcftools = params.runBcftools.toString().toBoolean()
    def run_lofreq = params.runLofreq.toString().toBoolean()
    all_filtered_vcfs = Channel.empty()

    if (run_trgt) {
        trgt(
            bam_bai_ch.map{
                meta, bam, bai ->
                tuple(meta.chrom, meta, bam, bai)
            }.combine(
                ref_ch,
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
        }, [:])

        all_filtered_vcfs = all_filtered_vcfs.mix(filter_vcf_trgt.out)
    }

    if (run_deepv) {
        deepv(
            bam_bai_ch.map{
                meta, bam, bai ->
                tuple(meta.chrom, meta, bam, bai)
            }.combine(
                ref_ch,
                by: 0
            ).combine(
                bed_ch,
                by: 0
            ).combine(
                par_bed_for_deepv
            )
        )

        filter_vcf_deepv("dv", deepv.out, [:])

        all_filtered_vcfs = all_filtered_vcfs.mix(filter_vcf_deepv.out)
    }

    if (run_bcftools) {
        bcftools_call(
            bam_bai_ch.map{
                meta, bam, bai ->
                tuple(meta.chrom, meta, bam, bai)
            }.combine(
                ref_ch,
                by: 0
            )
        )

        filter_vcf_bcftools("bcftools", bcftools_call.out,
                           [min_alt_count: params.bcftools_min_alt_count,
                            min_alt_fraction: params.bcftools_min_alt_fraction])

        all_filtered_vcfs = all_filtered_vcfs.mix(filter_vcf_bcftools.out)
    }

    if (run_lofreq) {
        lofreq_call(
            bam_bai_ch.map{
                meta, bam, bai ->
                tuple(meta.chrom, meta, bam, bai)
            }.combine(
                ref_ch,
                by: 0
            )
        )

        filter_vcf_lofreq("lofreq", lofreq_call.out, [:])

        all_filtered_vcfs = all_filtered_vcfs.mix(filter_vcf_lofreq.out)
    }

    emit:
    vcfs = all_filtered_vcfs
}
