process merge_vcf {
    label "lowMem"
    publishDir { "${params.outdir}/vcf/${out_prefix}" }, mode: 'copy'

    input:
    // Isolate inputs: callers may produce identical VCF basenames.
    tuple(val(chrom), path(vcf_files, stageAs: 'vcfs??/*'))
    val(out_prefix)

    output:
    tuple(val(chrom),
          path("${out_prefix}.${chrom}.vcf.gz"),
          path("${out_prefix}.${chrom}.vcf.gz.csi"))

    script:
    """
    merge_variant_sites.sh ${out_prefix}.${chrom}.vcf.gz $vcf_files
    """
}

process count_read_alleles {
    label "lowMem"

    input:
    tuple(val(chrom),
          val(meta), path(bam), path(bai),
          path(ref_fa), path(ref_faidx), path(ref_dict),
          path(variants_vcf), path(variants_csi))

    output:
    tuple(val(meta), path("${meta.sample}.allele_read_count.${chrom}.tsv"))

    script:
    """
    allele_read_count.py \
        --bam_file $bam \
        --genome_fasta $ref_fa \
        --variants_vcf $variants_vcf \
        --sample_name ${meta.sample} \
        --out_count_path ${meta.sample}.allele_read_count.${chrom}.tsv
    """
}

process rbind_allele_read_count {
    label "midMem"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple(val(sample), path(tsv_files))
    val(out_prefix)

    output:
    tuple val(sample), path("${out_prefix}.${sample}.allele_read_count.tsv")

    script:
    """
    rbind_df_tsvs.py ${out_prefix}.${sample}.allele_read_count.tsv ${tsv_files}
    """
}

workflow merge_and_count {
    take:
    vcf_csi_ch
    bam_bai_ch
    gatk_ref_dict_ch
    out_prefix

    main:
    grouped_vcf = vcf_csi_ch.map{
        meta, vcf, csi ->
        tuple(meta.chrom, vcf)
    }.groupTuple().map { chrom, vcfs ->
        tuple(chrom, vcfs.sort { it.toString() })
    }

    merge_vcf(grouped_vcf, out_prefix)

    count_read_alleles(
        bam_bai_ch.map{
            meta, bam, bai ->
            tuple(meta.chrom, meta, bam, bai)
        }.combine(
            gatk_ref_dict_ch,
            by: 0
        ).combine(
            merge_vcf.out,
            by: 0
        )
    )

    rbind_allele_read_count(
        count_read_alleles.out.map{
            meta, tsv -> tuple(meta.sample, tsv)
        }.groupTuple(),
        out_prefix
    )

    emit:
    counts = rbind_allele_read_count.out
    vcfs = merge_vcf.out
}
