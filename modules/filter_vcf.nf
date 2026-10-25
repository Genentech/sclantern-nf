
process filter_vcf {
    label "lowMem"

    //publishDir path: { "${params.outdir}/vcf/${mode}_filtered" },
    //           mode: 'copy', pattern: "*.filtered.gz*"

    input:
    val(mode)
    tuple(val(meta),
          path(in_vcf), path(in_tbi_or_csi))
    // Ensures -resume invalidated when thresholds change
    val(filter_options)

    output:
    tuple(val(meta),
          path("${in_vcf.baseName}.filtered.gz"),
          path("${in_vcf.baseName}.filtered.gz.csi"))

    script:
    def karyotype_arg = (mode != 'trgt') ? "--karyotype ${meta.karyotype}" : ''
    def extra_filter_args = (mode == 'bcftools')
        ? "--min-alt-count ${filter_options.min_alt_count} --min-alt-fraction ${filter_options.min_alt_fraction}"
        : ''
    """
    vcf_filter.py \
        --in_vcf $in_vcf \
        --out_vcf tmp.vcf \
        --mode $mode \
        $karyotype_arg \
        $extra_filter_args

    bcftools view tmp.vcf -Oz -o ${in_vcf.baseName}.filtered.gz
    bcftools index ${in_vcf.baseName}.filtered.gz
    """
}
