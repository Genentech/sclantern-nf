
process filter_vcf {
    label "lowMem"

    publishDir path: { "${params.outdir}/vcf/${task.process.endsWith('_trgt') ? 'trgt' : 'dv'}_filtered" },
               mode: 'copy', pattern: "*.filtered.gz*"

    input:
    val(mode)
    tuple(val(meta),
          path(in_vcf), path(in_tbi_or_csi))

    output:
    tuple(val(meta),
          path("${in_vcf.baseName}.filtered.gz"),
          path("${in_vcf.baseName}.filtered.gz.csi"))

    script:
    def dv_karyotype_arg = (mode == 'dv') ? "--karyotype ${meta.karyotype}" : ''
    """
    vcf_filter.py \
        --in_vcf $in_vcf \
        --out_vcf tmp.vcf \
        --mode $mode \
        $dv_karyotype_arg

    bcftools view tmp.vcf -Oz -o ${in_vcf.baseName}.filtered.gz
    bcftools index ${in_vcf.baseName}.filtered.gz
    """
}
