include { cluster_pseudobulks } from './cluster_pseudobulks.nf'
include { call_variants } from './call_variants.nf'
include { merge_and_count } from './merge_and_count.nf'

/*
 * One cluster/recall pass: cluster cells on the previous counts, call
 * variants on the pseudobulks, and recount every original sample against
 * this pass's calls.
 */
workflow cluster_iteration {
    take:
    counts_ch
    bam_bai_ch
    ref_ch
    bed_ch
    trgt_bed_chunks
    par_bed_for_deepv

    main:
    cluster_pseudobulks(counts_ch, bam_bai_ch)
    call_variants(cluster_pseudobulks.out.bams, ref_ch, bed_ch,
                  trgt_bed_chunks, par_bed_for_deepv)
    merge_and_count(call_variants.out.vcfs, bam_bai_ch, ref_ch)

    emit:
    counts = merge_and_count.out.counts
}
