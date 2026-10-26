process cluster_cells {
    label 'midMem'
    label 'longJob'
    tag "$sample"
    publishDir "${params.outdir}/clustering", mode: 'copy'
    beforeScript params.beforeR

    input:
    tuple val(sample), path(counts)
    val(all_transitions)

    output:
    tuple val(sample), path("${sample}.clusters.tsv")

    script:
    def transitions = all_transitions ? '--filter_all_transitions' : ''
    """
    pseudobulk_clustering.R \
        --in_tsv "$counts" --out_tsv "${sample}.clusters.tsv" \
        --min_cells ${params.cluster_min_cells} \
        --n_clusters ${params.cluster_n_clusters} \
        --n_loci ${params.cluster_n_loci} \
        --reestimate_fmm ${params.cluster_reestimate_fmm} \
        --seed ${params.cluster_seed} $transitions
    """
}

process split_cluster_bams {
    label 'lowMem'
    tag "${meta.sample}:${meta.chrom}"
    publishDir "${params.outdir}/clustering", mode: 'copy', pattern: '*.reads.tsv'

    input:
    tuple val(sample), val(meta), path(bam), path(bai), path(assignments)

    output:
    tuple val(meta), path('clusters/*.bam'), path('clusters/*.bam.bai'), optional: true, emit: bams
    path("${sample}.${meta.chrom}.reads.tsv"), emit: summary

    script:
    """
    split_cluster_bams.py \
        --bam "$bam" --assignments "$assignments" --sample "$sample" \
        --outdir clusters --summary "${sample}.${meta.chrom}.reads.tsv"
    """
}

process merge_cluster_bams {
    label 'lowMem'
    label 'parallel'
    tag "$sample"
    publishDir "${params.outdir}/pseudobulk", mode: 'copy'

    input:
    tuple val(sample), path(bams, stageAs: 'chrom??/*'), path(bais, stageAs: 'chrom??/*')

    output:
    tuple val(sample), path("${sample}.bam"), path("${sample}.bam.bai")

    script:
    """
    samtools merge -c -p -@ $task.cpus -o "${sample}.bam" $bams
    samtools index -@ $task.cpus "${sample}.bam"
    """
}

workflow cluster_pseudobulks {
    take:
    counts_ch
    bam_bai_ch

    main:
    cluster_cells(counts_ch, params.cluster_filter_all_transitions.toString().toBoolean())
    split_cluster_bams(
        bam_bai_ch.map { meta, bam, bai -> tuple(meta.sample, meta, bam, bai) }
            .combine(cluster_cells.out, by: 0)
    )
    cluster_bams = split_cluster_bams.out.bams.flatMap { meta, bams, bais ->
        def files = bams instanceof List ? bams : [bams]
        def indexes = bais instanceof List ? bais : [bais]
        files.sort { it.name }.collect { bam ->
            def cluster = bam.baseName.substring('cluster'.length())
            def index = indexes.find { it.name == "${bam.name}.bai" }
            tuple(meta + [sample: "${meta.sample}.cluster${cluster}",
                          parent_sample: meta.sample, cluster: cluster], bam, index)
        }
    }
    merge_cluster_bams(
        cluster_bams.map { meta, bam, bai -> tuple(meta.sample, bam, bai) }.groupTuple()
    )

    emit:
    bams = cluster_bams
    assignments = cluster_cells.out
    pseudobulks = merge_cluster_bams.out
}
