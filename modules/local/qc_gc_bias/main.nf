// Library GC bias of a sample (sample-quality warnings of the Mapping_QC report section). Script: bin/qc_gc_bias.sh
process QC_GC_BIAS {
    // TODO : SET FIXED VERSION WHEN PIPELINE IS STABLE
    container 'ghcr.io/chusj-pigu/bedtools:latest'     // same image as modules/local/bedtools

    tag "$meta.id"
    label 'process_low'
    label 'process_single_cpu'
    label 'process_low_memory'
    label 'process_low_time'

    input:
    tuple val(meta),
        path(bam),
        path(bai),
        path(ref_fasta),
        path(ref_fai)
    val(window)                 // window size (bp)

    output:
    tuple val(meta),
        path("*_gc_bias.tsv"),
        emit: gc_bias
    path "versions.yml",
        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    qc_gc_bias.sh ${meta.id} ${bam} ${ref_fasta} ${ref_fai} ${window} ${prefix}_gc_bias.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$( bedtools --version | sed 's/bedtools v//' )
    END_VERSIONS
    """
}
