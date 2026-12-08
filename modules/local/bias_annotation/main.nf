// Technical-bias annotation of CNV calls (--bias_annotation).
// Same container as the bedtools module (modules/local/bedtools): bedtools, awk, sort, zcat.
// Scripts: bin/bias_mask.sh, bin/bias_tool_bed.sh, bin/bias_score.sh

process BIAS_MASK {
    // TODO : SET FIXED VERSION WHEN PIPELINE IS STABLE
    container 'ghcr.io/chusj-pigu/bedtools:latest'

    tag "${repeats_bed.name}"
    label 'process_low'
    label 'process_single_cpu'
    label 'process_very_low_memory'
    label 'process_very_low_time'

    input:
    tuple val(key),             // key to match the mask back to the samples (repeats BED path)
        path(repeats_bed)

    output:
    tuple val(key),
        path("*.bias_mask.bed"),
        emit: mask
    path "versions.yml",
        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${repeats_bed.simpleName}"
    """
    bias_mask.sh ${repeats_bed} ${prefix}.bias_mask.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$( bedtools --version | sed 's/bedtools v//' )
    END_VERSIONS
    """
}

process BIAS_TOOL_BED {
    // TODO : SET FIXED VERSION WHEN PIPELINE IS STABLE
    container 'ghcr.io/chusj-pigu/bedtools:latest'

    tag "${meta.id}-${tool}"
    label 'process_low'
    label 'process_single_cpu'
    label 'process_very_low_memory'
    label 'process_very_low_time'

    input:
    tuple val(meta),
        val(tool),              // qdnaseq, delly, ichorcna or nasvar
        path(tool_files, stageAs: 'inputs/*'),   // tool outputs, in the order read by bin/bias_tool_bed.sh
        val(arms)               // NASVAR only: "CEN,chrom,start,end;ARM,chrom,p|q|whole,CN;..." ('' otherwise)

    output:
    tuple val(meta),
        val(tool),
        path("*.bias_input.bed"),
        emit: bed

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def files     = (tool_files instanceof List ? tool_files : [tool_files]).join(' ')
    def write_arms = arms ? "echo '${arms}' | tr ';,' '\\n\\t' > arms.tsv" : ''
    """
    ${write_arms}
    bias_tool_bed.sh ${tool} ${prefix}_${tool}.bias_input.bed ${files} ${arms ? 'arms.tsv' : ''}
    """
}

process BIAS_SCORE {
    // TODO : SET FIXED VERSION WHEN PIPELINE IS STABLE
    container 'ghcr.io/chusj-pigu/bedtools:latest'

    tag "${meta.id}-${tool}"
    label 'process_low'
    label 'process_single_cpu'
    label 'process_very_low_memory'
    label 'process_very_low_time'

    input:
    tuple val(meta),
        val(tool),
        path(tool_bed),         // from BIAS_TOOL_BED
        path(overlaps),         // bedtools intersect -a <mask> -b <tool_bed> -wa -wb
        path(mask)              // from BIAS_MASK (tells whether telomere regions exist)
    val(min_size)               // calls shorter than this (bp) are not reported

    output:
    tuple val(meta),
        val(tool),
        path("*.bias.tsv"),
        emit: table

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    bias_score.sh ${meta.id} ${tool} ${tool_bed} ${overlaps} ${min_size} ${prefix}_${tool}.bias.tsv ${mask}
    """
}
