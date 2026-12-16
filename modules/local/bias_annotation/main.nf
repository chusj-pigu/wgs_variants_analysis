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
        path(fai),              // reference .fai: chromosome lengths (distance of each call to the nearest end)
        val(qc_warnings)        // Mapping_QC warnings of the sample: "short reads,GC bias", or "none"
    val(min_size)               // calls shorter than this (bp) are not reported
    val(near_end)               // calls closer than this (bp) to a chromosome end are marked near end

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
    bias_score.sh ${meta.id} ${tool} ${tool_bed} ${overlaps} ${min_size} ${prefix}_${tool}.bias.tsv ${fai} ${near_end} '${qc_warnings}'
    """
}

process BIAS_SV_BED {
    // TODO : SET FIXED VERSION WHEN PIPELINE IS STABLE
    container 'ghcr.io/chusj-pigu/bedtools:latest'

    tag "${meta.id}"
    label 'process_low'
    label 'process_single_cpu'
    label 'process_very_low_memory'
    label 'process_very_low_time'

    input:
    tuple val(meta),
        path(vcf),              // Sniffles SVs
        val(segments),          // "low bias risk" segments: "chrom,start,end,region,tool|call,value;..." (start/end padded)
        val(min_support)        // smallest Sniffles SUPPORT (reads) kept: samplesheet sv_min_support, else half the mean coverage
    val(min_size)               // smallest DEL / DUP / INV / INS kept (bp); BND are always kept

    output:
    tuple val(meta),
        path("*_low_bias_risk_segments.bed"),
        path("*_sv.bed"),
        emit: beds

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '${segments}' | tr ';,' '\\n\\t' | sort -k1,1 -k2,2n > ${prefix}_low_bias_risk_segments.bed
    bias_sv_bed.sh ${vcf} ${min_size} ${min_support} ${prefix}_sv.bed
    """
}
