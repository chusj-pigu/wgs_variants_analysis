// Genome-wide Delly copy-number plot (all chromosomes in one image).
// Pipeline-local on purpose: reuses the unchanged wf-modules figeno container and runs
// bin/figeno_pan_genome.sh (on PATH via the pipeline bin/ directory) instead of the
// per-chromosome pan_chr.sh baked into the image.
process FIGENO_PAN_GENOME {
    // Same image as modules/local/figeno (wf-modules) - do not change it here.
    container 'ghcr.io/chusj-pigu/figeno:e42833528621000fed543c5a6d999262ab751bcf'

    tag "$meta.id"
    label 'local'

    input:
    tuple val(meta),
        path(delly_cov),
        path(delly_bed)

    output:
    tuple val(meta),
        path("*.png"),
        emit: figure
    path "versions.yml",
        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    figeno_pan_genome.sh \\
        ${prefix} \\
        ${delly_cov} \\
        ${delly_bed}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        figeno: \$(awk '{print \$NF}' /opt/version.txt)
    END_VERSIONS
    """
}
