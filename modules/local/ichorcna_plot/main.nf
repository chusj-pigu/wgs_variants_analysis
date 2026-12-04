// ichorCNA final genome-wide plot as PNG (for the HTML report).
// Pipeline-local on purpose: the ICHORCNA module (wf-modules) only writes PDF plots, which cannot be
// shown inline in the report, and no pipeline container can convert PDF to PNG. This re-draws the
// selected solution from the ichorCNA R image with ichorCNA's own plotting function
// (bin/ichorcna_genomewide_png.R, on PATH via the pipeline bin/ directory).
process ICHORCNA_PLOT {
    // Same image as modules/local/ichorcna (wf-modules) - do not change it here.
    container 'ghcr.io/chusj-pigu/ichorcna:edb937c986245337116dab9bcb670d273e170cd7'

    tag "$meta.id"
    label 'local'

    input:
    tuple val(meta),
        path(rdata)         // <id>.RData written by runIchorCNA.R

    output:
    tuple val(meta),
        path("*_genomeWide.png"),
        emit: figure
    path "versions.yml",
        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    ichorcna_genomewide_png.R \\
        ${rdata} \\
        ${prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ichorCNA: "0.2.0"
    END_VERSIONS
    """
}
