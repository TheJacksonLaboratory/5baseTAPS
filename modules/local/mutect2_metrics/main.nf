process MUTECT2_METRICS {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.11"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/multiqc:1.35--pyhdfd78af_1'
        : 'biocontainers/multiqc:1.35--pyhdfd78af_1' }"

    // FilterMutectCalls statistics and (optional) CalculateContamination table as MultiQC custom-content tables.
    // Python standard library only (the MultiQC image is used for its Python, like TAPS_VC_METRICS).
    input:
    tuple val(meta), path(filtering_stats), path(contamination)

    output:
    tuple val(meta), path("*_mqc.tsv"), emit: mqc
    path "versions.yml",                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix       = task.ext.prefix ?: "${meta.id}"
    def contam_arg   = contamination ? "--contamination ${contamination}" : ''
    """
    mutect2_metrics.py \\
        ${prefix} \\
        ${filtering_stats} \\
        ${contam_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_mutect2_filtering_mqc.tsv
    ${contamination ? "touch ${prefix}_mutect2_contamination_mqc.tsv" : ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
