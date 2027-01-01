process GATK4_CALCULATECONTAMINATION {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::gatk4=4.6.1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0'
        : 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0' }"

    // Tumor-only contamination estimate (no matched normal) and segmentation.
    input:
    tuple val(meta), path(pileups)

    output:
    tuple val(meta), path("*.contamination.table"), emit: contamination
    tuple val(meta), path("*.segments.table"),      emit: segments
    path "versions.yml",                             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args   ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.toGiga() - 1) : 3
    """
    gatk --java-options "-Xmx${avail_mem}g" \\
        CalculateContamination \\
        -I ${pileups} \\
        -O ${prefix}.contamination.table \\
        --tumor-segmentation ${prefix}.segments.table \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.contamination.table ${prefix}.segments.table

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//' || echo "stub")
    END_VERSIONS
    """
}
