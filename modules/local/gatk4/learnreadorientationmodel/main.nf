process GATK4_LEARNREADORIENTATIONMODEL {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::gatk4=4.6.1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0'
        : 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0' }"

    // Learns the read-orientation artifact priors from the per-chromosome Mutect2 F1R2 counts.
    // The result is only applied by FilterMutectCalls when --duplex_seq is false (see
    // workflows/mutect2_variantcall.nf): fgbio duplex consensus reads are all F1R2, so the model
    // cannot separate artifacts from real variants there. It is still learned (diagnostic output).
    input:
    tuple val(meta), path(f1r2)

    output:
    tuple val(meta), path("*.read-orientation-model.tar.gz"), emit: model
    path "versions.yml",                                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args   ?: ''
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def avail_mem  = task.memory ? (task.memory.toGiga() - 1) : 6
    def input_args = f1r2.collect { "-I ${it}" }.join(' \\\n        ')
    """
    gatk --java-options "-Xmx${avail_mem}g" \\
        LearnReadOrientationModel \\
        ${input_args} \\
        -O ${prefix}.read-orientation-model.tar.gz \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.read-orientation-model.tar.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//' || echo "stub")
    END_VERSIONS
    """
}
