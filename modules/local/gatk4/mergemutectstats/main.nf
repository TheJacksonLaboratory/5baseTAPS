process GATK4_MERGEMUTECTSTATS {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::gatk4=4.6.1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0'
        : 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0' }"

    // Merges the per-chromosome Mutect2 .stats files; FilterMutectCalls needs the merged file.
    input:
    tuple val(meta), path(stats)

    output:
    tuple val(meta), path("*.mutect2.vcf.gz.stats"), emit: stats
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args   ?: ''
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def avail_mem  = task.memory ? (task.memory.toGiga() - 1) : 3
    def input_args = stats.collect { "--stats ${it}" }.join(' \\\n        ')
    """
    gatk --java-options "-Xmx${avail_mem}g" \\
        MergeMutectStats \\
        ${input_args} \\
        -O ${prefix}.mutect2.vcf.gz.stats \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.mutect2.vcf.gz.stats

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//' || echo "stub")
    END_VERSIONS
    """
}
