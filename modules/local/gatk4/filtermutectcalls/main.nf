process GATK4_FILTERMUTECTCALLS {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::gatk4=4.6.1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0'
        : 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0' }"

    // FLAGS calls, it does not remove them: every record stays in the output with its FILTER set
    // (PASS or the filter names), like the DRAGENHardQUAL flag of the HaplotypeCaller path.
    // ob_model, contamination and segments are optional: pass [] to leave that filter out
    // (ob_model: duplex consensus reads; contamination and segments: no contamination resource).
    input:
    tuple val(meta), path(vcf), path(tbi), path(stats), path(ob_model), path(contamination), path(segments)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fasta_fai)
    tuple val(meta4), path(dict)

    output:
    tuple val(meta), path("*.mutect2.filtered.vcf.gz"),         emit: vcf
    tuple val(meta), path("*.mutect2.filtered.vcf.gz.tbi"),     emit: tbi
    tuple val(meta), path("*.filteringStats.tsv"),              emit: filtering_stats
    path "versions.yml",                                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args   ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.toGiga() - 1) : 3
    def ob_arg      = ob_model      ? "--orientation-bias-artifact-priors ${ob_model}" : ''
    def contam_arg  = contamination ? "--contamination-table ${contamination}"          : ''
    def segment_arg = segments      ? "--tumor-segmentation ${segments}"                : ''
    """
    gatk --java-options "-Xmx${avail_mem}g" \\
        FilterMutectCalls \\
        -R ${fasta} \\
        -V ${vcf} \\
        --stats ${stats} \\
        ${ob_arg} \\
        ${contam_arg} \\
        ${segment_arg} \\
        -O ${prefix}.mutect2.filtered.vcf.gz \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.mutect2.filtered.vcf.gz ${prefix}.mutect2.filtered.vcf.gz.tbi ${prefix}.mutect2.filtered.vcf.gz.filteringStats.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//' || echo "stub")
    END_VERSIONS
    """
}
