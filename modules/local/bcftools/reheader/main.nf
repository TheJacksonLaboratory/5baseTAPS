process BCFTOOLS_REHEADER {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::bcftools=1.17"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bcftools:1.17--h3cc50cf_1'
        : 'biocontainers/bcftools:1.17--h3cc50cf_1' }"

    // rastair 2.1.1 writes ##contig lengths that differ from the reference. Replace them with the
    // lengths in the reference .fai; the records are not changed. The input is staged under input/ so that the
    // output, with the same file name, is a new file: never write to the staged input, it links to the rastair result.

    input:
    tuple val(meta), path(vcf, stageAs: 'input/*')
    tuple val(meta2), path(fai)

    output:
    tuple val(meta), path("*.vcf.gz"), emit: vcf
    path "versions.yml",               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def out = vcf.toString().tokenize('/').last()
    """
    bcftools reheader --fai ${fai} --output ${out} ${vcf}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    def out = vcf.toString().tokenize('/').last()
    """
    touch ${out}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //' || echo "stub")
    END_VERSIONS
    """
}
