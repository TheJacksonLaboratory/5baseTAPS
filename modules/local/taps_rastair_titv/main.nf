process TAPS_RASTAIR_TITV {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.11"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/multiqc:1.35--pyhdfd78af_1'
        : 'biocontainers/multiqc:1.35--pyhdfd78af_1' }"

    // Ti/Tv of the rastair SNP calls (whole genome, outside CpG, and by cytosine context) as a MultiQC
    // table. Needs only the rastair VCF and the reference, so it does not depend on --run_gatk or --somatic.
    // Python standard library only (the MultiQC image is used for its Python, like TAPS_VC_METRICS).
    input:
    tuple val(meta), path(rastair_vcf)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fasta_fai)

    output:
    tuple val(meta), path("*_mqc.tsv"), emit: mqc
    path "versions.yml",                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    rastair_titv.py \\
        ${prefix} \\
        ${rastair_vcf} \\
        ${fasta} \\
        ${fasta_fai}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_rastair_titv_mqc.tsv ${prefix}_rastair_titv_gs_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
