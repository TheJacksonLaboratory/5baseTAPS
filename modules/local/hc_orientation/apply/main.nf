process HC_ORIENTATION_APPLY {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::pysam=0.15.2"
    container 'quay.io/biocontainers/pysam:0.15.2--py36h02877da_7'

    input:
    tuple val(meta), path(vcf), path(tbi), path(counts)

    output:
    tuple val(meta), path("*.haplotypecaller.vcf.gz"),     emit: vcf
    tuple val(meta), path("*.haplotypecaller.vcf.gz.tbi"), emit: tbi
    path "versions.yml",                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args   ?: ''
    def prefix   = task.ext.prefix ?: "${meta.id}.haplotypecaller"
    def cnt_args = counts ? "--counts ${counts}" : ''
    """
    hc_orientation_apply.py \\
        --vcf ${vcf} \\
        ${cnt_args} \\
        --out ${prefix}.vcf.gz \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        pysam: \$(python3 -c "import pysam; print(pysam.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.haplotypecaller"
    """
    touch ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        pysam: stub
    END_VERSIONS
    """
}
