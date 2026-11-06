process HC_ORIENTATION_SELECT {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::pysam=0.15.2"
    container 'quay.io/biocontainers/pysam:0.15.2--py36h02877da_7'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path gnomad
    path gnomad_tbi

    output:
    tuple val(meta), path("*.chunk_*.tsv"), emit: chunks
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    hc_orientation_select.py \\
        --vcf ${vcf} \\
        --gnomad ${gnomad} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        pysam: \$(python3 -c "import pysam; print(pysam.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'chrom\\tpos\\tref\\talt\\tgnomad_af\\n' > ${prefix}.chunk_0001.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        pysam: stub
    END_VERSIONS
    """
}
