process HC_ORIENTATION_SKEW {
    tag "${meta.id} ${chunk.baseName}"
    label 'process_low'

    conda "bioconda::pysam=0.15.2"
    container 'quay.io/biocontainers/pysam:0.15.2--py36h02877da_7'

    input:
    tuple val(meta), path(chunk), path(bam), path(bai)

    output:
    tuple val(meta), path("*.counts.tsv"), emit: counts
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    hc_orientation_skew.py \\
        --bam ${bam} \\
        --chunk ${chunk} \\
        --out ${chunk.baseName}.counts.tsv \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        pysam: \$(python3 -c "import pysam; print(pysam.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'chrom\\tpos\\tref\\talt\\tgnomad_af\\tn_alt\\tk_artifact\\n' > ${chunk.baseName}.counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        pysam: stub
    END_VERSIONS
    """
}
