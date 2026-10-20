process GATK4_MUTECT2 {
    tag "${meta.id}:${interval}"
    label 'process_medium'

    conda "bioconda::gatk4=4.6.1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0'
        : 'oras://ghcr.io/tjongh/dragmap-gatk:4.6.1.0' }"

    // Tumor-only Mutect2 for one chromosome (scattered like GATK4_HAPLOTYPECALLER). No matched normal:
    // germline variants are handled with the population germline resource and the panel of normals.
    // CpG sites are excluded with the rastair mask, as for HaplotypeCaller, to suppress TAPS 5mC->T
    // conversion artifacts.
    input:
    tuple val(meta),  path(bam)
    tuple val(meta2), path(bai)
    tuple val(meta3), path(fasta)
    tuple val(meta4), path(fasta_fai)
    tuple val(meta5), path(dict)
    tuple val(meta6), path(cpg_mask), path(cpg_mask_tbi)
    path  germline_resource
    path  germline_resource_tbi
    path  pon
    path  pon_tbi
    val   interval

    output:
    tuple val(meta), path("*.mutect2.vcf.gz"),          emit: vcf
    tuple val(meta), path("*.mutect2.vcf.gz.tbi"),      emit: tbi
    tuple val(meta), path("*.mutect2.vcf.gz.stats"),    emit: stats
    tuple val(meta), path("*.f1r2.tar.gz"),             emit: f1r2
    path "versions.yml",                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args   ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}.${interval}"
    def avail_mem = task.memory ? (task.memory.toGiga() - 1) : 10
    """
    gatk --java-options "-Xmx${avail_mem}g -XX:+UseParallelGC -XX:ParallelGCThreads=2" \\
        Mutect2 \\
        -R ${fasta} \\
        -I ${bam} \\
        -O ${prefix}.mutect2.vcf.gz \\
        -L ${interval} \\
        --exclude-intervals ${cpg_mask} \\
        --germline-resource ${germline_resource} \\
        --panel-of-normals ${pon} \\
        --f1r2-tar-gz ${prefix}.f1r2.tar.gz \\
        --native-pair-hmm-threads ${Math.min(4, Math.max(1, task.cpus - 2))} \\
        --tmp-dir . \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.${interval}"
    """
    touch ${prefix}.mutect2.vcf.gz ${prefix}.mutect2.vcf.gz.tbi ${prefix}.mutect2.vcf.gz.stats ${prefix}.f1r2.tar.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(gatk --version | grep "Genome Analysis Toolkit" | sed 's/.*v//' || echo "stub")
    END_VERSIONS
    """
}
