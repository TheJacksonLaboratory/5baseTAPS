process BCFTOOLS_SPLITPASS {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::bcftools=1.17"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bcftools:1.17--h3cc50cf_1'
        : 'biocontainers/bcftools:1.17--h3cc50cf_1' }"

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("*.PASS.vcf.gz"),          emit: pass_vcf
    tuple val(meta), path("*.PASS.vcf.gz.tbi"),      emit: pass_tbi
    tuple val(meta), path("*.PASS-SNP.vcf.gz"),      emit: snp_vcf
    tuple val(meta), path("*.PASS-SNP.vcf.gz.tbi"),  emit: snp_tbi
    tuple val(meta), path("*.PASS-INDEL.vcf.gz"),    emit: indel_vcf
    tuple val(meta), path("*.PASS-INDEL.vcf.gz.tbi"),emit: indel_tbi
    path "versions.yml",                             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.haplotypecaller"
    """
    # records whose FILTER is exactly PASS (records with any other FILTER value, e.g. DRAGENHardQUAL or orientation, stay only in the all-records VCF)
    bcftools view -f PASS ${vcf} -O z -o ${prefix}.PASS.vcf.gz
    bcftools index --tbi ${prefix}.PASS.vcf.gz

    bcftools view --type snps   ${prefix}.PASS.vcf.gz -O z -o ${prefix}.PASS-SNP.vcf.gz
    bcftools index --tbi ${prefix}.PASS-SNP.vcf.gz

    bcftools view --type indels ${prefix}.PASS.vcf.gz -O z -o ${prefix}.PASS-INDEL.vcf.gz
    bcftools index --tbi ${prefix}.PASS-INDEL.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.haplotypecaller"
    """
    for t in PASS PASS-SNP PASS-INDEL; do touch ${prefix}.\$t.vcf.gz ${prefix}.\$t.vcf.gz.tbi; done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //' || echo "stub")
    END_VERSIONS
    """
}
