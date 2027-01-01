/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { softwareVersionsToYAML              } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { EXTRACT_MAJOR_CHROMS                } from '../modules/local/extract_major_chroms/main'
include { GATK4_MUTECT2                       } from '../modules/local/gatk4/mutect2/main'
include { GATK4_MERGEVCFS as MUTECT2_MERGEVCFS } from '../modules/local/gatk4/mergevcfs/main'
include { GATK4_MERGEMUTECTSTATS              } from '../modules/local/gatk4/mergemutectstats/main'
include { GATK4_LEARNREADORIENTATIONMODEL     } from '../modules/local/gatk4/learnreadorientationmodel/main'
include { GATK4_GETPILEUPSUMMARIES            } from '../modules/local/gatk4/getpileupsummaries/main'
include { GATK4_CALCULATECONTAMINATION        } from '../modules/local/gatk4/calculatecontamination/main'
include { GATK4_FILTERMUTECTCALLS             } from '../modules/local/gatk4/filtermutectcalls/main'
include { BCFTOOLS_SPLITPASS as MUTECT2_SPLITPASS } from '../modules/local/bcftools/splitpass/main'
include { BCFTOOLS_STATS as MUTECT2_BCFTOOLS_STATS } from '../modules/local/bcftools/stats/main'
include { TAPS_VC_METRICS as MUTECT2_VC_METRICS } from '../modules/local/taps_vc_metrics/main'
include { MUTECT2_METRICS                     } from '../modules/local/mutect2_metrics/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MUTECT2 VARIANT CALLING WORKFLOW (--somatic, GRCh38 only)
    Replaces the GATK HaplotypeCaller workflow (workflows/gatk_variantcall.nf). Tumor-only: there
    is no matched normal; germline variants are handled with the population germline resource
    and the panel of normals. Takes the same inputs and emits the same channels as GATK_VARIANTCALL.

      1. ExtractMajorChroms         : per-sample scatter list (chr1..22, X, Y)
      2. Mutect2                    : scattered per chromosome, CpG mask excluded, F1R2 counts
      3. MergeVcfs / MergeMutectStats / LearnReadOrientationModel : gather the scatter
      4. GetPileupSummaries + CalculateContamination : contamination estimate (if --contam_ref)
      5. FilterMutectCalls          : FLAGS calls (FILTER set), nothing is removed; published as <sample>.mutect2.vcf.gz
                                      (all records with their FILTER values, like <sample>.haplotypecaller.vcf.gz)
      6. SplitPass                  : <sample>.mutect2.PASS.vcf.gz and .PASS-SNP / .PASS-INDEL .vcf.gz = records whose FILTER is exactly PASS
      7. bcftools stats             : on the PASS VCF (MultiQC sample <sample>), plus the somatic Variant Calling Summary,
                                      Mutect2 Filtering (FilterMutectCalls statistics) and Mutect2 Contamination sections
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// Gather the scattered per-chromosome outputs of one sample: [ id, groupKey(meta), [files] ]
def gather(ch) {
    return ch
        .map { meta, f -> [ groupKey(meta, meta.num_chroms), f ] }
        .groupTuple(by: 0)
        .map { meta, files -> [ meta.id, meta, files ] }
}

// Key a [ meta, file ] channel by the sample id: [ id, file ]
def byId(ch) {
    return ch.map { meta, f -> [ meta.id, f ] }
}

workflow MUTECT2_VARIANTCALL {
    take:
    ch_bam          // channel: [ val(meta), path(bam) ]
    ch_bai          // channel: [ val(meta), path(bai) ]
    ch_fasta        // channel: [ val(meta), path(fasta) ]   (value channel)
    ch_fasta_fai    // channel: [ val(meta), path(fai) ]     (value channel)
    ch_dict         // channel: [ val(meta), path(dict) ]    (value channel)
    ch_cpg_mask     // channel: [ val(meta), path(bed.gz), path(bed.gz.tbi) ]
    ch_meth_summary // channel: [ val(meta), path(methylation_summary.tsv) ]
    germline_resource_path // val: gnomAD AF-only VCF (bgzipped, tabix-indexed)
    pon_path        // val: panel-of-normals VCF (bgzipped, tabix-indexed)
    contam_ref_path // val: common-SNP VCF for the contamination estimate, or null to skip it

    main:
    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    // Resources (checked at start-up; GRCh38 only, defined in the genome config)
    germline_resource     = file(germline_resource_path,           checkIfExists: true)
    germline_resource_tbi = file("${germline_resource_path}.tbi",  checkIfExists: true)
    pon                   = file(pon_path,                         checkIfExists: true)
    pon_tbi               = file("${pon_path}.tbi",                checkIfExists: true)

    //
    // MODULE: ExtractMajorChroms — per-sample chromosome scatter list
    //
    EXTRACT_MAJOR_CHROMS(ch_meth_summary)
    ch_versions = ch_versions.mix(EXTRACT_MAJOR_CHROMS.out.versions)

    ch_sample_chroms = EXTRACT_MAJOR_CHROMS.out.chroms
        .map { meta, file ->
            def chroms = file.readLines().collect { it.trim() }.findAll { it }
            [ meta, chroms ]
        }

    ch_m2_sample = ch_bam
        .join(ch_bai,           by: 0)
        .join(ch_cpg_mask,      by: 0)
        .join(ch_sample_chroms, by: 0)

    ch_m2_in = ch_m2_sample
        .flatMap { meta, bam, bai, cpg, tbi, chroms ->
            def meta_n = meta + [ num_chroms: chroms.size() ]
            chroms.collect { chrom -> [ meta_n, bam, bai, cpg, tbi, chrom ] }
        }

    //
    // MODULE: Mutect2 — scattered per chromosome, tumor-only
    //
    GATK4_MUTECT2(
        ch_m2_in.map { meta, bam, bai, cpg, tbi, chrom -> [meta, bam]      },
        ch_m2_in.map { meta, bam, bai, cpg, tbi, chrom -> [meta, bai]      },
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
        ch_m2_in.map { meta, bam, bai, cpg, tbi, chrom -> [meta, cpg, tbi] },
        germline_resource,
        germline_resource_tbi,
        pon,
        pon_tbi,
        ch_m2_in.map { meta, bam, bai, cpg, tbi, chrom -> chrom            },
    )
    ch_versions = ch_versions.mix(GATK4_MUTECT2.out.versions)

    // Gather the scatter: one tuple per sample. Joins below use the sample id, not the meta map
    // (the gathered meta is a groupKey).
    MUTECT2_MERGEVCFS(gather(GATK4_MUTECT2.out.vcf).map { id, meta, files -> [ meta, files ] }, ch_dict)
    ch_versions = ch_versions.mix(MUTECT2_MERGEVCFS.out.versions)

    GATK4_MERGEMUTECTSTATS(gather(GATK4_MUTECT2.out.stats).map { id, meta, files -> [ meta, files ] })
    ch_versions = ch_versions.mix(GATK4_MERGEMUTECTSTATS.out.versions)

    GATK4_LEARNREADORIENTATIONMODEL(gather(GATK4_MUTECT2.out.f1r2).map { id, meta, files -> [ meta, files ] })
    ch_versions = ch_versions.mix(GATK4_LEARNREADORIENTATIONMODEL.out.versions)

    //
    // Contamination estimate (only with a contamination resource)
    //
    if (contam_ref_path) {
        contam_ref     = file(contam_ref_path,          checkIfExists: true)
        contam_ref_tbi = file("${contam_ref_path}.tbi", checkIfExists: true)
        GATK4_GETPILEUPSUMMARIES(ch_bam, ch_bai, ch_fasta, ch_fasta_fai, ch_dict, contam_ref, contam_ref_tbi)
        GATK4_CALCULATECONTAMINATION(GATK4_GETPILEUPSUMMARIES.out.table)
        ch_versions = ch_versions.mix(GATK4_GETPILEUPSUMMARIES.out.versions, GATK4_CALCULATECONTAMINATION.out.versions)
        ch_contam   = byId(GATK4_CALCULATECONTAMINATION.out.contamination)
        ch_segments = byId(GATK4_CALCULATECONTAMINATION.out.segments)
    } else {
        ch_contam   = byId(ch_bam).map { id, f -> [ id, [] ] }
        ch_segments = ch_contam
    }

    // Read-orientation priors learned from the F1R2 counts are applied for every library type.
    ch_ob = byId(GATK4_LEARNREADORIENTATIONMODEL.out.model)

    //
    // MODULE: FilterMutectCalls — flags calls, keeps every record
    //
    ch_filter_in = byId(MUTECT2_MERGEVCFS.out.vcf)
        .join(byId(MUTECT2_MERGEVCFS.out.tbi))
        .join(byId(GATK4_MERGEMUTECTSTATS.out.stats))
        .join(ch_ob)
        .join(ch_contam)
        .join(ch_segments)
        .join(ch_bam.map { meta, bam -> [ meta.id, meta ] })
        .map { id, vcf, tbi, stats, ob, contam, seg, meta -> [ meta, vcf, tbi, stats, ob, contam, seg ] }

    GATK4_FILTERMUTECTCALLS(ch_filter_in, ch_fasta, ch_fasta_fai, ch_dict)
    ch_versions = ch_versions.mix(GATK4_FILTERMUTECTCALLS.out.versions)

    //
    // MODULE: PASS-only VCFs. The filtered VCF (all records, FILTER set) is published as <sample>.mutect2.vcf.gz;
    //   the PASS, PASS-SNP and PASS-INDEL files hold the records whose FILTER is exactly PASS (same structure as HaplotypeCaller).
    //
    ch_filtered = GATK4_FILTERMUTECTCALLS.out.vcf
        .join(GATK4_FILTERMUTECTCALLS.out.tbi, by: 0)
    MUTECT2_SPLITPASS(ch_filtered)
    ch_versions = ch_versions.mix(MUTECT2_SPLITPASS.out.versions)

    //
    // MODULE: bcftools stats on the PASS VCF
    //
    MUTECT2_BCFTOOLS_STATS(
        MUTECT2_SPLITPASS.out.pass_vcf.join(MUTECT2_SPLITPASS.out.pass_tbi, by: 0)
    )
    ch_versions      = ch_versions.mix(MUTECT2_BCFTOOLS_STATS.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(MUTECT2_BCFTOOLS_STATS.out.stats.map { it[1] }.collect())

    //
    // MODULE: somatic variant summary for MultiQC (own section, next to the germline one with --run_gatk both)
    //
    MUTECT2_VC_METRICS(MUTECT2_BCFTOOLS_STATS.out.stats)
    ch_versions      = ch_versions.mix(MUTECT2_VC_METRICS.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(MUTECT2_VC_METRICS.out.mqc.map { it[1] }.flatten())

    //
    // MODULE: FilterMutectCalls statistics and contamination estimate for MultiQC (own sections)
    //
    MUTECT2_METRICS(
        byId(GATK4_FILTERMUTECTCALLS.out.filtering_stats)
            .join(ch_contam)
            .join(ch_bam.map { meta, bam -> [ meta.id, meta ] })
            .map { id, stats, contam, meta -> [ meta, stats, contam ] }
    )
    ch_versions      = ch_versions.mix(MUTECT2_METRICS.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(MUTECT2_METRICS.out.mqc.map { it[1] }.flatten())

    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'mutect2_variantcall_software_mqc_versions.yml',
            sort: true,
            newLine: true,
        )
        .set { ch_collated_versions }

    emit:
    snp_vcf        = MUTECT2_SPLITPASS.out.snp_vcf      // [ val(meta), path(*.mutect2.PASS-SNP.vcf.gz)           ]
    snp_tbi        = MUTECT2_SPLITPASS.out.snp_tbi
    indel_vcf      = MUTECT2_SPLITPASS.out.indel_vcf    // [ val(meta), path(*.mutect2.PASS-INDEL.vcf.gz)         ]
    indel_tbi      = MUTECT2_SPLITPASS.out.indel_tbi
    vcf_all        = GATK4_FILTERMUTECTCALLS.out.vcf    // [ val(meta), path(*.mutect2.filtered.vcf.gz), published as *.mutect2.vcf.gz ]
    tbi_all        = GATK4_FILTERMUTECTCALLS.out.tbi
    vcf_raw        = MUTECT2_MERGEVCFS.out.vcf          // [ val(meta), path(raw merged VCF, not published) ]
    tbi_raw        = MUTECT2_MERGEVCFS.out.tbi
    vc_metrics_csv = MUTECT2_VC_METRICS.out.mqc          // [ val(meta), path(*_mutect2_variant_calling_mqc.tsv) ]
    mqc_files      = ch_multiqc_files.mix(ch_collated_versions)   // channel: path(*_mqc.tsv) + this workflow's software versions file
    versions       = ch_versions
}
