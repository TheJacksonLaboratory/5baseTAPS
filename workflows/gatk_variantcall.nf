/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { softwareVersionsToYAML        } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { EXTRACT_MAJOR_CHROMS          } from '../modules/local/extract_major_chroms/main'
include { GATK4_COMPOSESTRTABLEFILE     } from '../modules/local/gatk4/composestrtablefile/main'
include { GATK4_CALIBRATEDRAGSTRMODEL   } from '../modules/local/gatk4/calibratedragstrmodel/main'
include { GATK4_HAPLOTYPECALLER as HaplotypeCaller } from '../modules/local/gatk4/haplotypecaller/main'
include { GATK4_MERGEVCFS               } from '../modules/local/gatk4/mergevcfs/main'
include { GATK4_VARIANTFILTRATION       } from '../modules/local/gatk4/variantfiltration/main'
include { HC_ORIENTATION_SELECT         } from '../modules/local/hc_orientation/select/main'
include { HC_ORIENTATION_SKEW           } from '../modules/local/hc_orientation/skew/main'
include { HC_ORIENTATION_APPLY          } from '../modules/local/hc_orientation/apply/main'
include { BCFTOOLS_SPLITPASS            } from '../modules/local/bcftools/splitpass/main'
include { BCFTOOLS_STATS                } from '../modules/local/bcftools/stats/main'
include { TAPS_VC_METRICS               } from '../modules/local/taps_vc_metrics/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    GATK VARIANT CALLING WORKFLOW
    Receives the final consensus-filtered BAM, the rastair CpG mask, and the rastair
    methylation summary (used to derive the per-sample major-chromosome scatter list),
    then runs:
      1. ComposeSTRTableFile   : build genome STR table (once, genome-level)
      2. CalibrateDragstrModel : fit DRAGstr model per sample
      3. ExtractMajorChroms    : derive scatter list (chr1..22, X, Y) per sample
      4. HaplotypeCaller       : dragen-mode variant calling, scattered per chromosome
      5. MergeVcfs             : gather per-chrom VCFs into one per-sample VCF
      6. VariantFiltration     : DRAGENHardQUAL hard filter
      7. HC_ORIENTATION_*      : read-orientation flag (FILTER 'orientation') on PASS C>T/G>A SNPs (consensus BAM, gnomAD),
                                 selected candidates split into chunks and counted in parallel; set hc_orientation false to skip
      8. SplitPass             : <sample>.haplotypecaller.PASS(-SNP/-INDEL).vcf.gz = records whose FILTER is exactly PASS
                                 (<sample>.haplotypecaller.vcf.gz keeps all records with their FILTER values)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow GATK_VARIANTCALL {

    take:
    ch_bam          // channel: [ val(meta), path(bam) ]
    ch_bai          // channel: [ val(meta), path(bai) ]
    ch_fasta        // channel: [ val(meta), path(fasta) ]   (value channel)
    ch_fasta_fai    // channel: [ val(meta), path(fai) ]     (value channel)
    ch_dict         // channel: [ val(meta), path(dict) ]    (value channel)
    ch_cpg_mask     // channel: [ val(meta), path(bed.gz), path(bed.gz.tbi) ]
    ch_meth_summary // channel: [ val(meta), path(methylation_summary.tsv) ]
    hc_orientation  // val: boolean, run the read-orientation flag
    gnomad_af_path  // val: gnomAD AF-only VCF (bgzipped, tabix-indexed); only used when hc_orientation is true

    main:

    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    //
    // MODULE: ComposeSTRTableFile — genome-level STR table, runs once
    //
    GATK4_COMPOSESTRTABLEFILE(ch_fasta, ch_fasta_fai, ch_dict)
    ch_versions = ch_versions.mix(GATK4_COMPOSESTRTABLEFILE.out.versions)

    ch_str_table = GATK4_COMPOSESTRTABLEFILE.out.str_table

    //
    // MODULE: CalibrateDragstrModel — fit DRAGstr model per sample
    //
    GATK4_CALIBRATEDRAGSTRMODEL(
        ch_bam,
        ch_bai,
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
        ch_str_table,
    )
    ch_versions = ch_versions.mix(GATK4_CALIBRATEDRAGSTRMODEL.out.versions)

    ch_dragstr_model = GATK4_CALIBRATEDRAGSTRMODEL.out.dragstr_model

    //
    // MODULE: ExtractMajorChroms — derive per-sample chromosome scatter list
    //   from rastair methylation_summary.tsv (col 2 filtered to chr1..22, X, Y).
    //
    EXTRACT_MAJOR_CHROMS(ch_meth_summary)
    ch_versions = ch_versions.mix(EXTRACT_MAJOR_CHROMS.out.versions)

    // Per-sample chromosome list (parsed once from the file).
    ch_sample_chroms = EXTRACT_MAJOR_CHROMS.out.chroms
        .map { meta, file ->
            def chroms = file.readLines().collect { it.trim() }.findAll { it }
            [ meta, chroms ]
        }
    // ch_sample_chroms: [ meta, [chr1, chr2, ...] ]   — one tuple per sample

    //
    // Build the per-(sample × chrom) HC input bundle.
    //
    ch_hc_sample = ch_bam
        .join(ch_bai,           by: 0)
        .join(ch_dragstr_model, by: 0)
        .join(ch_cpg_mask,      by: 0)
        .join(ch_sample_chroms, by: 0)
    // ch_hc_sample: [ meta, bam, bai, dragstr_model, cpg, cpg_tbi, [chroms] ]

    ch_hc_in = ch_hc_sample
        .flatMap { meta, bam, bai, dm, cpg, tbi, chroms ->
            def meta_n = meta + [ num_chroms: chroms.size() ]
            chroms.collect { chrom -> [ meta_n, bam, bai, dm, cpg, tbi, chrom ] }
        }
    // ch_hc_in: [ meta+num_chroms, bam, bai, dragstr_model, cpg, cpg_tbi, chrom ]

    //
    // MODULE: HaplotypeCaller — scattered per chromosome, dragen-mode
    //
    HaplotypeCaller(
        ch_hc_in.map { meta, bam, bai, dm, cpg, tbi, chrom -> [meta, bam]       },
        ch_hc_in.map { meta, bam, bai, dm, cpg, tbi, chrom -> [meta, bai]       },
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
        ch_hc_in.map { meta, bam, bai, dm, cpg, tbi, chrom -> [meta, cpg, tbi]  },
        ch_hc_in.map { meta, bam, bai, dm, cpg, tbi, chrom -> [meta, dm]        },
        ch_hc_in.map { meta, bam, bai, dm, cpg, tbi, chrom -> chrom             },
    )
    ch_versions = ch_versions.mix(HaplotypeCaller.out.versions)

    //
    // MODULE: MergeVcfs — gather per-chrom VCFs into one per-sample VCF.
    //
    ch_vcfs_to_merge = HaplotypeCaller.out.vcf
        .map { meta, vcf -> [ groupKey(meta, meta.num_chroms), vcf ] }
        .groupTuple(by: 0)
    // ch_vcfs_to_merge: [ meta, [vcf1, vcf2, ..., vcfN] ]   — one tuple per sample

    GATK4_MERGEVCFS(
        ch_vcfs_to_merge,
        ch_dict,
    )
    ch_versions = ch_versions.mix(GATK4_MERGEVCFS.out.versions)

    //
    // MODULE: VariantFiltration — DRAGEN-mode hard filter on merged VCF.
    //   QUAL < 10.4139 ("DRAGENHardQUAL") replaces VQSR and CNNScoreVariants
    //   for single-sample DRAGEN-mode calls.
    //
    GATK4_VARIANTFILTRATION(
        GATK4_MERGEVCFS.out.vcf,
        GATK4_MERGEVCFS.out.tbi,
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
    )
    ch_versions = ch_versions.mix(GATK4_VARIANTFILTRATION.out.versions)

    ch_filtered = GATK4_VARIANTFILTRATION.out.vcf
        .join(GATK4_VARIANTFILTRATION.out.tbi, by: 0)
    // ch_filtered: [ meta, vcf, tbi ] — all records, FILTER PASS or DRAGENHardQUAL

    //
    // MODULES: read-orientation flag. Candidates (PASS, single-ALT C>T/G>A, gnomAD AF absent or below the cutoff) are
    //   selected and split into chunks; each chunk counts the alt reads and the damage-orientation alt reads in the
    //   consensus BAM; the counts are applied to the VCF (FILTER 'orientation', INFO ORI_*). Records are flagged, not removed.
    //   With hc_orientation false the VCF is passed through (no candidates, no BAM pass).
    //
    if (hc_orientation) {
        ch_gnomad     = file(gnomad_af_path,           checkIfExists: true)
        ch_gnomad_tbi = file("${gnomad_af_path}.tbi",  checkIfExists: true)

        HC_ORIENTATION_SELECT(ch_filtered, ch_gnomad, ch_gnomad_tbi)
        ch_versions = ch_versions.mix(HC_ORIENTATION_SELECT.out.versions)

        // one task per chunk; the number of chunks travels in the meta so the counts can be gathered with groupKey
        ch_chunks = HC_ORIENTATION_SELECT.out.chunks
            .flatMap { meta, chunks ->
                def cl = chunks instanceof List ? chunks : [ chunks ]
                cl.collect { c -> [ meta.id, meta + [ n_chunks: cl.size() ], c ] }
            }
        ch_bam_bai = ch_bam.join(ch_bai, by: 0)
            .map { meta, bam, bai -> [ meta.id, bam, bai ] }

        HC_ORIENTATION_SKEW(
            ch_chunks
                .combine(ch_bam_bai, by: 0)
                .map { id, meta, chunk, bam, bai -> [ meta, chunk, bam, bai ] }
        )
        ch_versions = ch_versions.mix(HC_ORIENTATION_SKEW.out.versions.first())

        ch_counts = HC_ORIENTATION_SKEW.out.counts
            .map { meta, f -> [ groupKey(meta, meta.n_chunks), f ] }
            .groupTuple(by: 0)
            .map { meta, files -> [ meta.id, files ] }
    }
    else {
        ch_counts = ch_filtered.map { meta, vcf, tbi -> [ meta.id, [] ] }
    }

    HC_ORIENTATION_APPLY(
        ch_filtered
            .map { meta, vcf, tbi -> [ meta.id, meta, vcf, tbi ] }
            .join(ch_counts, by: 0)
            .map { id, meta, vcf, tbi, counts -> [ meta, vcf, tbi, counts ] }
    )
    ch_versions = ch_versions.mix(HC_ORIENTATION_APPLY.out.versions)

    //
    // MODULE: PASS-only VCFs. <sample>.haplotypecaller.vcf.gz (all records, with FILTER) is the output of the step above;
    //   the PASS, PASS-SNP and PASS-INDEL files hold the records whose FILTER is exactly PASS.
    //
    BCFTOOLS_SPLITPASS(
        HC_ORIENTATION_APPLY.out.vcf.join(HC_ORIENTATION_APPLY.out.tbi, by: 0)
    )
    ch_versions = ch_versions.mix(BCFTOOLS_SPLITPASS.out.versions)

    //
    // MODULE: bcftools stats on the PASS-only VCF (SNP and INDEL counts, multiallelic sites)
    //
    ch_vcf_for_stats = BCFTOOLS_SPLITPASS.out.pass_vcf
        .join(BCFTOOLS_SPLITPASS.out.pass_tbi, by: 0)

    BCFTOOLS_STATS(ch_vcf_for_stats)
    ch_versions = ch_versions.mix(BCFTOOLS_STATS.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(BCFTOOLS_STATS.out.stats.map { it[1] }.collect())

    //
    // MODULE: TAPS_VC_METRICS — variant summary for MultiQC
    //
    TAPS_VC_METRICS(BCFTOOLS_STATS.out.stats)
    ch_versions      = ch_versions.mix(TAPS_VC_METRICS.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(TAPS_VC_METRICS.out.mqc.map { it[1] }.flatten())

    //
    // Collate software versions
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'gatk_variantcall_software_mqc_versions.yml',
            sort: true,
            newLine: true,
        )
        .set { ch_collated_versions }

    emit:
    snp_vcf        = BCFTOOLS_SPLITPASS.out.snp_vcf     // channel: [ val(meta), path(*.PASS-SNP.vcf.gz)           ]
    snp_tbi        = BCFTOOLS_SPLITPASS.out.snp_tbi     // channel: [ val(meta), path(*.PASS-SNP.vcf.gz.tbi)       ]
    indel_vcf      = BCFTOOLS_SPLITPASS.out.indel_vcf   // channel: [ val(meta), path(*.PASS-INDEL.vcf.gz)         ]
    indel_tbi      = BCFTOOLS_SPLITPASS.out.indel_tbi   // channel: [ val(meta), path(*.PASS-INDEL.vcf.gz.tbi)     ]
    vcf_all        = HC_ORIENTATION_APPLY.out.vcf       // channel: [ val(meta), path(*.haplotypecaller.vcf.gz)    ]  all records, FILTER set
    tbi_all        = HC_ORIENTATION_APPLY.out.tbi       // channel: [ val(meta), path(*.haplotypecaller.vcf.gz.tbi)]
    vcf_raw        = GATK4_MERGEVCFS.out.vcf            // channel: [ val(meta), path(raw merged VCF, not published) ]
    tbi_raw        = GATK4_MERGEVCFS.out.tbi
    vc_metrics_csv   = TAPS_VC_METRICS.out.mqc             // channel: [ val(meta), path(*_mqc.tsv) ]
    mqc_files        = ch_multiqc_files.mix(ch_collated_versions)   // channel: path(*_mqc.tsv) + this workflow's software versions file
    versions         = ch_versions
}
