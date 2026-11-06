#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    TheJacksonLaboratory/5baseTAPS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/TheJacksonLaboratory/5baseTAPS
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FASTQUORUM          } from './workflows/fastquorum'
include { RASTAIR              } from './workflows/rastair'
include { GATK_VARIANTCALL as GATK } from './workflows/gatk_variantcall'
include { MUTECT2_VARIANTCALL as MUTECT2 } from './workflows/mutect2_variantcall'
include { TAPS_RASTAIR_TITV } from './modules/local/taps_rastair_titv/main'
include { ANNOTATE_VCF       } from './subworkflows/local/annotate_vcf/main'
include { TAPS_QC_REPORT      } from './modules/local/taps_qc_report/main'
include { TAPS_MULTIQC        } from './modules/local/taps_multiqc/main'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_fastquorum_pipeline'
include { PIPELINE_COMPLETION } from './subworkflows/local/utils_nfcore_fastquorum_pipeline'
include { BWAMEM2_INDEX  } from './modules/nf-core/bwamem2/index/main'
include { SAMTOOLS_FAIDX } from './modules/nf-core/samtools/faidx/main'
include { SAMTOOLS_DICT  } from './modules/nf-core/samtools/dict/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    GENOME PARAMETER VALUES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { getGenomeAttribute } from './subworkflows/local/utils_nfcore_fastquorum_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow {
    // A command-line --duplex_seq false arrives as the STRING 'false' on Nextflow 26.x, which is truthy
    // in Groovy, so every `if (params.duplex_seq)` would take the duplex branch. Convert it once here.
    params.replace('duplex_seq', params.duplex_seq.toString().toBoolean())

    // Populate genome params from the genome config when not explicitly provided.
    // Must run before any subworkflow that reads params.fasta / params.bwamem2.
    if (!params.fasta     && getGenomeAttribute('fasta'))     params.replace('fasta',     getGenomeAttribute('fasta'))
    if (!params.fasta_fai && getGenomeAttribute('fasta_fai')) params.replace('fasta_fai', getGenomeAttribute('fasta_fai'))
    if (!params.dict      && getGenomeAttribute('dict'))      params.replace('dict',      getGenomeAttribute('dict'))
    if (!params.bwamem2   && getGenomeAttribute('bwamem2'))   params.replace('bwamem2',   getGenomeAttribute('bwamem2'))

    // If --fasta was explicitly provided and differs from the genome config's fasta,
    // genome-derived indexes won't match — null them so they get rebuilt.
    if (params.fasta && getGenomeAttribute('fasta') && params.fasta != getGenomeAttribute('fasta')) {
        params.replace('fasta_fai', null)
        params.replace('dict',      null)
        params.replace('bwamem2',   null)
    }

    // Reset to null if local index files no longer exist; triggers rebuild from FASTA.
    if (params.fasta_fai && !file(params.fasta_fai).exists()) {
        log.warn "fasta_fai not found at ${params.fasta_fai} — will rebuild from FASTA"
        params.replace('fasta_fai', null)
    }
    if (params.dict && !file(params.dict).exists()) {
        log.warn "dict not found at ${params.dict} — will rebuild from FASTA"
        params.replace('dict', null)
    }
    if (params.bwamem2) {
        def bwa_dir = file(params.bwamem2)
        if (!bwa_dir.exists() || bwa_dir.list()?.size() == 0) {
            log.warn "bwamem2 index not found or empty at ${params.bwamem2} — will rebuild from FASTA"
            params.replace('bwamem2', null)
        }
    }

    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    // command-line booleans arrive as strings on Nextflow 26+ ('false' is truthy): convert before passing them on
    PIPELINE_INITIALISATION(
        params.version.toString().toBoolean(),
        params.validate_params.toString().toBoolean(),
        params.monochrome_logs.toString().toBoolean(),
        args,
        params.outdir,
        params.input,
    )

    // Skip main workflow when --help/--help_full is requested.
    if (!params.help && !params.help_full) {
        //
        // WORKFLOW: Run main workflow
        //
        JAXGT_5BASETAPS(
            PIPELINE_INITIALISATION.out.samplesheet
        )
        //
        // SUBWORKFLOW: Run completion tasks
        //
        PIPELINE_COMPLETION(
            params.email,
            params.email_on_fail,
            params.plaintext_email.toString().toBoolean(),
            params.outdir,
            params.monochrome_logs.toString().toBoolean(),
            params.hook_url,
            JAXGT_5BASETAPS.out.multiqc_report,
        )
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow JAXGT_5BASETAPS {
    take:
    samplesheet // channel: samplesheet read in from --input

    main:
    // Initialize fasta file with meta map:
    fasta = params.fasta ? Channel.fromPath(params.fasta).map { it -> [[id: it.baseName], it] }.collect() : Channel.empty()

    // Set various consensus calling and filtering parameters if not given
    if (params.duplex_seq) {
        if (params.groupreadsbyumi_strategy == '') {
            params.replace("groupreadsbyumi_strategy", 'Paired')
        }
        else if (params.groupreadsbyumi_strategy != 'Paired') {
            log.error("config groupreadsbyumi_strategy must be 'Paired' for duplex-sequencing data")
            exit(1)
        }
        if (params.call_min_reads == '') {
            params.replace("call_min_reads", '1 0 0')
        }
        if (!params.filter_min_reads) {
            params.replace("filter_min_reads", '1 0 0') 
        }
    }
    else {
        if (params.groupreadsbyumi_strategy == '') {
            params.replace("groupreadsbyumi_strategy", 'Adjacency')
        }
        else if (params.groupreadsbyumi_strategy == 'Paired') {
            log.error("config groupreadsbyumi_strategy cannot be 'Paired' for non-duplex-sequencing data")
            exit(1)
        }
        if (params.call_min_reads == '') {
            params.replace("call_min_reads", '1')
        }
        if (params.filter_min_reads == '') {
            params.replace("filter_min_reads", '1')
        }
    }

    if (!params.bwamem2)   BWAMEM2_INDEX(fasta)
    if (!params.fasta_fai) SAMTOOLS_FAIDX(fasta, [[id: 'no_fai'], []])
    if (!params.dict)      SAMTOOLS_DICT(fasta)

    dict = params.dict
        ? Channel.fromPath(params.dict).map { it -> [[id: 'dict'], it] }.collect()
        : SAMTOOLS_DICT.out.dict.collect()
    fasta_fai = params.fasta_fai
        ? Channel.fromPath(params.fasta_fai).map { it -> [[id: 'fai'], it] }.collect()
        : SAMTOOLS_FAIDX.out.fai.collect()
    bwamem2 = params.bwamem2
        ? Channel.fromPath(params.bwamem2, type: 'dir').map { it -> [[id: 'bwamem2'], it] }.collect()
        : BWAMEM2_INDEX.out.index.collect()
    //
    // WORKFLOW: Run pipeline
    //
    FASTQUORUM(
        params,
        samplesheet,
        bwamem2,
        dict,
        fasta,
        fasta_fai,
    )

    //
    // WORKFLOW: Downstream analysis — methylation calling, variant calling, QC
    //
    RASTAIR(
        FASTQUORUM.out.bam,
        FASTQUORUM.out.bai,
        fasta,
        fasta_fai,
        FASTQUORUM.out.unmapped_bam,
        FASTQUORUM.out.prededup_flagstat,
        FASTQUORUM.out.mosdepth_summary,
        FASTQUORUM.out.mosdepth_dist,
    )

    //
    // WORKFLOW: GATK variant calling — non-CpG variants, CpG sites excluded via rastair mask
    //   Skip with --run_gatk false for methylation-only runs.
    //   --somatic replaces HaplotypeCaller with tumor-only Mutect2 (GRCh38 only); with --run_gatk false no GATK caller runs.
    //
    ch_vc_metrics_csv  = Channel.empty()
    ch_gatk_mqc_files  = Channel.empty()
    ch_vc_snp_vcf      = Channel.empty()
    ch_vc_snp_tbi      = Channel.empty()
    ch_vc_indel_vcf    = Channel.empty()
    ch_vc_indel_tbi    = Channel.empty()

    // A command-line value arrives as a string, and the string 'false' is truthy in Groovy.
    def somatic = params.somatic.toString().toBoolean()
    def run_gatk = params.run_gatk.toString().toBoolean()
    def annotate_vcf = params.annotate_vcf.toString().toBoolean()
    // run_gatk false: no GATK variant caller at all (HaplotypeCaller or Mutect2); --somatic then has no effect
    def mutect2 = run_gatk && somatic
    // HaplotypeCaller read-orientation flag (FILTER 'orientation'); needs the gnomAD AF-only VCF (--gnomad_af or the genome config)
    def hc_orientation = params.hc_orientation.toString().toBoolean()
    def vc_label = mutect2 ? 'mutect2.PASS' : 'haplotypecaller.PASS'

    if (mutect2) {
        if (params.genome != 'GRCh38') {
            log.error("--somatic is only supported for --genome GRCh38 (got '${params.genome}'): the Mutect2 resources are GRCh38")
            exit(1)
        }
        // resources: a command-line value wins, otherwise the genome config (conf/genomes_*.config)
        def m2_res = [ 'germline_resource', 'pon', 'contam_ref' ].collectEntries { k -> [ (k): (params[k] ?: getGenomeAttribute(k)) ] }
        def m2_missing = [ 'germline_resource', 'pon' ].findAll { k -> !m2_res[k] }
        if (m2_missing) {
            log.error("--somatic: genome config for GRCh38 does not define: ${m2_missing.join(', ')}")
            exit(1)
        }

        ch_cpg_mask = RASTAIR.out.cpg_mask
            .join(RASTAIR.out.cpg_mask_tbi)

        MUTECT2(
            FASTQUORUM.out.bam,
            FASTQUORUM.out.bai,
            fasta,
            fasta_fai,
            dict,
            ch_cpg_mask,
            RASTAIR.out.meth_summary,
            m2_res.germline_resource,
            m2_res.pon,
            m2_res.contam_ref,
        )

        ch_vc_metrics_csv  = MUTECT2.out.vc_metrics_csv
        ch_gatk_mqc_files  = MUTECT2.out.mqc_files
        ch_vc_snp_vcf      = MUTECT2.out.snp_vcf
        ch_vc_snp_tbi      = MUTECT2.out.snp_tbi
        ch_vc_indel_vcf    = MUTECT2.out.indel_vcf
        ch_vc_indel_tbi    = MUTECT2.out.indel_tbi
    }
    else if (run_gatk) {
        def hc_gnomad = params.gnomad_af ?: getGenomeAttribute('gnomad_af')
        if (hc_orientation && !hc_gnomad) {
            log.error("hc_orientation: no gnomAD AF-only VCF; set --gnomad_af, define gnomad_af in the genome config, or use --hc_orientation false")
            exit(1)
        }

        ch_cpg_mask = RASTAIR.out.cpg_mask
            .join(RASTAIR.out.cpg_mask_tbi)

        GATK(
            FASTQUORUM.out.bam,
            FASTQUORUM.out.bai,
            fasta,
            fasta_fai,
            dict,
            ch_cpg_mask,
            RASTAIR.out.meth_summary,
            hc_orientation,
            hc_gnomad,
        )

        ch_vc_metrics_csv  = GATK.out.vc_metrics_csv
        ch_gatk_mqc_files  = GATK.out.mqc_files
        ch_vc_snp_vcf      = GATK.out.snp_vcf
        ch_vc_snp_tbi      = GATK.out.snp_tbi
        ch_vc_indel_vcf    = GATK.out.indel_vcf
        ch_vc_indel_tbi    = GATK.out.indel_tbi
    }

    //
    // MODULE: Ti/Tv of the rastair SNP calls (the Ti/Tv reported in MultiQC; independent of the variant caller)
    //
    TAPS_RASTAIR_TITV(RASTAIR.out.rastair_vcf, fasta, fasta_fai)

    //
    // WORKFLOW: Annotated copies of the GATK and rastair VCFs (GRCh38 only) — extra files,
    //   the original VCFs are untouched. Enable with --annotate_vcf.
    //
    if (annotate_vcf) {
        if (params.genome != 'GRCh38') {
            log.error("--annotate_vcf is only supported for --genome GRCh38 (got '${params.genome}'): the annotation resources are GRCh38")
            exit(1)
        }
        def ann_res = [ 'dbsnp', 'gnomad_af', 'clinvar', 'dbnsfp', 'snpeff_db', 'snpeff_config' ].collectEntries { k -> [ (k): getGenomeAttribute(k) ] }
        def ann_missing = ann_res.findAll { k, v -> !v }.keySet()
        if (ann_missing) {
            log.error("--annotate_vcf: genome config for GRCh38 does not define: ${ann_missing.join(', ')}")
            exit(1)
        }

        ch_ann_indexed = run_gatk
            ? ch_vc_snp_vcf.join(ch_vc_snp_tbi).map { meta, vcf, tbi -> [ meta, "${vc_label}-SNP".toString(), vcf, tbi ] }
                .mix(ch_vc_indel_vcf.join(ch_vc_indel_tbi).map { meta, vcf, tbi -> [ meta, "${vc_label}-INDEL".toString(), vcf, tbi ] })
            : Channel.empty()
        ch_ann_rastair = RASTAIR.out.rastair_vcf.map { meta, vcf -> [ meta, 'rastair_call', vcf ] }

        ANNOTATE_VCF(
            ch_ann_indexed,
            ch_ann_rastair,
            params.annotate_chroms.tokenize(','),
            ann_res.dbsnp,
            ann_res.gnomad_af,
            ann_res.clinvar,
            ann_res.dbnsfp,
            ann_res.snpeff_db,
            ann_res.snpeff_config,
        )
    }

    //
    // MODULE: TAPS_MULTIQC — run MultiQC on explicitly collected outputs after all workflows complete.
    //
    ch_multiqc_inputs = FASTQUORUM.out.multiqc_files
        .mix(RASTAIR.out.multiqc_files)
        .mix(ch_gatk_mqc_files)
        .mix(TAPS_RASTAIR_TITV.out.mqc.map { it[1] })
        .flatten()
        .collect()

    TAPS_MULTIQC(
        ch_multiqc_inputs,
        file("${projectDir}/assets/multiqc_config.yml"),
        file("${projectDir}/assets/JAX_logo_rgb_transparentback.png"),
    )

    emit:
    multiqc_report = TAPS_MULTIQC.out.report.toList()  // channel: /path/to/multiqc_report.html
}
