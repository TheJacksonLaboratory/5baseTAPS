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
include { TAPS_MULTIQC as MULTIQC_NONE     } from './modules/local/taps_multiqc/main'
include { TAPS_MULTIQC as MULTIQC_GERMLINE } from './modules/local/taps_multiqc/main'
include { TAPS_MULTIQC as MULTIQC_SOMATIC  } from './modules/local/taps_multiqc/main'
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
include { methodsDescriptionText } from './subworkflows/local/utils_nfcore_fastquorum_pipeline'

// Methods description file of one MultiQC report type (none | germline | somatic)
def methodsMqc(methods_template, mode) {
    return Channel.value(methodsDescriptionText(methods_template, mode))
        .collectFile(name: 'methods_description_mqc.yaml', sort: true)
}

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

    // --genome hg38 is the same human build as GRCh38: use the GRCh38 reference and resources (gnomAD, Mutect2, annotation).
    if (params.genome == 'hg38' && params.genomes?.containsKey('GRCh38')) {
        log.warn("--genome hg38: using the GRCh38 reference and resources (same chr1-22, X and Y sequence; other contigs differ from UCSC hg38).")
        params.replace('genome', 'GRCh38')
    }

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
    //   --run_gatk none | germline (default) | somatic | both
    //     germline: HaplotypeCaller (+ orientation / low_alt_support flags); somatic: tumor-only Mutect2 (GRCh38 only);
    //     both: the two callers side by side (neither uses the other's output); none: methylation only.
    //   Legacy values still accepted with a warning: --run_gatk true = germline, false = none; --somatic = somatic.
    //
    ch_hc_mqc_files    = Channel.empty()   // HaplotypeCaller sections (germline report)
    ch_m2_mqc_files    = Channel.empty()   // Mutect2 sections (somatic report)
    ch_ann_indexed     = Channel.empty()   // [ meta, callset, vcf, tbi ] for --annotate_vcf

    def gatk_mode = params.run_gatk.toString().trim().toLowerCase()
    def legacy_mode = [ 'true': 'germline', 'false': 'none' ]
    if (legacy_mode.containsKey(gatk_mode)) {
        log.warn("--run_gatk ${gatk_mode} is deprecated; use --run_gatk ${legacy_mode[gatk_mode]} (values: none, germline, somatic, both)")
        gatk_mode = legacy_mode[gatk_mode]
    }
    // A command-line value arrives as a string, and the string 'false' is truthy in Groovy.
    if (params.somatic.toString().toBoolean()) {
        if (gatk_mode == 'germline') {
            log.warn("--somatic is deprecated; use --run_gatk somatic (or --run_gatk both for HaplotypeCaller and Mutect2). Running Mutect2 instead of HaplotypeCaller.")
            gatk_mode = 'somatic'
        }
        else if (gatk_mode == 'none') {
            log.warn("--somatic is deprecated and has no effect with --run_gatk none (no GATK variant calling)")
        }
        else {
            log.warn("--somatic is deprecated and ignored: --run_gatk ${gatk_mode} already selects the callers")
        }
    }
    def gatk_modes = [ 'none', 'germline', 'somatic', 'both' ]
    if (!(gatk_mode in gatk_modes)) {
        log.error("--run_gatk must be one of ${gatk_modes.join(', ')} (got '${params.run_gatk}')")
        exit(1)
    }
    def run_hc       = gatk_mode in [ 'germline', 'both' ]
    def mutect2      = gatk_mode in [ 'somatic', 'both' ]
    def annotate_vcf = params.annotate_vcf.toString().toBoolean()
    // HaplotypeCaller read-orientation flag (FILTER 'orientation'); needs the gnomAD AF-only VCF (--gnomad_af or the genome config)
    def hc_orientation = params.hc_orientation.toString().toBoolean()
    log.info("GATK variant calling: --run_gatk ${gatk_mode}" + (run_hc ? ' (HaplotypeCaller)' : '') + (mutect2 ? ' (Mutect2)' : ''))

    def ch_cpg_mask = RASTAIR.out.cpg_mask
        .join(RASTAIR.out.cpg_mask_tbi)

    if (mutect2) {
        if (params.genome != 'GRCh38') {
            log.error("--run_gatk ${gatk_mode} (Mutect2) is only supported for --genome GRCh38 (got '${params.genome}'): the Mutect2 resources are GRCh38")
            exit(1)
        }
        // resources: a command-line value wins, otherwise the genome config (conf/genomes_*.config)
        def m2_res = [ 'germline_resource', 'pon', 'contam_ref' ].collectEntries { k -> [ (k): (params[k] ?: getGenomeAttribute(k)) ] }
        def m2_missing = [ 'germline_resource', 'pon' ].findAll { k -> !m2_res[k] }
        if (m2_missing) {
            log.error("--run_gatk ${gatk_mode} (Mutect2): genome config for GRCh38 does not define: ${m2_missing.join(', ')}")
            exit(1)
        }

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

        ch_m2_mqc_files = MUTECT2.out.mqc_files
        ch_ann_indexed = ch_ann_indexed
            .mix(MUTECT2.out.snp_vcf.join(MUTECT2.out.snp_tbi).map { meta, vcf, tbi -> [ meta, 'mutect2.PASS-SNP', vcf, tbi ] })
            .mix(MUTECT2.out.indel_vcf.join(MUTECT2.out.indel_tbi).map { meta, vcf, tbi -> [ meta, 'mutect2.PASS-INDEL', vcf, tbi ] })
    }

    if (run_hc) {
        def hc_gnomad = params.gnomad_af ?: getGenomeAttribute('gnomad_af')
        if (hc_orientation && !hc_gnomad) {
            log.warn("No gnomAD AF-only VCF for --genome ${params.genome}: skipping the HaplotypeCaller 'orientation' and 'low_alt_support' flags. Give --gnomad_af to run them.")
            hc_orientation = false
        }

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

        ch_hc_mqc_files = GATK.out.mqc_files
        ch_ann_indexed = ch_ann_indexed
            .mix(GATK.out.snp_vcf.join(GATK.out.snp_tbi).map { meta, vcf, tbi -> [ meta, 'haplotypecaller.PASS-SNP', vcf, tbi ] })
            .mix(GATK.out.indel_vcf.join(GATK.out.indel_tbi).map { meta, vcf, tbi -> [ meta, 'haplotypecaller.PASS-INDEL', vcf, tbi ] })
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
    // MODULE: MultiQC — one report per run type (--run_gatk), each from explicitly collected outputs:
    //   the base QC (FASTQUORUM, rastair, rastair Ti/Tv) plus the sections of that caller only, so a later run with
    //   another caller (-resume) leaves the earlier report untouched.
    //     none     : 5-base_multiqc_report.html
    //     germline : 5-base_germline_multiqc_report.html   (HaplotypeCaller)
    //     somatic  : 5-base_somatic_multiqc_report.html    (Mutect2)
    //     both     : the germline and the somatic report
    //   Inputs are sorted by file name so that the task hash does not depend on the arrival order (-resume).
    //
    ch_base_mqc = FASTQUORUM.out.multiqc_files
        .mix(RASTAIR.out.multiqc_files)
        .mix(TAPS_RASTAIR_TITV.out.mqc.map { it[1] })

    def mqc_config = file("${projectDir}/assets/multiqc_config.yml")
    def mqc_logo   = file("${projectDir}/assets/JAX_logo_rgb_transparentback.png")

    // Methods description of each report: the caller sentence and references depend on the report type only
    def methods_template = params.multiqc_methods_description
        ? file(params.multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)

    ch_multiqc_reports = Channel.empty()
    if (!run_hc && !mutect2) {
        MULTIQC_NONE(ch_base_mqc.mix(methodsMqc(methods_template, 'none')).flatten().toSortedList { it.name }, mqc_config, mqc_logo)
        ch_multiqc_reports = ch_multiqc_reports.mix(MULTIQC_NONE.out.report)
    }
    if (run_hc) {
        MULTIQC_GERMLINE(ch_base_mqc.mix(ch_hc_mqc_files).mix(methodsMqc(methods_template, 'germline')).flatten().toSortedList { it.name }, mqc_config, mqc_logo)
        ch_multiqc_reports = ch_multiqc_reports.mix(MULTIQC_GERMLINE.out.report)
    }
    if (mutect2) {
        MULTIQC_SOMATIC(ch_base_mqc.mix(ch_m2_mqc_files).mix(methodsMqc(methods_template, 'somatic')).flatten().toSortedList { it.name }, mqc_config, mqc_logo)
        ch_multiqc_reports = ch_multiqc_reports.mix(MULTIQC_SOMATIC.out.report)
    }

    emit:
    multiqc_report = ch_multiqc_reports.toList()  // channel: [ /path/to/5-base[_germline|_somatic]_multiqc_report.html, ... ]
}
