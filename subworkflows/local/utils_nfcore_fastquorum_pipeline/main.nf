//
// Subworkflow with functionality specific to the TheJacksonLaboratory/5baseTAPS pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap } from 'plugin/nf-schema'
include { samplesheetToList } from 'plugin/nf-schema'
include { completionEmail } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary } from '../../nf-core/utils_nfcore_pipeline'
include { imNotification } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {
    take:
    version // boolean: Display version and exit
    validate_params // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir //  string: The output directory where the results will be saved
    input //  string: Path to input samplesheet

    main:

    ch_versions = Channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE(
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1,
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    UTILS_NFSCHEMA_PLUGIN(
        workflow,
        validate_params,
        null,
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE(
        nextflow_cli_args
    )

    // Skip when --help/--help_full is requested
    if (!params.help && !params.help_full) {
        validateInputParameters()

        //
        // Create channel from input file provided through params.input
        //

        Channel
            .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
            .map { meta, fastq_1, fastq_2, fastq_3, fastq_4 ->
                return [meta.id, meta, [fastq_1, fastq_2, fastq_3, fastq_4]]
            }
            .map {
                // Validate a given _row_ in the sample sheet.  Does not compare runs (e.g. lanes) for a given sample across
                // rows
                validateInputSamplesheetRow(it)
            }
            .groupTuple()
            .map {
                // Validate runs (e.g. lanes) for a given sample.
                validateInputSamplesheet(it)
            }
            .flatMap { meta, fastqs ->
                // Convert back to having one item per run (not sample).  This enables us to pre-process each run
                // independently up through mapping, then merge them prior to grouping by UMI.
                fastqs.withIndex().collect { fastq, lane_idx ->
                    [meta + [lane: lane_idx], fastq]
                }
            }
            .set { ch_samplesheet }
    } else {
        ch_samplesheet = Channel.empty()
    }

    emit:
    samplesheet = ch_samplesheet
    versions = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {
    take:
    email // string: email address
    email_on_fail // string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir // path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    hook_url // string: hook URL for notifications
    multiqc_report // string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)
        if (hook_url) {
            imNotification(summary_params, hook_url)
        }
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()
}

// Validates channels from input samplesheet _before_ grouping by the sample identifier
//
// Assumes that multiples runs (e.g. lanes) for a given sample have not been grouped together.  Row should be a tuple:
// 1. The unique sample identifier
// 2. The metadata for the sample
// 3. The list of FASTQs to use for the sample
//
// Validates:
// 1. The number of FASTQs matches the number of segments in the read structure.  E.g. for paired end reads, there must
//    be two FASTQs (R1 and R2), and two segments in the read structure (e.g. "12M+T" and "+T").  NB: a read structure
//    is a space delimited string where each value is a _read segment_.  See:
//    https://github.com/fulcrumgenomics/fgbio/wiki/Read-Structures
def validateInputSamplesheetRow(row) {
    def (meta, fastqs) = row[1..2]
    def num_segments = meta.read_structure.tokenize(" ").size()
    def num_fastqs = fastqs.flatten().size()
    if (num_segments < num_fastqs) {
        error("Please check input samplesheet -> Too few read structures (${num_segments}) for ${num_fastqs} FASTQs for ${meta.id}")
    }
    else if (num_segments > num_fastqs) {
        error("Please check input samplesheet -> Too many read structures (${num_segments}) for ${num_fastqs} FASTQs for ${meta.id}")
    }

    // NB: the collect here doesn't care which FASTQ list is empty
    return [row[0], row[1], row[2].findAll { it -> it.size() > 0 }]
}

//
// Validate channels from input samplesheet _after_ grouping by the sample identifier
//
// Assumes that multiple runs (e.g. lanes) for a given sample have been grouped together.  Input should be a tuple:
// 1. The unique sample identifier
// 2. The list of run-specific metadata.  NB: all runs must have the same `id` property, matching (1).
// 3. The list of run-specific FASTQs in the same order as (2).  Each run will have a list of FASTQs (e.g. paired end).
//
// Validates:
// 1. The number of FASTQs is the same across all runs.  E.g. all runs are paired end.
// 2. The read structure is the same for all runs.
//
// Returns:
// Adds the `n_samples` property to the metadata, and returns a tuple of the metadata and list of list of FASTQs.
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]
    def fastqs_per_sample_ok = fastqs.collect { it.size() }.unique().size == 1
    if (!fastqs_per_sample_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must have the same number of FASTQs: ${metas[0].id}")
    }
    def read_structures_ok = metas.collect { it.read_structure }.unique().size == 1
    if (!read_structures_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must have the same read stucture: ${metas[0].id}")
    }

    return [metas[0] + [n_samples: metas.size()], fastqs]
}

//
// Get attribute from genome config file e.g. fasta
//
def getGenomeAttribute(attribute) {
    // hg38 is looked up as GRCh38 (same redirect as in main.nf, whose params.replace does not reach this script)
    def genome = params.genome == 'hg38' && params.genomes?.containsKey('GRCh38') ? 'GRCh38' : params.genome
    if (params.genomes && genome && params.genomes.containsKey(genome)) {
        if (params.genomes[genome].containsKey(attribute)) {
            return params.genomes[genome][attribute]
        }
    }
    return null
}

//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" + "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" + "  Currently, the available genome keys are:\n" + "  ${params.genomes.keySet().join(", ")}\n" + "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def citation_text = [
        "Tools used in the workflow included:",
        "BWA (Li 2013)",
        "FastQC (Andrews 2010),",
        "FGBio (doi: 10.5281/zenodo.10456900)",
        "MultiQC (Ewels et al. 2016)",
        "SAMtools (Li 2009)",
        ".",
    ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
        "<li>Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv. 2013 May 26. doi: 10.48550/arXiv.1303.3997<li>",
        "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/</li>",
        "<li>Homer N, Fennell T, et al. (2024). fulcrumgenomics/fgbio: Release 2.2.1 (2.2.1). Zenodo. https://doi.org/10.5281/zenodo.10456901</li>",
        "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>",
        "<li>Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R; 1000 Genome Project Data Processing Subgroup. The Sequence Alignment/Map format and SAMtools. Bioinformatics. 2009 Aug 15;25(16):2078-9. doi: 10.1093/bioinformatics/btp352. Epub 2009 Jun 8. PubMed PMID: 19505943; PubMed Central PMCID: PMC2723002.</li>",
    ].join(' ').trim()

    return reference_text
}

//
// Variant-calling part of the methods text and references for one MultiQC report type (none | germline | somatic).
// Each report states only the caller it contains, and the text depends on the report type only (not on the launch).
//
def callerMethods(mode) {
    def mckenna = "<li>McKenna, A., Hanna, M., Banks, E., Sivachenko, A., Cibulskis, K., Kernytsky, A., Garimella, K., Altshuler, D., Gabriel, S., Daly, M., &amp; DePristo, M. A. (2010). The Genome Analysis Toolkit: A MapReduce framework for analyzing next-generation DNA sequencing data. Genome Research, 20(9), 1297-1303. doi: <a href=\"https://doi.org/10.1101/gr.107524.110\">10.1101/gr.107524.110</a></li>"
    def benjamin = "<li>Benjamin, D., Sato, T., Cibulskis, K., Getz, G., Stewart, C., &amp; Lichtenstein, L. (2019). Calling somatic SNVs and indels with Mutect2. bioRxiv. doi: <a href=\"https://doi.org/10.1101/861054\">10.1101/861054</a></li>"
    def danecek = "<li>Danecek, P., Bonfield, J. K., et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008. doi: <a href=\"https://doi.org/10.1093/gigascience/giab008\">10.1093/gigascience/giab008</a></li>"
    if (mode == 'germline') {
        return [
            text: "Germline variant calling was performed with GATK HaplotypeCaller (<a href=\"https://doi.org/10.1101/gr.107524.110\">McKenna <em>et al.</em>, 2010</a>), excluding CpG sites with the rastair CpG mask; the PASS calls were summarised with bcftools stats (<a href=\"https://doi.org/10.1093/gigascience/giab008\">Danecek <em>et al.</em>, 2021</a>).",
            bibliography: mckenna + " " + danecek,
        ]
    }
    if (mode == 'somatic') {
        return [
            text: "Somatic variant calling (tumor-only) was performed with GATK Mutect2 (<a href=\"https://doi.org/10.1101/861054\">Benjamin <em>et al.</em>, 2019</a>) using a germline resource and a panel of normals, excluding CpG sites with the rastair CpG mask; calls were flagged with GATK FilterMutectCalls (read-orientation model and, when a contamination resource was provided, a contamination estimate) and the PASS calls were summarised with bcftools stats (<a href=\"https://doi.org/10.1093/gigascience/giab008\">Danecek <em>et al.</em>, 2021</a>).",
            bibliography: benjamin + " " + mckenna + " " + danecek,
        ]
    }
    return [
        text: "No GATK variant calling was performed (--run_gatk none); the SNP calls in this report are the rastair calls.",
        bibliography: "",
    ]
}

def methodsDescriptionText(mqc_methods_yaml, mode = 'none') {
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    }
    else {
        meta["doi_text"] = ""
    }
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()

    // Variant-calling text and references of this report type
    def caller = callerMethods(mode)
    meta["caller_text"] = caller.text
    meta["caller_bibliography"] = caller.bibliography

    def methods_text = mqc_methods_yaml.text

    def engine = new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
