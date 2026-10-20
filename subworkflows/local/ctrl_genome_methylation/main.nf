/*
 * Control genome methylation subworkflow (rd mode, lambda + pUC19)
 *
 * Runs the full fgbio UMI-collapse pipeline against a spike-in control genome,
 * then calls methylation with rastair and emits a global methylation summary.
 * Mirrors the FASTQUORUM rd-mode path exactly (CALL* → ALIGN → FILTER → RASTAIR).
 *
 * Two entry-point workflows, one per control genome:
 *   LAMBDA_METH  — lambda phage (negative control)
 *   PUC19_METH   — pUC19 plasmid (positive control)
 *
 * Only --mode rd is supported; non-rd (CALLANDFILTER*) paths are not wired.
 */

// ── Lambda-specific module imports ─────────────────────────────────────────
include { ALIGN_BAM as LAMBDA_ALIGN_RAW_BAM                               } from '../../../modules/local/align_bam/main'
include { ALIGN_BAM as LAMBDA_ALIGN_CONS                         } from '../../../modules/local/align_bam/main'
include { SAMTOOLS_MERGE as LAMBDA_MERGE_BAM                               } from '../../../modules/nf-core/samtools/merge/main'
include { SAMTOOLS_FLAGSTAT as LAMBDA_SAMTOOLS_FLAGSTAT                   } from '../../../modules/local/samtools/flagstat/main'
include { GROUP_UMI as LAMBDA_GROUP_UMI                 } from '../../../modules/local/fgbio/groupreadsbyumi/main'
include { CALL_DUPLEX as LAMBDA_CALL_DUPLEX   } from '../../../modules/local/fgbio/callduplexconsensusreads/main'
include { FGBIO_CALLMOLECULARCONSENSUSREADS as LAMBDA_CALLMOLECULARCONSENSUSREADS } from '../../../modules/local/fgbio/callmolecularconsensusreads/main'
include { CONSENSUS as LAMBDA_CONSENSUS       } from '../../../modules/local/fgbio/filterconsensusreads/main'
include { RASTAIR_CALL as LAMBDA_RASTAIR_CALL                             } from '../../../modules/nf-core/rastair/call/main'
include { METH_SUMMARY as LAMBDA_METH_SUMMARY             } from '../../../modules/local/rastair_call_summary/main'

// ── pUC19-specific module imports ──────────────────────────────────────────
include { ALIGN_BAM as PUC19_ALIGN_RAW_BAM                               } from '../../../modules/local/align_bam/main'
include { ALIGN_BAM as PUC19_ALIGN_CONS                         } from '../../../modules/local/align_bam/main'
include { SAMTOOLS_MERGE as PUC19_MERGE_BAM                               } from '../../../modules/nf-core/samtools/merge/main'
include { SAMTOOLS_FLAGSTAT as PUC19_SAMTOOLS_FLAGSTAT                    } from '../../../modules/local/samtools/flagstat/main'
include { GROUP_UMI as PUC19_GROUP_UMI                 } from '../../../modules/local/fgbio/groupreadsbyumi/main'
include { CALL_DUPLEX as PUC19_CALL_DUPLEX   } from '../../../modules/local/fgbio/callduplexconsensusreads/main'
include { FGBIO_CALLMOLECULARCONSENSUSREADS as PUC19_CALLMOLECULARCONSENSUSREADS } from '../../../modules/local/fgbio/callmolecularconsensusreads/main'
include { CONSENSUS as PUC19_CONSENSUS       } from '../../../modules/local/fgbio/filterconsensusreads/main'
include { RASTAIR_CALL as PUC19_RASTAIR_CALL                             } from '../../../modules/nf-core/rastair/call/main'
include { METH_SUMMARY as PUC19_METH_SUMMARY             } from '../../../modules/local/rastair_call_summary/main'

// ──────────────────────────────────────────────────────────────────────────

// --duplex_seq can arrive from the command line as the STRING 'false' (truthy in Groovy), and this
// nested subworkflow does not see the conversion done in main.nf, so it converts the value itself.
def isDuplexSeq() {
    return params.duplex_seq.toString().toBoolean()
}

workflow LAMBDA_METH {

    take:
    ch_unmapped_bam    // channel: [ val(meta), path(unmapped.bam) ] — one per samplesheet row
    ch_fasta           // value channel: [ val(meta), path(fasta) ]
    ch_fasta_fai       // value channel: [ val(meta), path(fai) ]
    ch_dict            // value channel: [ val(meta), path(dict) ]
    ch_bwamem2         // value channel: [ val(meta), path(bwamem2_dir) ]

    main:
    ch_versions = Channel.empty()

    LAMBDA_ALIGN_RAW_BAM(
        ch_unmapped_bam,
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
        ch_bwamem2,
        "template-coordinate"
    )
    ch_versions = ch_versions.mix(LAMBDA_ALIGN_RAW_BAM.out.versions.first())

    bam_to_merge = LAMBDA_ALIGN_RAW_BAM.out.bam
        .map { meta, bam ->
            def meta_no_lane = meta.findAll { k, v -> k != 'lane' }
            [groupKey(meta_no_lane, meta_no_lane.n_samples), bam]
        }
        .groupTuple()
        .branch { meta, bam ->
            single:   meta.n_samples <= 1
                return [meta, bam[0]]
            multiple: meta.n_samples > 1
        }

    LAMBDA_MERGE_BAM(bam_to_merge.multiple, [[], []], [[], []])
    ch_versions = ch_versions.mix(LAMBDA_MERGE_BAM.out.versions.first())

    bam_all = LAMBDA_MERGE_BAM.out.bam.mix(bam_to_merge.single)

    LAMBDA_SAMTOOLS_FLAGSTAT(bam_all)
    ch_versions = ch_versions.mix(LAMBDA_SAMTOOLS_FLAGSTAT.out.versions.first())

    def umi_strategy = params.groupreadsbyumi_strategy ?: (isDuplexSeq() ? 'Paired' : 'Adjacency')
    log.info("[fgbio GroupReadsByUmi] strategy='${umi_strategy}' (duplex_seq=${isDuplexSeq()})")
    LAMBDA_GROUP_UMI(bam_all, umi_strategy, params.groupreadsbyumi_edits)
    ch_versions = ch_versions.mix(LAMBDA_GROUP_UMI.out.versions.first())

    if (isDuplexSeq()) {
        LAMBDA_CALL_DUPLEX(
            LAMBDA_GROUP_UMI.out.bam,
            params.call_min_reads,
            params.call_min_baseq
        )
        ch_versions = ch_versions.mix(LAMBDA_CALL_DUPLEX.out.versions.first())
        ch_consensus_bam = LAMBDA_CALL_DUPLEX.out.bam
    }
    else {
        LAMBDA_CALLMOLECULARCONSENSUSREADS(
            LAMBDA_GROUP_UMI.out.bam,
            params.call_min_reads,
            params.call_min_baseq
        )
        ch_versions = ch_versions.mix(LAMBDA_CALLMOLECULARCONSENSUSREADS.out.versions.first())
        ch_consensus_bam = LAMBDA_CALLMOLECULARCONSENSUSREADS.out.bam
    }

    LAMBDA_ALIGN_CONS(
        ch_consensus_bam,
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
        ch_bwamem2,
        "none"
    )
    ch_versions = ch_versions.mix(LAMBDA_ALIGN_CONS.out.versions.first())

    LAMBDA_CONSENSUS(
        LAMBDA_ALIGN_CONS.out.bam,
        ch_fasta,
        params.filter_min_reads,
        params.filter_min_baseq,
        params.filter_max_base_error_rate
    )
    ch_versions = ch_versions.mix(LAMBDA_CONSENSUS.out.versions.first())

    LAMBDA_RASTAIR_CALL(
        LAMBDA_CONSENSUS.out.bam,
        LAMBDA_CONSENSUS.out.bai,
        ch_fasta,
        ch_fasta_fai
    )
    ch_versions = ch_versions.mix(LAMBDA_RASTAIR_CALL.out.versions)

    LAMBDA_METH_SUMMARY(
        LAMBDA_RASTAIR_CALL.out.bed
    )
    ch_versions = ch_versions.mix(LAMBDA_METH_SUMMARY.out.versions)

    emit:
    meth_summary  = LAMBDA_METH_SUMMARY.out.tsv       // channel: [ val(meta), path("*.methylation_summary.tsv") ]
    flagstat      = LAMBDA_SAMTOOLS_FLAGSTAT.out.flagstat      // channel: [ val(meta), path("*.flagstat") ]
    versions      = ch_versions
}

// ──────────────────────────────────────────────────────────────────────────

workflow PUC19_METH {

    take:
    ch_unmapped_bam
    ch_fasta
    ch_fasta_fai
    ch_dict
    ch_bwamem2

    main:
    ch_versions = Channel.empty()

    PUC19_ALIGN_RAW_BAM(
        ch_unmapped_bam,
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
        ch_bwamem2,
        "template-coordinate"
    )
    ch_versions = ch_versions.mix(PUC19_ALIGN_RAW_BAM.out.versions.first())

    bam_to_merge = PUC19_ALIGN_RAW_BAM.out.bam
        .map { meta, bam ->
            def meta_no_lane = meta.findAll { k, v -> k != 'lane' }
            [groupKey(meta_no_lane, meta_no_lane.n_samples), bam]
        }
        .groupTuple()
        .branch { meta, bam ->
            single:   meta.n_samples <= 1
                return [meta, bam[0]]
            multiple: meta.n_samples > 1
        }

    PUC19_MERGE_BAM(bam_to_merge.multiple, [[], []], [[], []])
    ch_versions = ch_versions.mix(PUC19_MERGE_BAM.out.versions.first())

    bam_all = PUC19_MERGE_BAM.out.bam.mix(bam_to_merge.single)

    PUC19_SAMTOOLS_FLAGSTAT(bam_all)
    ch_versions = ch_versions.mix(PUC19_SAMTOOLS_FLAGSTAT.out.versions.first())

    def puc19_umi_strategy = params.groupreadsbyumi_strategy ?: (isDuplexSeq() ? 'Paired' : 'Adjacency')
    log.info("[fgbio GroupReadsByUmi] pUC19 strategy='${puc19_umi_strategy}' (duplex_seq=${isDuplexSeq()})")
    PUC19_GROUP_UMI(bam_all, puc19_umi_strategy, params.groupreadsbyumi_edits)
    ch_versions = ch_versions.mix(PUC19_GROUP_UMI.out.versions.first())

    if (isDuplexSeq()) {
        PUC19_CALL_DUPLEX(
            PUC19_GROUP_UMI.out.bam,
            params.call_min_reads,
            params.call_min_baseq
        )
        ch_versions = ch_versions.mix(PUC19_CALL_DUPLEX.out.versions.first())
        ch_consensus_bam = PUC19_CALL_DUPLEX.out.bam
    }
    else {
        PUC19_CALLMOLECULARCONSENSUSREADS(
            PUC19_GROUP_UMI.out.bam,
            params.call_min_reads,
            params.call_min_baseq
        )
        ch_versions = ch_versions.mix(PUC19_CALLMOLECULARCONSENSUSREADS.out.versions.first())
        ch_consensus_bam = PUC19_CALLMOLECULARCONSENSUSREADS.out.bam
    }

    PUC19_ALIGN_CONS(
        ch_consensus_bam,
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
        ch_bwamem2,
        "none"
    )
    ch_versions = ch_versions.mix(PUC19_ALIGN_CONS.out.versions.first())

    PUC19_CONSENSUS(
        PUC19_ALIGN_CONS.out.bam,
        ch_fasta,
        params.filter_min_reads,
        params.filter_min_baseq,
        params.filter_max_base_error_rate
    )
    ch_versions = ch_versions.mix(PUC19_CONSENSUS.out.versions.first())

    PUC19_RASTAIR_CALL(
        PUC19_CONSENSUS.out.bam,
        PUC19_CONSENSUS.out.bai,
        ch_fasta,
        ch_fasta_fai
    )
    ch_versions = ch_versions.mix(PUC19_RASTAIR_CALL.out.versions)

    PUC19_METH_SUMMARY(
        PUC19_RASTAIR_CALL.out.bed
    )
    ch_versions = ch_versions.mix(PUC19_METH_SUMMARY.out.versions)

    emit:
    meth_summary  = PUC19_METH_SUMMARY.out.tsv        // channel: [ val(meta), path("*.methylation_summary.tsv") ]
    flagstat      = PUC19_SAMTOOLS_FLAGSTAT.out.flagstat       // channel: [ val(meta), path("*.flagstat") ]
    versions      = ch_versions
}
