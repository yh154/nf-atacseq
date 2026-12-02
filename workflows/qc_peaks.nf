include { CAT_FASTQ; FASTQC; FASTP                          } from '../modules/local/reads'
include { BOWTIE2_BUILD; ALIGN_FILTER; MARKDUP              } from '../modules/local/align'
include { BAMCOVERAGE; PLOTFINGERPRINT                      } from '../modules/local/tracks'
include { GTF2TSS; COMPUTEMATRIX; TSS_ENRICHMENT            } from '../modules/local/tracks'
include { MACS3; FRIP                                       } from '../modules/local/peaks'

/*
 * MODULE 1: reads -> QC -> alignment/filtering -> bigWigs -> peaks.
 *
 *   FASTQ -> fastp (+ FastQC) -> bowtie2 | filter | sort (one pass) -> Picard dedup (+ insert size)
 *         -> bigWig (CPM) -> TSS profile / enrichment, fingerprint
 *         -> MACS3 per sample -> FRiP
 */
workflow QC_PEAKS {

    take:
    ch_rows         // [ meta, fastq_1, fastq_2 ] one item per samplesheet row (lanes of a sample share meta.id)
    ch_fasta        // value
    ch_gtf          // value
    ch_blacklist    // value or []
    gsize           // MACS3 -g
    ch_mito         // value: mitochondrial contig name

    main:
    ch_index = Channel.empty()
    if (params.bowtie2_index) {
        ch_index = Channel.value(file(params.bowtie2_index, checkIfExists: true))
    } else {
        BOWTIE2_BUILD(ch_fasta)
        ch_index = BOWTIE2_BUILD.out.index
    }

    // ---- lanes of one sample are concatenated
    ch_lanes = ch_rows
        .groupTuple(by: 0)
        .map { id, metas, r1, r2 -> [ metas[0], r1, r2 ] }
        .branch { item ->
            multi : item[1].size() > 1
            single: true
        }
    CAT_FASTQ(ch_lanes.multi)
    ch_reads = ch_lanes.single
        .map { meta, r1, r2 -> [ meta, [ r1[0], r2[0] ] ] }
        .mix(CAT_FASTQ.out.reads)

    if (!params.skip_fastqc) { FASTQC(ch_reads) }
    FASTP(ch_reads)

    // ---- align + filter + sort in one pass, then dedup
    ALIGN_FILTER(FASTP.out.reads, ch_index, ch_blacklist, ch_mito)
    MARKDUP(ALIGN_FILTER.out.bam)

    // ---- tracks and QC (all from the filtered, deduplicated, unshifted BAM)
    BAMCOVERAGE(MARKDUP.out.bam, ch_mito)
    PLOTFINGERPRINT(
        MARKDUP.out.bam.map { it[1] }.collect(),
        MARKDUP.out.bam.map { it[2] }.collect()
    )
    GTF2TSS(ch_gtf)
    COMPUTEMATRIX(BAMCOVERAGE.out.bigwig.map { it[1] }.collect(), GTF2TSS.out.bed)
    TSS_ENRICHMENT(COMPUTEMATRIX.out.matrix)

    // ---- peaks
    MACS3(MARKDUP.out.bam, gsize)
    FRIP(MARKDUP.out.bam.join(MACS3.out.peaks))

    ch_plots = Channel.empty()
        .mix(PLOTFINGERPRINT.out.pdf, COMPUTEMATRIX.out.profile_pdf, COMPUTEMATRIX.out.heatmap_pdf)
        .mix(MARKDUP.out.insert_pdf)

    ch_mqc = Channel.empty()
        .mix(FASTP.out.json)
        .mix(ALIGN_FILTER.out.log)
        .mix(ALIGN_FILTER.out.mito)
        .mix(MARKDUP.out.metrics)
        .mix(MARKDUP.out.insert_metrics)
        .mix(MACS3.out.xls)
        .mix(FRIP.out.counts.flatten())
        .mix(FRIP.out.frip)
        .mix(PLOTFINGERPRINT.out.metrics)
        .mix(PLOTFINGERPRINT.out.counts)
        .mix(COMPUTEMATRIX.out.profile_data)
        .mix(TSS_ENRICHMENT.out.scores)
    if (!params.skip_fastqc) { ch_mqc = ch_mqc.mix(FASTQC.out.zip.flatten()) }

    emit:
    bam   = MARKDUP.out.bam       // [ meta, bam, bai ]
    peaks = MACS3.out.peaks       // [ meta, narrowPeak ]
    plots = ch_plots
    mqc   = ch_mqc
}
