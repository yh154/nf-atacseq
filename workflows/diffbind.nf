include { DIFFBIND                                          } from '../modules/local/diffbind'
include { BUILD_TXDB; ANNOTATE_PEAKS; FORMAT_CONSENSUS     } from '../modules/local/annotate'
include { HOMER                                             } from '../modules/local/motif'
include { PLOT_PEAK_ANNOTATION; ENRICH_PEAKS; PLOT_MOTIFS   } from '../modules/local/plots'
include { MERGE_BAMS; ATACORRECT; FOOTPRINTSCORES; BINDETECT; PLOT_FOOTPRINTS } from '../modules/local/footprint'

/*
 * MODULE 2: consensus peaks + differential accessibility, and everything that hangs off the consensus set.
 *
 *   DiffBind (consensus, one count + normalise pass, one analysis per contrast)
 *     -> ChIPseeker annotation (every site annotated once, joined to all contrast tables), consensus table
 *     -> annotation plots, gene-set enrichment (optional)
 *     -> HOMER motifs (optional), TOBIAS footprinting (optional)
 * Only samples of replicate-eligible conditions and contrasts between eligible conditions are passed in.
 */
workflow DIFFBIND_MODULE {

    take:
    ch_samples      // [ meta, bam, bai, narrowPeak ]  (eligible samples only)
    ch_all_bams     // [ meta, bam, bai ]  every sample (footprinting also covers conditions without replicates)
    ch_contrasts    // value: contrasts_used.csv
    ch_contrast_def // [ name, numerator, denominator ]
    ch_gtf          // value
    ch_fasta        // value
    ch_blacklist    // value or []
    genome          // string label
    use_block       // boolean

    main:
    // ---- DiffBind (the sheet uses the names the files have inside the task directory)
    ch_sheet = ch_samples
        .collectFile(name: 'diffbind_samplesheet.csv', newLine: true, sort: 'index',
                     seed: 'SampleID,Condition,Replicate,bamReads,Peaks,PeakCaller,Factor\n') { meta, bam, _bai, peaks ->
            "${meta.id},${meta.condition},${meta.replicate},${bam.name},${peaks.name},narrow,${meta.batch ?: 'NA'}"
        }
        .first()

    DIFFBIND(
        ch_sheet,
        ch_samples.map { it[1] }.collect(),
        ch_samples.map { it[2] }.collect(),
        ch_samples.map { it[3] }.collect(),
        ch_contrasts,
        genome,
        use_block
    )

    // ---- annotation: the sites are identical in every contrast table, so ONE task annotates them once for all contrasts
    BUILD_TXDB(ch_gtf)
    ANNOTATE_PEAKS(DIFFBIND.out.results.collect(), ch_gtf, BUILD_TXDB.out.txdb)

    ch_annotated = ANNOTATE_PEAKS.out.annotated
        .flatten()
        .map { f -> [ f.name - '.diffbind_results.annotated.csv', f ] }

    ch_site_annot = ch_annotated.map { _contrast, f -> f }.first()
    FORMAT_CONSENSUS(ch_site_annot, DIFFBIND.out.sites)

    PLOT_PEAK_ANNOTATION(
        ch_annotated.map { contrast, f -> [ contrast, "diffbind/${contrast}", 'diff', f ] }
            .mix(ch_site_annot.map { f -> [ 'consensus', 'diffbind', 'consensus', f ] })
    )

    ch_plots = DIFFBIND.out.pdf.flatten().mix(PLOT_PEAK_ANNOTATION.out.plots.flatten())

    if (params.enrich_gmt) {
        ENRICH_PEAKS(ch_annotated, Channel.value(file(params.enrich_gmt, checkIfExists: true)))
        ch_plots = ch_plots.mix(ENRICH_PEAKS.out.results.flatten())
    }

    // ---- HOMER: up / down peaks per contrast (own background) + consensus set (HOMER-generated background)
    if (!params.skip_motif) {
        ch_up     = DIFFBIND.out.up.flatten().map     { f -> [ f.parent.name, 'up',   f ] }
        ch_down   = DIFFBIND.out.down.flatten().map   { f -> [ f.parent.name, 'down', f ] }
        ch_tested = DIFFBIND.out.tested.flatten().map { f -> [ f.parent.name, f ] }

        HOMER(
            ch_up.mix(ch_down).combine(ch_tested, by: 0)
                .mix(DIFFBIND.out.consensus.map { bed -> [ 'consensus', 'all', bed, [] ] }),
            ch_fasta
        )
        PLOT_MOTIFS(HOMER.out.known.groupTuple(by: 0))
        ch_plots = ch_plots.mix(PLOT_MOTIFS.out.plots.flatten())
    }

    // ---- TOBIAS: per-condition merged BAM -> ATACorrect -> FootprintScores; BINDetect per contrast with --motif_db
    if (!params.skip_footprinting) {
        ch_by_cond = ch_all_bams
            .map { meta, bam, bai -> [ meta.condition, bam, bai ] }
            .groupTuple(by: 0)

        MERGE_BAMS(ch_by_cond)
        ATACORRECT(MERGE_BAMS.out.bam, ch_fasta, DIFFBIND.out.consensus, ch_blacklist)
        FOOTPRINTSCORES(ATACORRECT.out.corrected, DIFFBIND.out.consensus)

        if (params.motif_db) {
            ch_motif_db = Channel.value(file(params.motif_db, checkIfExists: true))
            BINDETECT(ch_contrast_def.combine(FOOTPRINTSCORES.out.footprints.collect().map { [it] }), ch_motif_db, ch_fasta, DIFFBIND.out.consensus)
            PLOT_FOOTPRINTS(BINDETECT.out.dir, ATACORRECT.out.corrected.map { it[1] }.collect())
            ch_plots = ch_plots.mix(PLOT_FOOTPRINTS.out.plots.flatten())
        } else {
            log.warn "Footprinting: --motif_db not set, running ATACorrect + FootprintScores only (BINDetect skipped)"
        }
    }

    emit:
    annotated = ch_annotated      // [ contrast, annotated.csv ]
    consensus = DIFFBIND.out.consensus.first()   // value: consensus.bed
    plots     = ch_plots
    mqc       = DIFFBIND.out.mqc
}
