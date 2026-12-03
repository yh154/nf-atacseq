#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { QC_PEAKS       } from './workflows/qc_peaks'
include { CHECK_REFERENCES } from './modules/local/check'
include { DIFFBIND_MODULE } from './workflows/diffbind'
include { RNASEQ_MODULE  } from './workflows/rnaseq'
include { COLLECT_PLOTS as PLOTS_M1 ; COLLECT_PLOTS as PLOTS_M2 ; COLLECT_PLOTS as PLOTS_M3 } from './modules/local/plots'
include { MULTIQC as MQC_M1 ; MULTIQC as MQC_M2 ; MULTIQC as MQC_M3                              } from './modules/local/multiqc'

/*
 * Three modules, run together (default) or one at a time on the results of the earlier ones:
 *
 *   1  qc_peaks  FASTQ -> QC -> alignment -> bigWigs -> MACS3 peaks
 *   2  diffbind  consensus peaks -> DiffBind -> annotation, enrichment, motifs, footprinting
 *   3  rnaseq    ATAC vs RNA-seq integration (needs --rnaseq_de)
 *
 *   --modules all                 1 + 2 (+ 3 when --rnaseq_de is given)          [default]
 *   --modules qc_peaks            only module 1
 *   --modules diffbind            only module 2, reads align/filtered/ and peaks/ from --outdir
 *   --modules rnaseq              only module 3, reads diffbind/ from --outdir (or --diffbind_dir)
 *   --modules diffbind,rnaseq     any comma-separated combination
 *
 * After every module its plots are added to plot/plot_<DDMMYY>.pdf and MultiQC is re-rendered with that module's summary added.
 */
workflow {

    // ------------------------------------------------------------------ which modules
    def tags = [ qc_peaks: '1_qc_peaks', diffbind: '2_diffbind', rnaseq: '3_rnaseq' ]
    def requested = params.modules.toString().tokenize(',').collect { it.trim() }
    def mods = requested == ['all'] ? ['qc_peaks', 'diffbind'] + (params.rnaseq_de ? ['rnaseq'] : []) : requested
    def unknown = mods.findAll { !(it in tags.keySet()) }
    if (unknown) { error "Unknown --modules value(s): ${unknown.join(', ')} (use all, qc_peaks, diffbind, rnaseq)" }

    def run1 = 'qc_peaks' in mods
    def run2 = 'diffbind' in mods
    def run3 = 'rnaseq'   in mods

    // ------------------------------------------------------------------ parameter checks
    if (run1 || run2) {
        if (!params.input)  { error "Please provide a samplesheet with --input" }
        if (!params.gfasta) { error "Please provide --gfasta" }
    }
    if (!params.gtf) { error "Please provide --gtf" }
    if (run3 && !params.rnaseq_de) { error "Module 'rnaseq' needs --rnaseq_de" }
    if (run1 && !params.blacklist) { log.warn "No --blacklist given: blacklisted regions will not be removed" }

    // ------------------------------------------------------------------ design: samples, eligible conditions, contrasts
    def rows = []
    def design = [ contrasts: [], eligible: [], dropped: [], skipped: [], counts: [:] ]
    if (run1 || run2) {
        rows = AtacUtils.validateSamplesheet(
            file(params.input, checkIfExists: true).splitCsv(header: true, strip: true, quote: '"'))
        def userContrasts = params.contrast ?
            file(params.contrast, checkIfExists: true).splitCsv(header: true, strip: true, quote: '"') : null
        design = AtacUtils.design(rows, userContrasts)

        if (params.diffbind_block) {
            if (params.diffbind_block != 'batch') { error "--diffbind_block only supports 'batch'" }
            if (!rows.any { it.batch })           { error "--diffbind_block batch needs a 'batch' column in the samplesheet" }
        }
        log.info "Conditions (samples): " + design.counts.collect { k, v -> "${k}=${v}" }.join(', ')
        if (design.dropped) {
            log.warn "Conditions with < 2 replicates are excluded from DiffBind: ${design.dropped.join(', ')}"
        }
        design.skipped.each { log.warn "Contrast skipped: ${it}" }
        if (!design.contrasts && (run2 || run3)) {
            if (requested != ['all']) { error "No contrasts to run: modules 'diffbind'/'rnaseq' need >= 2 replicates per condition or a valid --contrast" }
            log.warn "No contrasts to run: modules diffbind and rnaseq are skipped"
            run2 = false
            run3 = false
        } else if (design.contrasts) {
            log.info "Contrasts: " + design.contrasts.collect { it.name }.join(', ')
        }
    }
    log.info "Modules: " + [run1 ? 'qc_peaks' : null, run2 ? 'diffbind' : null, run3 ? 'rnaseq' : null].findAll { it }.join(" -> ")

    // ------------------------------------------------------------------ references
    ch_gtf       = Channel.value(file(params.gtf, checkIfExists: true))
    ch_fasta     = params.gfasta ? Channel.value(file(params.gfasta, checkIfExists: true)) : Channel.empty()
    ch_blacklist_raw = params.blacklist ? Channel.value(file(params.blacklist, checkIfExists: true)) : []
    ch_blacklist = ch_blacklist_raw      // replaced by the contig-renamed blacklist below when the reference check runs
    ch_mqc_cfg   = Channel.value(file(params.multiqc_config, checkIfExists: true))

    // ------------------------------------------------------------------ results of modules that do NOT run now are picked up from --outdir
    def pending = tags.findAll { k, v -> !(k in [run1 ? 'qc_peaks' : null, run2 ? 'diffbind' : null, run3 ? 'rnaseq' : null]) }
    def disk_parts = pending.collect { k, v -> file("${params.outdir}/plot/parts/${v}.pdf") }.findAll { it.exists() }
    def disk_mqc   = pending.collect { k, v -> file("${params.outdir}/multiqc/inputs/${v}.tar.gz") }.findAll { it.exists() }
    ch_parts = Channel.fromList(disk_parts)      // plot parts of the other modules (grows as modules finish)
    ch_mqc   = Channel.fromList(disk_mqc)        // MultiQC inputs of the other modules

    // contig names of FASTA / GTF / blacklist must agree; the mitochondrial contig is checked or auto-detected
    ch_mito = Channel.empty()
    if (run1 || run2) {
        CHECK_REFERENCES(ch_fasta, ch_gtf, ch_blacklist_raw, params.mito_name ?: '')
        CHECK_REFERENCES.out.warnings.map { it.text.trim() }.filter { it }.subscribe { log.warn "Reference check: ${it}" }
        ch_mito = CHECK_REFERENCES.out.mito.map { it.trim() }
        if (params.blacklist) { ch_blacklist = CHECK_REFERENCES.out.blacklist }
        if (!params.mito_name) { ch_mito.subscribe { log.info "Mitochondrial contig (auto-detected): ${it}" } }
    }

    ch_bam       = Channel.empty()
    ch_peaks     = Channel.empty()
    ch_annotated = Channel.empty()
    ch_consensus = Channel.empty()

    // ================================================================== MODULE 1: QC / mapping / peak calling
    if (run1) {
        def gsize = AtacUtils.macsGenomeSize(params.effective_genome_size?.toString(), params.genome)
        ch_rows = Channel.fromList(rows)
            .map { r ->
                def meta = [id: r.sample, condition: r.condition, replicate: r.replicate, batch: r.batch]
                [ meta.id, meta, file(r.fastq_1, checkIfExists: true), file(r.fastq_2, checkIfExists: true) ]
            }
        QC_PEAKS(ch_rows, ch_fasta, ch_gtf, ch_blacklist, gsize, ch_mito)
        ch_bam   = QC_PEAKS.out.bam
        ch_peaks = QC_PEAKS.out.peaks

        PLOTS_M1('1_qc_peaks', QC_PEAKS.out.plots.collect(), ch_parts.collect().ifEmpty([]))
        MQC_M1('1_qc_peaks', QC_PEAKS.out.mqc.collect(), ch_mqc.collect().ifEmpty([]), ch_mqc_cfg)
        ch_parts = ch_parts.mix(PLOTS_M1.out.part)
        ch_mqc   = ch_mqc.mix(MQC_M1.out.archive)
    }

    // ================================================================== MODULE 2: DiffBind
    if (run2) {
        if (!run1) {
            // alignments and peaks of an earlier run
            def uniq = rows.unique(false) { it.sample }
            ch_bam = Channel.fromList(uniq).map { r ->
                def f = "${params.outdir}/align/filtered/${r.sample}.bam"
                [ [id: r.sample, condition: r.condition, replicate: r.replicate, batch: r.batch], file(f, checkIfExists: true), file("${f}.bai", checkIfExists: true) ]
            }
            ch_peaks = Channel.fromList(uniq).map { r ->
                [ [id: r.sample, condition: r.condition, replicate: r.replicate, batch: r.batch], file("${params.outdir}/peaks/${r.sample}_peaks.narrowPeak", checkIfExists: true) ]
            }
        }
        def eligible = design.eligible
        ch_diff_samples = ch_bam.join(ch_peaks)
            .filter { meta, _bam, _bai, _peaks -> meta.condition in eligible }

        ch_contrasts_csv = Channel.fromList(design.contrasts)
            .collectFile(name: 'contrasts_used.csv', newLine: true, sort: 'index',
                         seed: 'name,factor,numerator,denominator\n') { c ->
                "${c.name},${c.factor},${c.numerator},${c.denominator}"
            }
            .first()
        if (design.dropped) {
            Channel.fromList(design.dropped)
                .collectFile(name: 'dropped_conditions.txt', newLine: true, storeDir: "${params.outdir}/diffbind")
        }

        DIFFBIND_MODULE(
            ch_diff_samples,
            ch_bam,
            ch_contrasts_csv,
            Channel.fromList(design.contrasts.collect { [ it.name, it.numerator, it.denominator ] }),
            ch_gtf,
            ch_fasta,
            ch_blacklist,
            params.genome ?: '',
            params.diffbind_block == 'batch'
        )
        ch_annotated = DIFFBIND_MODULE.out.annotated
        ch_consensus = DIFFBIND_MODULE.out.consensus

        PLOTS_M2('2_diffbind', DIFFBIND_MODULE.out.plots.collect(), ch_parts.collect().ifEmpty([]))
        MQC_M2('2_diffbind', DIFFBIND_MODULE.out.mqc.collect(), ch_mqc.collect().ifEmpty([]), ch_mqc_cfg)
        ch_parts = ch_parts.mix(PLOTS_M2.out.part)
        ch_mqc   = ch_mqc.mix(MQC_M2.out.archive)
    }

    // ================================================================== MODULE 3: RNA-seq integration
    if (run3) {
        def atac_genome = params.genome ?: ''
        def contrast_defs = design.contrasts
        if (!run2) {
            // annotated DiffBind tables of an earlier run
            def dir = params.diffbind_dir ?: "${params.outdir}/diffbind"
            def info = file("${dir}/run_info.csv")
            def used = file("${dir}/contrasts_used.csv")
            if (used.exists()) {
                contrast_defs = used.splitCsv(header: true, strip: true, quote: '"').findAll { it.name }.collect { [ name: it.name, numerator: it.numerator, denominator: it.denominator ] }
            }
            if (info.exists()) { atac_genome = info.splitCsv(header: true, strip: true, quote: '"')[0].genome ?: atac_genome }
            ch_annotated = Channel
                .fromPath("${dir}/*/*.diffbind_results.annotated.csv", checkIfExists: true)
                .map { f -> [ f.name - '.diffbind_results.annotated.csv', f ] }
            // the ATAC consensus peak list of that run: only its sites are integrated
            ch_consensus = Channel.value(file("${dir}/consensus.bed", checkIfExists: true))
            if (params.contrast) {
                def wanted = file(params.contrast, checkIfExists: true).splitCsv(header: true, strip: true, quote: '"').collect { it.name }
                ch_annotated = ch_annotated.filter { contrast, _f -> contrast in wanted }
            }
        }

        RNASEQ_MODULE(ch_annotated, ch_consensus, ch_gtf, atac_genome, contrast_defs)

        PLOTS_M3('3_rnaseq', RNASEQ_MODULE.out.plots.collect(), ch_parts.collect().ifEmpty([]))
        MQC_M3('3_rnaseq', RNASEQ_MODULE.out.mqc.collect(), ch_mqc.collect().ifEmpty([]), ch_mqc_cfg)
    }
}
