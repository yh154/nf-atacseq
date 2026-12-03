include { INTEGRATE_RNASEQ } from '../modules/local/rnaseq'

/*
 * MODULE 3: integrate the annotated DiffBind tables with RNA-seq DE tables, one table per contrast.
 * Runs inline after module 2 or on its own on a previous run (--modules rnaseq).
 *
 * --rnaseq_de is a CSV, a folder of CSVs, a glob ('diffexp/Deseq2_res_*.csv') or a comma-separated list of these.
 * Each table needs gene (or gene_id), log2FoldChange and padj. A `contrast` column is optional: without it the table holds one
 * contrast and the file name says which (AtacUtils.matchRnaTables).
 */
workflow RNASEQ_MODULE {

    take:
    ch_annotated    // [ contrast, annotated DiffBind CSV ]
    ch_consensus    // value: diffbind/consensus.bed, the ATAC consensus peak list (only these sites are integrated)
    ch_gtf          // value
    atac_genome     // string label of the genome used for the ATAC-seq
    contrast_defs   // list of [name:, numerator:, denominator:]

    main:
    if (!params.rnaseq_genome && atac_genome) {
        log.info "RNA-seq integration: --rnaseq_genome not set, assuming the RNA-seq data uses the ATAC-seq genome (${atac_genome})"
    }

    // ---- the RNA-seq tables
    def rna_files = []
    params.rnaseq_de.toString().tokenize(',').each { item ->
        files(item.trim(), checkIfExists: true).each { f ->
            if (f.isDirectory()) { rna_files.addAll(files("${f}/*.csv", checkIfExists: true)) }
            else                 { rna_files << f }
        }
    }
    rna_files = rna_files.unique().sort { it.name }

    def tables = rna_files.collect { f ->
        def header  = f.splitCsv(header: true, strip: true, quote: '"', limit: 1)
        def cols    = header ? header[0].keySet() : []
        def missing = ['log2FoldChange', 'padj'].findAll { !(it in cols) }
        if (!('gene' in cols) && !('gene_id' in cols)) { missing << 'gene (or gene_id)' }
        if (missing) {
            error "${f.name}: an RNA-seq table needs the columns gene (or gene_id), log2FoldChange, padj and optionally contrast (missing: ${missing.join(', ')}; found: ${cols.join(', ')})"
        }
        [ name: f.name, stem: f.name.replaceFirst(/\.csv$/, ''),
          contrasts: ('contrast' in cols) ? f.splitCsv(header: true, strip: true, quote: '"').collect { it.contrast }.unique() : null ]
    }
    def defs = contrast_defs.collectEntries { d -> [ (d.name): d ] }

    // ---- one table per contrast
    ch_selected = ch_annotated.toList().flatMap { items ->
        def names = items.collect { it[0] }
        def atac  = items.collectEntries { [ (it[0]): it[1] ] }
        def m = AtacUtils.matchRnaTables(names, defs, tables)
        m.warnings.each { log.warn "RNA-seq integration: ${it}" }
        m.pairs.collect { c, i -> [ c, atac[c], rna_files[i] ] }
    }

    INTEGRATE_RNASEQ(
        ch_selected,
        ch_consensus,
        ch_gtf,
        atac_genome
    )

    emit:
    plots = INTEGRATE_RNASEQ.out.results.flatten().filter { it.name.endsWith('.pdf') }
    mqc   = INTEGRATE_RNASEQ.out.mqc
}
