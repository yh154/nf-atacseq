/*
 * Report figures built from annotated peak tables, HOMER results and gene sets.
 * Every process writes into a relative sub-directory that is also its publish location under --outdir,
 * e.g. diffbind/<contrast>/ or motifs/<prefix>/ (see conf/modules.config).
 */

// Pie chart of genomic features + distance-to-TSS histogram.
// mode 'consensus': one group; mode 'diff': up / down / all tested (DiffBind annotated table).
process PLOT_PEAK_ANNOTATION {
    tag "$label"
    label 'process_single'

    input:
    tuple val(label), val(subdir), val(mode), path(annotated)

    output:
    path "${subdir}/*", emit: plots

    script:
    """
    mkdir -p ${subdir}
    plot_peak_annotation.R \\
        --input ${annotated} \\
        --label ${label} \\
        --mode ${mode} \\
        --fdr ${params.diffbind_fdr} \\
        --lfc ${params.diffbind_lfc} \\
        --max_dist ${params.max_tss_distance} \\
        --outdir ${subdir}
    """
}

// Over-representation of gene sets (GMT) among genes linked to up / down peaks.
process ENRICH_PEAKS {
    tag "$contrast"
    label 'process_single'

    input:
    tuple val(contrast), path(annotated)
    path gmt

    output:
    path "diffbind/${contrast}/clusterProfiler_ORA/*", optional: true, emit: results

    script:
    """
    mkdir -p diffbind/${contrast}/clusterProfiler_ORA
    enrich_peaks.R \\
        --input ${annotated} \\
        --contrast ${contrast} \\
        --gmt ${gmt} \\
        --id_col ${params.enrich_gene_id} \\
        --fdr ${params.diffbind_fdr} \\
        --lfc ${params.diffbind_lfc} \\
        --max_dist ${params.max_tss_distance} \\
        --padj ${params.enrich_padj} \\
        --min_genes ${params.min_genes_enrich} \\
        --outdir diffbind/${contrast}/clusterProfiler_ORA
    """
}

// Dot plot of HOMER known-motif enrichment (files named <prefix>.<direction>.knownResults.txt).
process PLOT_MOTIFS {
    tag "$prefix"
    label 'process_single'

    input:
    tuple val(prefix), path(known)

    output:
    path "motifs/${prefix}/*", optional: true, emit: plots

    script:
    def files = (known instanceof Collection ? known : [known]).collect { it.name }.join(',')
    """
    mkdir -p motifs/${prefix}
    plot_motifs.R --prefix ${prefix} --inputs ${files} --top ${params.top_motifs} --outdir motifs/${prefix}
    """
}

/*
 * Plots of one module -> plot/parts/<module>.pdf, then ALL parts (this module + the parts of the other modules, from this run
 * or from an earlier run in --outdir) are appended in module order into plot/plot_<DDMMYY>.pdf.
 * Re-running a module replaces only its own part, so the final PDF never holds duplicate pages.
 * The individual PDFs stay next to their tables in deeptools/, diffbind/, motifs/, footprinting/, rnaseq_integration/.
 */
process COLLECT_PLOTS {
    tag "$module"
    label 'process_single'

    input:
    val module                              // 1_qc_peaks | 2_diffbind | 3_rnaseq (the prefix fixes the page order)
    path pdfs, stageAs: 'pdfs/?/*'
    path prior, stageAs: 'prior/*'          // parts of the other modules (may be empty)

    output:
    path "plot/parts/${module}.pdf", emit: part
    path "plot/plot_*.pdf",          emit: pdf

    script:
    def stamp = new Date().format('ddMMyy')
    """
    mkdir -p plot/parts
    collect_plots.py --output plot/parts/${module}.pdf pdfs
    collect_plots.py --merge --output plot/plot_${stamp}.pdf \$(ls prior/*.pdf 2>/dev/null) plot/parts/${module}.pdf
    """
}
