/*
 * TxDb (SQLite) from the GTF. Separate process because makeTxDbFromGFF() needs txdbmaker (BioC >= 3.19),
 * which the ChIPseeker image does not ship.
 */
process BUILD_TXDB {
    label 'process_single'

    input:
    path gtf

    output:
    path "txdb.sqlite", emit: txdb

    script:
    """
    Rscript -e 'suppressMessages({library(txdbmaker); library(AnnotationDbi)}); saveDb(makeTxDbFromGFF("${gtf}", format = "gtf"), "txdb.sqlite")'
    """
}

/*
 * Consensus table in the layout of diffbind_consensus_sites_example.csv: DiffBind statistics, normalised counts, called
 * flags plus the annotation columns. Published as diffbind/consensus.annotated.csv.
 */
process FORMAT_CONSENSUS {
    label 'process_single'

    input:
    path annotated
    path sites

    output:
    path "consensus_table.csv", emit: table

    script:
    """
    format_consensus.R --annotated ${annotated} --sites ${sites} --out consensus_table.csv
    """
}

/*
 * ChIPseeker annotation of one peak table (BED, or TSV with Chr/Start/End columns); one task per DiffBind result table,
 * so contrasts are annotated in parallel (the R code is single-threaded).
 * Adds: gene_id, gene_id_nover (Ensembl version stripped; the primary key), gene_name, gene_biotype,
 *       distanceToTSS, annotation, gene_strand.
 */
process ANNOTATE_PEAKS {
    label 'process_low'

    input:
    path inputs
    path gtf
    path txdb

    output:
    path "*.annotated.tsv", emit: annotated

    script:
    def files = (inputs instanceof Collection ? inputs : [inputs]).collect { it.name }.join(',')
    """
    annotate_peaks.R --gtf ${gtf} --txdb ${txdb} --inputs ${files} --tss_region ${params.anno_tss_region}
    """
}
