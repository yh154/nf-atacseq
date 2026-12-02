/*
 * Integrate one contrast's annotated DiffBind table with a user-supplied RNA-seq DE table.
 * The same process serves the inline run and the standalone --diffbind_dir run.
 */
process INTEGRATE_RNASEQ {
    tag "$contrast"
    label 'process_low'

    input:
    tuple val(contrast), path(atac), path(rnaseq)
    path consensus
    path gtf
    val atac_genome

    output:
    path "rnaseq_integration/${contrast}/**", type: 'file', emit: results
    path "${contrast}.rnaseq_integration_mqc.tsv", emit: mqc   // MultiQC row: concordant / discordant genes, Spearman rho

    script:
    """
    integrate_rnaseq.R \\
        --contrast ${contrast} \\
        --atac ${atac} \\
        --consensus ${consensus} \\
        --rnaseq ${rnaseq} \\
        --gtf ${gtf} \\
        --atac_genome '${atac_genome ?: ''}' \\
        --rnaseq_genome '${params.rnaseq_genome ?: atac_genome ?: ''}' \\
        --id_type ${params.rnaseq_id_type} \\
        --atac_fdr ${params.diffbind_fdr} \\
        --rna_padj ${params.rnaseq_padj} \\
        --min_overlap ${params.min_gene_overlap} \\
        --max_tss_distance ${params.max_tss_distance} \\
        --outdir rnaseq_integration/${contrast}

    d=rnaseq_integration/${contrast}
    c() { awk -F'\\t' -v k="\$1" '\$1==k {print \$2}' \$d/${contrast}.concordance.tsv; }
    rho=\$(awk -F'\\t' '\$1=="all_matched_genes" {printf "%.3f", \$3}' \$d/${contrast}.correlation.tsv)
    {
      printf '# id: "rnaseq_integration"\\n# section_name: "ATAC vs RNA-seq integration"\\n'
      printf '# description: "Genes by ATAC / RNA-seq agreement (gene level); Spearman rho of log2FC over all matched genes"\\n# plot_type: "table"\\n'
      printf 'Contrast\\tConcordant_up\\tConcordant_down\\tATACup_RNAdown\\tATACdown_RNAup\\tSpearman_rho\\n'
      printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' ${contrast} "\$(c concordant_up)" "\$(c concordant_down)" "\$(c atac_up_rna_down)" "\$(c atac_down_rna_up)" "\$rho"
    } > ${contrast}.rnaseq_integration_mqc.tsv
    """
}
