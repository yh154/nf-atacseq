/*
 * One DiffBind run for all contrasts: DiffBind builds the consensus (peaks called in >= diffbind_min_overlap samples), counts once, normalises once, then one analysis per contrast.
 * Outputs diffbind/<contrast>/<contrast>.{diffbind_results.tsv,up.bed,down.bed,tested.bed,...}
 */
process DIFFBIND {
    label 'process_high'

    input:
    path samplesheet
    path bams
    path bais
    path peaks
    path contrasts
    val genome
    val use_block

    output:
    path "diffbind/*/*.diffbind_results.tsv", emit: results
    path "diffbind/*/*.up.bed",               emit: up
    path "diffbind/*/*.down.bed",             emit: down
    path "diffbind/*/*.tested.bed",           emit: tested
    path "diffbind/run_info.csv",             emit: run_info
    path "diffbind/consensus_sites.tsv",      emit: sites
    path "diffbind/consensus.bed",            emit: consensus
    path "diffbind_summary_mqc.tsv",          emit: mqc        // MultiQC table: sites tested / up / down per contrast
    path "diffbind/**.pdf", optional: true,   emit: pdf
    path "diffbind/**", type: 'file',         emit: all   // declared so that publishDir copies every file (DBA.rds, consensus.saf, ...)

    script:
    """
    mkdir -p diffbind
    diffbind.R \\
        --samplesheet ${samplesheet} \\
        --contrasts ${contrasts} \\
        --min_overlap ${params.diffbind_min_overlap} \\
        --outdir diffbind \\
        --method ${params.diffbind_method} \\
        --fdr ${params.diffbind_fdr} \\
        --lfc ${params.diffbind_lfc} \\
        --summits ${params.diffbind_summits} \\
        --norm ${params.diffbind_norm} \\
        --block ${use_block} \\
        --cpus ${task.cpus} \\
        --genome '${genome ?: ''}' \\
        --gtf '${params.gtf ? file(params.gtf).name : ''}'
    cp ${contrasts} diffbind/contrasts_used.csv

    # MultiQC summary: consensus size + tested / significant sites per contrast (same cutoffs as diffbind.R)
    N=\$(wc -l < diffbind/consensus.bed)
    {
      printf '# id: "diffbind_summary"\\n# section_name: "DiffBind: differential accessibility"\\n'
      printf '# description: "Consensus sites (peak in >= ${params.diffbind_min_overlap} samples) and significant sites per contrast (FDR < ${params.diffbind_fdr}, |log2FC| >= ${params.diffbind_lfc})"\\n# plot_type: "table"\\n'
      printf 'Contrast\\tConsensus_sites\\tTested\\tUp\\tDown\\n'
      for f in diffbind/*/*.diffbind_results.tsv; do
        c=\$(basename "\$f" .diffbind_results.tsv)
        awk -F'\\t' -v c="\$c" -v n="\$N" -v fdr=${params.diffbind_fdr} -v lfc=${params.diffbind_lfc} 'NR==1 {for (i=1;i<=NF;i++) {if (\$i=="FDR") q=i; if (\$i=="Fold") l=i}; next}
            {t++; if (\$q!="NA" && \$q<fdr && (\$l>=lfc || -\$l>=lfc)) {if (\$l>0) u++; else d++}}
            END {printf "%s\\t%d\\t%d\\t%d\\t%d\\n", c, n, t, u, d}' "\$f"
      done
    } > diffbind_summary_mqc.tsv
    """
}
