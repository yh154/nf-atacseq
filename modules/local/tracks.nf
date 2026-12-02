/*
 * CPM bigWig from the filtered, deduplicated, UNSHIFTED BAM (fragment coverage: --extendReads on proper pairs).
 */
process BAMCOVERAGE {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), path(bam), path(bai)
    val mito

    output:
    tuple val(meta), path("${meta.id}.${params.bigwig_bin_size}bp_cpm.bigWig"), emit: bigwig

    script:
    """
    bamCoverage --bam ${bam} --outFileName ${meta.id}.${params.bigwig_bin_size}bp_cpm.bigWig \\
        --binSize ${params.bigwig_bin_size} --normalizeUsing CPM --extendReads \\
        --ignoreForNormalization ${mito} \\
        --numberOfProcessors ${task.cpus}
    """
}

process PLOTFINGERPRINT {
    label 'process_medium'

    input:
    path bams
    path bais

    output:
    path "fingerprint.qcmetrics.txt", emit: metrics
    path "fingerprint.rawcounts.txt", emit: counts
    path "fingerprint.pdf",           emit: pdf

    script:
    def bam_list = bams instanceof Collection ? bams : [bams]
    def labels   = bam_list.collect { it.name - '.bam' }.join(' ')
    """
    plotFingerprint --bamfiles ${bam_list.join(' ')} --labels ${labels} \\
        --outQualityMetrics fingerprint.qcmetrics.txt \\
        --outRawCounts fingerprint.rawcounts.txt \\
        --plotFile fingerprint.pdf \\
        --plotFileFormat pdf --skipZeros --numberOfProcessors ${task.cpus}
    """
}

process GTF2TSS {
    label 'process_single'

    input:
    path gtf

    output:
    path "tss.bed", emit: bed

    script:
    """
    ( case ${gtf} in *.gz) gzip -cd ${gtf} ;; *) cat ${gtf} ;; esac ) \\
        | awk -F'\\t' 'BEGIN{OFS="\\t"} \$3=="transcript" { if (match(\$9, /gene_id "[^"]+"/)) { g=substr(\$9, RSTART+9, RLENGTH-10); tss=(\$7=="+") ? \$4-1 : \$5; print \$1, tss, tss+1, g, 0, \$7 } }' \\
        | sort -k1,1 -k2,2n -u > tss.bed
    [ -s tss.bed ] || { echo "No transcript features with gene_id found in ${gtf}" >&2; exit 1; }
    """
}

process COMPUTEMATRIX {
    label 'process_medium'

    input:
    path bigwigs
    path tss_bed

    output:
    path "tss_matrix.gz",       emit: matrix
    path "tss_profile.tab",     emit: profile_data
    path "tss_profile.pdf",     emit: profile_pdf
    path "tss_heatmap.pdf",     emit: heatmap_pdf

    script:
    """
    BWS=\$(ls *.bigWig | tr '\\n' ' ')
    LABELS=\$(for f in \$BWS; do basename \$f .${params.bigwig_bin_size}bp_cpm.bigWig; done | tr '\\n' ' ')

    computeMatrix reference-point --referencePoint TSS -b 2000 -a 2000 --binSize 10 \\
        -R ${tss_bed} -S \$BWS --samplesLabel \$LABELS \\
        --skipZeros -o tss_matrix.gz -p ${task.cpus}

    plotProfile -m tss_matrix.gz -out tss_profile.pdf --outFileNameData tss_profile.tab \\
        --perGroup --refPointLabel TSS --plotFileFormat pdf
    plotHeatmap -m tss_matrix.gz -out tss_heatmap.pdf --refPointLabel TSS --plotFileFormat pdf
    """
}

process TSS_ENRICHMENT {
    label 'process_single'

    input:
    path matrix

    output:
    path "tss_enrichment_mqc.tsv", emit: scores

    script:
    """
    tss_enrichment.py ${matrix} tss_enrichment_mqc.tsv
    """
}
