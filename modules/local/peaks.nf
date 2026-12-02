process MACS3 {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), path(bam), path(bai)
    val gsize

    output:
    tuple val(meta), path("${meta.id}_peaks.narrowPeak"), emit: peaks
    path "${meta.id}_peaks.xls", emit: xls
    path "${meta.id}_summits.bed", emit: summits
    path "${meta.id}.macs3.log", emit: log

    script:
    """
    macs3 callpeak \\
        -t ${bam} -f BAMPE -g ${gsize} \\
        -n ${meta.id} --outdir . \\
        -q ${params.macs_qvalue} \\
        --nomodel --keep-dup all \\
        2> ${meta.id}.macs3.log
    """
}

/*
 * FRiP: fraction of fragments falling inside the sample's own MACS3 peaks.
 */
process FRIP {
    tag "$meta.id"
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(bai), path(peaks)

    output:
    path "${meta.id}.peaks.featureCounts.txt*", emit: counts
    path "${meta.id}.FRiP_mqc.tsv",             emit: frip

    script:
    """
    awk 'BEGIN{OFS="\\t"; print "GeneID","Chr","Start","End","Strand"} {print \$4, \$1, \$2+1, \$3, "."}' ${peaks} > peaks.saf

    featureCounts -T ${task.cpus} -p --countReadPairs -a peaks.saf -F SAF \\
        -o ${meta.id}.peaks.featureCounts.txt ${bam}

    FRIP=\$(awk 'NR>1 {t+=\$2; if (\$1=="Assigned") a=\$2} END {if (t>0) printf "%.4f", a/t; else print "NA"}' ${meta.id}.peaks.featureCounts.txt.summary)

    printf "# id: 'frip'\\n# section_name: 'FRiP score'\\n# description: 'Fraction of fragments in each sample own MACS3 peaks'\\n# plot_type: 'bargraph'\\nSample\\tFRiP\\n%s\\t%s\\n" "${meta.id}" "\$FRIP" > ${meta.id}.FRiP_mqc.tsv
    """
}
