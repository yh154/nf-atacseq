/*
 * TOBIAS footprinting. ATACorrect applies the Tn5 +4/-5 shift itself, so it takes the filtered (unshifted) BAMs.
 */
process MERGE_BAMS {
    tag "$condition"
    label 'process_medium'

    input:
    tuple val(condition), path(bams), path(bais)

    output:
    tuple val(condition), path("${condition}.merged.bam"), path("${condition}.merged.bam.bai"), emit: bam

    script:
    def bam_list = bams instanceof Collection ? bams : [bams]
    """
    python -c "import pysam; pysam.merge('-f', '-@', '${task.cpus}', '${condition}.merged.bam', *'${bam_list.join(' ')}'.split()); pysam.index('${condition}.merged.bam')"
    """
}

process ATACORRECT {
    tag "$condition"
    label 'process_high'

    input:
    tuple val(condition), path(bam), path(bai)
    path fasta
    path peaks
    path blacklist

    output:
    tuple val(condition), path("atacorrect/${condition}_corrected.bw"), emit: corrected
    path "atacorrect/*", type: 'file', emit: all

    script:
    def bl = blacklist ? "--blacklist ${blacklist}" : ''
    """
    TOBIAS ATACorrect --bam ${bam} --genome ${fasta} --peaks ${peaks} ${bl} \\
        --outdir atacorrect --prefix ${condition} --cores ${task.cpus}
    """
}

process FOOTPRINTSCORES {
    tag "$condition"
    label 'process_high'

    input:
    tuple val(condition), path(corrected)
    path peaks

    output:
    path "${condition}_footprints.bw", emit: footprints

    script:
    """
    TOBIAS FootprintScores --signal ${corrected} --regions ${peaks} \\
        --output ${condition}_footprints.bw --cores ${task.cpus}
    """
}

process BINDETECT {
    tag "$contrast"
    label 'process_high'

    input:
    tuple val(contrast), val(numerator), val(denominator), path(footprints)
    path motifs
    path fasta
    path peaks

    output:
    path "${contrast}/**", type: 'file', emit: results
    tuple val(contrast), val(numerator), val(denominator), path(contrast), emit: dir   // for PLOT_FOOTPRINTS

    script:
    // per-TF PNGs are not kept (bindetect_figures.pdf and the selected footprint profiles cover them)
    """
    TOBIAS BINDetect --motifs ${motifs} \\
        --signals ${numerator}_footprints.bw ${denominator}_footprints.bw \\
        --genome ${fasta} --peaks ${peaks} \\
        --cond_names ${numerator} ${denominator} \\
        --outdir ${contrast} --cores ${task.cpus}
    find ${contrast} -name '*.png' -delete
    """
}

/*
 * Aggregate footprint profiles (TOBIAS PlotAggregate) for the most differentially bound TFs of a contrast.
 * Signal: ATACorrect-corrected bigWigs of the two conditions; sites: BINDetect <TF>_all.bed.
 */
process PLOT_FOOTPRINTS {
    tag "$contrast"
    label 'process_low'

    input:
    tuple val(contrast), val(numerator), val(denominator), path(bindetect, stageAs: 'bindetect_dir')
    path corrected   // all <condition>_corrected.bw files

    output:
    path "footprinting/profiles/${contrast}/*", optional: true, emit: plots

    script:
    """
    out=footprinting/profiles/${contrast}
    mkdir -p \$out
    select_footprint_tfs.py bindetect_dir/bindetect_results.txt --top ${params.footprint_top_n} > selected_tfs.txt
    if [ ! -s selected_tfs.txt ]; then
        echo "No TF with p < 0.05 in ${contrast}; no footprint profiles" > \$out/SKIPPED.txt
    fi
    cp selected_tfs.txt \$out/selected_tfs.txt
    while read -r tf; do
        TOBIAS PlotAggregate \\
            --TFBS bindetect_dir/\$tf/beds/\${tf}_all.bed \\
            --signals ${numerator}_corrected.bw ${denominator}_corrected.bw \\
            --output \$out/\${tf}.footprint.pdf \\
            --title "\$tf: ${numerator} vs ${denominator}" \\
            --share_y both --plot_boundaries
    done < selected_tfs.txt
    """
}
