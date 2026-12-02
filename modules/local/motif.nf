/*
 * HOMER motif discovery. For DiffBind peaks the background is all tested peaks of that contrast;
 * for the consensus set HOMER generates its own matched background.
 */
process HOMER {
    tag "$prefix.$direction"
    label 'process_medium'

    input:
    tuple val(prefix), val(direction), path(bed), path(bg)
    path fasta

    output:
    path "motifs/${prefix}/${direction}/**", type: 'file', emit: results
    tuple val(prefix), path("${prefix}.${direction}.knownResults.txt"), optional: true, emit: known   // for the motif dot plot

    script:
    def bg_arg = bg ? "-bg ${bg}" : ''
    def out    = "motifs/${prefix}/${direction}"
    """
    mkdir -p ${out}
    N=\$(wc -l < ${bed})
    if [ "\$N" -lt ${params.min_peaks_for_motif} ]; then
        echo "Skipped: only \$N peaks (< --min_peaks_for_motif ${params.min_peaks_for_motif})" > ${out}/SKIPPED.txt
    else
        # the biocontainers HOMER image keeps libstdc++ in /usr/local/lib, which homer2 does not search (de novo step fails silently)
        export LD_LIBRARY_PATH=/usr/local/lib:\${LD_LIBRARY_PATH:-}
        findMotifsGenome.pl ${bed} ${fasta} ${out} -size ${params.homer_size} ${bg_arg} -mask -p ${task.cpus}
        rm -rf ${out}/*.tmp.* ${out}/tmp    # HOMER scratch files
        cp ${out}/knownResults.txt ${prefix}.${direction}.knownResults.txt
    fi
    """
}
