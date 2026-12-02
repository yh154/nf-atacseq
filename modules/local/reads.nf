process CAT_FASTQ {
    tag "$meta.id"
    label 'process_single'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')

    output:
    tuple val(meta), path("${meta.id}_{1,2}.merged.fastq.gz"), emit: reads

    script:
    """
    cat ${r1} > ${meta.id}_1.merged.fastq.gz
    cat ${r2} > ${meta.id}_2.merged.fastq.gz
    """
}

process FASTQC {
    tag "$meta.id"
    label 'process_low'

    input:
    tuple val(meta), path(reads)

    output:
    path "*_fastqc.zip",  emit: zip
    path "*_fastqc.html", emit: html

    script:
    // Optionally QC only the first N reads (a head of the file is plenty for QC and ~10x faster than the whole file).
    def n = params.fastqc_reads as long
    if (n > 0)
        """
        gzip -dc ${reads[0]} | head -n ${n * 4} > ${meta.id}_R1.fastq || true
        gzip -dc ${reads[1]} | head -n ${n * 4} > ${meta.id}_R2.fastq || true
        fastqc --threads ${task.cpus} --quiet ${meta.id}_R1.fastq ${meta.id}_R2.fastq
        """
    else
        """
        [ -e ${meta.id}_R1.fastq.gz ] || ln -s ${reads[0]} ${meta.id}_R1.fastq.gz
        [ -e ${meta.id}_R2.fastq.gz ] || ln -s ${reads[1]} ${meta.id}_R2.fastq.gz
        fastqc --threads ${task.cpus} --quiet ${meta.id}_R1.fastq.gz ${meta.id}_R2.fastq.gz
        """
}

process FASTP {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_{1,2}.trim.fastq.gz"), emit: reads
    path "${meta.id}.fastp.json", emit: json
    path "${meta.id}.fastp.html", emit: html
    path "${meta.id}.fastp.log",  emit: log

    script:
    // Nextera/Tn5 adapter; --detect_adapter_for_pe additionally uses overlap-based detection for read-through
    """
    fastp \\
        --in1 ${reads[0]} --in2 ${reads[1]} \\
        --out1 ${meta.id}_1.trim.fastq.gz --out2 ${meta.id}_2.trim.fastq.gz \\
        --detect_adapter_for_pe \\
        --adapter_sequence CTGTCTCTTATACACATCT \\
        --adapter_sequence_r2 CTGTCTCTTATACACATCT \\
        --length_required 20 \\
        --thread ${Math.min(task.cpus, 16)} --compression 1 \\
        --json ${meta.id}.fastp.json --html ${meta.id}.fastp.html \\
        2> ${meta.id}.fastp.log
    """
}
