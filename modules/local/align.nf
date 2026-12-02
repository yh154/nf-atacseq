process BOWTIE2_BUILD {
    tag "$fasta.name"
    label 'process_high'

    input:
    path fasta

    output:
    path "bowtie2", emit: index

    script:
    """
    mkdir bowtie2
    bowtie2-build --threads ${task.cpus} ${fasta} bowtie2/genome
    """
}

/*
 * Align + filter + coordinate-sort in ONE streaming pass (a single sort, no name-sort, no intermediate BAM):
 *
 *   bowtie2 -> samtools view (proper pair, drop unmapped / secondary / QC-fail / duplicate / supplementary)
 *           -> awk  (count mapped + chrM reads; drop chrM, MAPQ < min_mapq, optional XS:i multimappers)
 *           -> samtools view -L blacklist -U -   (optional)
 *           -> awk  (drop orphaned mates)
 *           -> samtools sort
 *
 * Filtering is per fragment: bowtie2 writes both mates of a pair back to back, every stage above preserves that order, and the
 * orphan stage keeps a read only if its mate is still there, so both mates always go together.
 */
process ALIGN_FILTER {
    tag "$meta.id"
    label 'process_high'

    input:
    tuple val(meta), path(reads)
    path index
    path blacklist
    val mito

    output:
    tuple val(meta), path("${meta.id}.filtered.bam"), emit: bam
    path "${meta.id}.bowtie2.log",     emit: log
    path "${meta.id}.mito_mqc.tsv",    emit: mito

    script:
    def prefix      = meta.id
    def bt2_threads = Math.max(1, task.cpus - 4)       // the pipe stages below use ~1 core in practice (trace: ~1700% cpu on 24 cpus with 16 bt2 threads)
    def sort_mem    = Math.max(512, (task.memory.toMega() * 0.4 / 4).intValue())
    def dovetail    = params.bowtie2_dovetail ? '--dovetail' : ''
    // local mode soft-clips reads: count only aligned bases in TLEN so fragment sizes stay correct
    def softclip    = params.bowtie2_preset.toString().endsWith('local') ? '--soft-clipped-unmapped-tlen' : ''
    def uniq        = params.filter_multimappers ? 1 : 0
    def bl_cmd      = blacklist ? "| samtools view -@ 1 -h -O sam -L ${blacklist} -U - -o /dev/null -" : ''
    """
    IDX=\$(find -L ./ -name "*.rev.1.bt2*" | head -n 1)
    IDX=\${IDX%.rev.1.bt2*}
    [ -n "\$IDX" ] || { echo "No Bowtie2 index found in ${index}" >&2; exit 1; }

    bowtie2 -x \$IDX -1 ${reads[0]} -2 ${reads[1]} \\
        --threads ${bt2_threads} --${params.bowtie2_preset} -X 2000 --no-mixed --no-discordant ${dovetail} ${softclip} \\
        --rg-id ${prefix} --rg SM:${prefix} --rg PL:ILLUMINA \\
        2> ${prefix}.bowtie2.log \\
        | samtools view -@ 2 -h -f 2 -F 1804 - \\
        | awk -v mito='${mito}' -v minq=${params.min_mapq} -v uniq=${uniq} -v id='${prefix}' 'BEGIN{FS=OFS="\\t"}
            /^@/ {print; next}
            { tot++
              if (\$3==mito || \$7==mito) { m++; next }
              if (\$5<minq) { lowq++; next }
              if (uniq && /\\tXS:i:/) { multi++; next }
              print }
            END { printf "# id: \\"mito_filter\\"\\n# section_name: \\"Read filtering (reads)\\"\\n# description: \\"Properly paired aligned reads and what the filters removed (chrM, MAPQ, multimappers)\\"\\n# plot_type: \\"table\\"\\nSample\\tAligned_reads\\tchrM_reads\\tchrM_fraction\\tLow_MAPQ_removed\\tMultimapper_removed\\n%s\\t%d\\t%d\\t%.4f\\t%d\\t%d\\n", id, tot, m, (tot>0 ? m/tot : 0), lowq, multi > "${prefix}.mito_mqc.tsv" }' \\
        ${bl_cmd} \\
        | awk 'BEGIN{FS=OFS="\\t"} /^@/ {print; next} { if (\$1==pn) {print pl; print \$0; pn=""; pl=""} else {pn=\$1; pl=\$0} }' \\
        | samtools sort -@ 4 -m ${sort_mem}M -o ${prefix}.filtered.bam -
    """
}

/*
 * Picard MarkDuplicates (duplicates removed, both mates together) + insert-size metrics in the same task:
 * one stage-in of the BAM, one JVM start-up.
 */
process MARKDUP {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam
    path "${meta.id}.MarkDuplicates.metrics.txt", emit: metrics
    path "${meta.id}.insert_size_metrics.txt",    emit: insert_metrics
    path "${meta.id}.insert_size_histogram.pdf",  emit: insert_pdf, optional: true

    script:
    def mem = (task.memory.toMega() * 0.8).intValue()
    """
    mkdir -p tmp
    picard -Xmx${mem}M MarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${meta.id}.bam \\
        --METRICS_FILE ${meta.id}.MarkDuplicates.metrics.txt \\
        --REMOVE_DUPLICATES true \\
        --ASSUME_SORTED true \\
        --VALIDATION_STRINGENCY LENIENT \\
        --CREATE_INDEX true \\
        --TMP_DIR ./tmp
    mv ${meta.id}.bai ${meta.id}.bam.bai

    picard -Xmx${mem}M CollectInsertSizeMetrics \\
        -I ${meta.id}.bam \\
        -O ${meta.id}.insert_size_metrics.txt \\
        -H ${meta.id}.insert_size_histogram.pdf \\
        --VALIDATION_STRINGENCY LENIENT
    """
}
