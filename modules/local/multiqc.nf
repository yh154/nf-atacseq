/*
 * MultiQC after every module. Each run saves the inputs of its module as multiqc/inputs/<module>.tar.gz; the next module
 * unpacks the archives of the modules before it, adds its own summary tables and re-renders ONE report, so the report grows
 * module by module and re-running a module replaces only its own part.
 */
process MULTIQC {
    tag "$module"
    label 'process_single'

    input:
    val module                                  // 1_qc_peaks | 2_diffbind | 3_rnaseq
    path multiqc_files, stageAs: 'mqc_in/*'
    path prior, stageAs: 'prior_tar/*'          // inputs of the other modules (may be empty)
    path multiqc_config

    output:
    path "multiqc_report.html",       emit: report
    path "multiqc_data",              emit: data
    path "inputs/${module}.tar.gz",   emit: archive

    script:
    """
    # Per-sample single-row tables share one custom-content id and MultiQC keeps only one of them: merge each kind into one table.
    for pat in FRiP mito; do
        if ls mqc_in/*.\${pat}_mqc.tsv >/dev/null 2>&1; then
            first=\$(ls mqc_in/*.\${pat}_mqc.tsv | head -n 1)
            { grep -h '^#' "\$first"
              grep -h -m1 -v '^#' "\$first"                              # column header
              for f in mqc_in/*.\${pat}_mqc.tsv; do grep -v '^#' "\$f" | tail -n +2; done
            } > mqc_in/\${pat}_mqc.tsv
            rm -f mqc_in/*.\${pat}_mqc.tsv                                   # the per-sample rows
        fi
    done

    mkdir -p inputs prior_files
    tar -chzf inputs/${module}.tar.gz -C mqc_in .
    for t in \$(ls prior_tar/*.tar.gz 2>/dev/null); do tar -xzf "\$t" -C prior_files; done

    multiqc --force --config ${multiqc_config} --filename multiqc_report mqc_in prior_files
    mv multiqc_report_data multiqc_data
    """
}
