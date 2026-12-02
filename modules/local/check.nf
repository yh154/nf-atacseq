/*
 * Reference sanity checks (run once, before anything heavy):
 *   - the GTF must carry gene_name (needed for labels, symbol IDs and enrichment); contig names must match the FASTA (chr1 vs 1 is the classic failure): error if none match, warning if some do not
 *   - the blacklist is renamed to the FASTA's contig names when they differ (1 <-> chr1, M / MT / chrMT -> the mito contig);
 *     regions on contigs the FASTA does not have are dropped; error if nothing is left. The corrected BED is what the pipeline uses.
 *   - mitochondrial contig: --mito_name is checked against the FASTA; if not given it is auto-detected (chrM, chrMT, MT, M)
 * Prints the mitochondrial contig name on stdout; emits the corrected blacklist. Warnings go to warnings.txt (shown by main.nf), errors fail the task.
 */
process CHECK_REFERENCES {
    label 'process_single'

    input:
    path fasta
    path gtf
    path blacklist
    val mito_param

    output:
    stdout emit: mito
    path "warnings.txt", emit: warnings
    path "blacklist.fixed.bed", optional: true, emit: blacklist

    script:
    def bl_in = blacklist ? blacklist.toString() : ''
    """
    export LC_ALL=C
    : > warnings.txt
    cat_any() { case "\$1" in *.gz) gzip -cd "\$1" ;; *) cat "\$1" ;; esac; }

    cat_any ${fasta} | grep '^>' | sed 's/^>//; s/[[:space:]].*//' | sort -u > fasta.contigs
    [ -s fasta.contigs ] || { echo "No sequences found in ${fasta}" >&2; exit 1; }
    cat_any ${gtf} | grep -v '^#' | cut -f1 | sort -u > gtf.contigs

    check() {   # <label> <contig list>: fail if no contig matches the FASTA, warn if some do not
        total=\$(wc -l < "\$2"); missing=\$(comm -13 fasta.contigs "\$2" | wc -l)
        if [ "\$total" -gt 0 ] && [ "\$missing" -eq "\$total" ]; then
            echo "ERROR: none of the \$1 contig names exist in the FASTA (FASTA e.g. '\$(head -n 1 fasta.contigs)', \$1 e.g. '\$(head -n 1 "\$2")'). Check chr prefixes." >&2
            exit 1
        elif [ "\$missing" -gt 0 ]; then
            echo "\$1: \$missing of \$total contigs are not in the FASTA (e.g. \$(comm -13 fasta.contigs "\$2" | head -n 3 | tr '\\n' ' '))" >> warnings.txt
        fi
    }
    check GTF gtf.contigs

    # gene_name is required: error if no gene / transcript has one, warning if many lack it
    read NFEAT NNAME <<< \$(cat_any ${gtf} | awk -F'\\t' '!/^#/ && (\$3=="gene" || \$3=="transcript") {t++; if (\$9 ~ /gene_name "/) n++} END {print t+0, n+0}')
    if [ "\$NNAME" -eq 0 ]; then
        echo "ERROR: the GTF has no gene_name attribute on its gene / transcript features (\$NFEAT features checked); gene_name is required" >&2
        exit 1
    elif [ "\$((NNAME * 5))" -lt "\$((NFEAT * 4))" ]; then
        echo "GTF: only \$NNAME of \$NFEAT gene / transcript features have a gene_name" >> warnings.txt
    fi

    MITO='${mito_param}'
    if [ -n "\$MITO" ]; then
        grep -qx -- "\$MITO" fasta.contigs || { echo "ERROR: --mito_name '\$MITO' is not a contig in the FASTA" >&2; exit 1; }
    else
        for c in chrM chrMT MT M; do
            if grep -qx "\$c" fasta.contigs; then MITO=\$c; break; fi
        done
        if [ -z "\$MITO" ]; then
            echo "no mitochondrial contig found (tried chrM, chrMT, MT, M): chrM reads will NOT be removed; set --mito_name" >> warnings.txt
            MITO=chrM
        fi
    fi
    BL='${bl_in}'
    if [ -n "\$BL" ]; then
        cat_any "\$BL" | awk -v mito="\$MITO" 'BEGIN{FS=OFS="\\t"; while ((getline l < "fasta.contigs") > 0) ok[l]=1}
            /^(#|track|browser)/ {next}
            { c=\$1; n=c
              if (!(c in ok)) {
                  if (("chr" c) in ok) n="chr" c
                  else if (c ~ /^chr/ && substr(c,4) in ok) n=substr(c,4)
                  else if (c=="chrM" || c=="M" || c=="MT" || c=="chrMT") n=mito
              }
              if (!(n in ok)) { drop++; next }
              if (n != c) conv++
              \$1=n; print }
            END { print conv+0, drop+0 > "bl.stats" }' > blacklist.fixed.bed
        read CONV DROP < bl.stats
        [ -s blacklist.fixed.bed ] || { echo "ERROR: no blacklist region is on a contig of the FASTA (blacklist e.g. '\$(cut -f1 "\$BL" | head -n 1)', FASTA e.g. '\$(head -n 1 fasta.contigs)')" >&2; exit 1; }
        [ "\$CONV" -eq 0 ] || echo "blacklist: renamed \$CONV regions to the FASTA contig names" >> warnings.txt
        [ "\$DROP" -eq 0 ] || echo "blacklist: dropped \$DROP regions on contigs that are not in the FASTA" >> warnings.txt
    fi
    printf '%s' "\$MITO"
    """
}
