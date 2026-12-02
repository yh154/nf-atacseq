# nf-atacseq

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04-23aa62.svg)](https://www.nextflow.io/)
[![Run with apptainer](https://img.shields.io/badge/run%20with-apptainer-1d355c.svg)](https://apptainer.org/)
[![Run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed.svg)](https://www.docker.com/)
[![Slurm](https://img.shields.io/badge/executor-slurm-blue.svg)](https://slurm.schedmd.com/)

A Nextflow (DSL2) pipeline for **bulk, paired-end ATAC-seq**. It goes from raw FASTQ to differential accessibility,
motif enrichment and TF footprinting, with optional integration of RNA-seq differential expression.

## Overview

Three modules. Run them together (default) or one at a time; a module that is not run reads what it needs from `--outdir`.

```mermaid
flowchart LR
    subgraph M1["1 qc_peaks"]
      R[reference check<br/>contigs, chrM, blacklist] -.-> C
      A[FASTQ] --> B[fastp + FastQC]
      B --> C["Bowtie2 | filter | sort<br/>(one pass) + Picard dedup"]
      C --> D[bigWigs, TSS, fingerprint]
      C --> E[MACS3 + FRiP]
    end
    subgraph M2["2 diffbind"]
      F[DiffBind consensus + contrasts] --> G[ChIPseeker + enrichment]
      F --> H[HOMER]
      F --> I[TOBIAS]
    end
    subgraph M3["3 rnaseq"]
      J[ATAC vs RNA-seq integration]
    end
    C --> F
    E --> F
    G --> J
    M1 --> P[plot_DDMMYY.pdf + MultiQC]
    M2 --> P
    M3 --> P
```

| module | `--modules` | does |
|---|---|---|
| 1 | `qc_peaks` | fastp + FastQC; Bowtie2 with filtering and sorting in one streaming pass; Picard dedup + insert size; CPM bigWigs; TSS profile / enrichment; fingerprint; MACS3 per sample; FRiP |
| 2 | `diffbind` | DiffBind consensus and contrasts; ChIPseeker annotation (each site annotated once); enrichment (optional); HOMER; TOBIAS |
| 3 | `rnaseq` | ATAC vs RNA-seq concordance per contrast, on the ATAC consensus peaks only (needs `--rnaseq_de`) |

After **every module** its plots are added to `plot/plot_<DDMMYY>.pdf` and the MultiQC report is re-rendered with that module's summary added.
Re-running a module replaces only its own pages and its own part of the report.

Filters: proper pairs, MAPQ ≥ `--min_mapq`, chrM removed, `XS:i` multimappers removed (`--filter_multimappers`), blacklist removed, orphaned mates removed;
duplicates removed with Picard. The filtering is per fragment, in the stream, so both mates always go together.

## Quick start

Requires [Nextflow](https://www.nextflow.io/) ≥ 24.04 and a container engine (Apptainer, Singularity or Docker).

```bash
git clone https://github.com/<your-user>/nf-atacseq.git
cd nf-atacseq

# 1. Smoke test on the bundled synthetic dataset (needs Docker)
nextflow run . -profile test,docker --outdir results_test

# 2. Your own data on a Slurm cluster with Apptainer
nextflow run . -profile slurm,apptainer \
  --input samplesheet.csv \
  --gfasta genome.fa --gtf genes.gtf --genome GRCh38 \
  --blacklist hg38-blacklist.bed \
  --queue <partition> --outdir results
```

### Running modules

```bash
nextflow run . -profile slurm,apptainer --input samplesheet.csv --gfasta g.fa --gtf g.gtf --genome GRCh38 --outdir results   # 1 + 2
nextflow run . ... --modules qc_peaks --outdir results                       # module 1 only
nextflow run . ... --modules diffbind --outdir results                       # module 2 on the BAMs/peaks in results/
nextflow run . ... --modules rnaseq --rnaseq_de rnaseq_de.csv --outdir results   # module 3 on results/diffbind
nextflow run . ... --modules diffbind,rnaseq --rnaseq_de rnaseq_de.csv --outdir results
```

`--modules all` (default) is 1 + 2, plus 3 when `--rnaseq_de` is given. Modules 2 and 3 on their own need the same `--outdir` as the earlier run
(module 3 can read another run with `--diffbind_dir <results>/diffbind`). Module 2 re-reads `--input`/`--contrast` for the design.

### Profiles

Combine one executor with one container profile, for example `-profile slurm,apptainer`.

| type | profiles |
|---|---|
| executor | `slurm` (default is local) |
| container / env | `apptainer` (recommended), `singularity` (legacy alias), `docker` (local development and tests) |
| data | `test` (synthetic data in `assets/test/`) |

Set `NXF_APPTAINER_CACHEDIR` to shared storage for the image cache. Container pins are in `conf/containers.config`.

## Input

`--input` is a CSV samplesheet (**paired-end FASTQ only**). Rows with the same `sample` are treated as lanes and concatenated.

```csv
sample,fastq_1,fastq_2,condition,replicate
control_1,/data/control_1_R1.fastq.gz,/data/control_1_R2.fastq.gz,control,1
control_2,/data/control_2_R1.fastq.gz,/data/control_2_R2.fastq.gz,control,2
treat_1,/data/treat_1_R1.fastq.gz,/data/treat_1_R2.fastq.gz,treat,1
treat_2,/data/treat_2_R1.fastq.gz,/data/treat_2_R2.fastq.gz,treat,2
```

| column | required | notes |
|---|---|---|
| `sample`, `fastq_1`, `fastq_2` | yes | sample and condition names: letters, digits, `_`, `-` |
| `condition` | yes | used as the DiffBind `Condition` |
| `replicate` | yes | unique within a condition |
| `batch` | no | with `--diffbind_block batch` the design is `~ Factor + Condition` |

References are always given explicitly (`--gfasta`, `--gtf`).

Before anything heavy runs, `CHECK_REFERENCES` compares the contig names in the GTF and the blacklist with the FASTA. If none of the GTF contigs match
(say `chr1` vs `1`) the run stops, and if only some do you get a warning. A blacklist with different names is renamed to match the FASTA (`1` to `chr1`,
`M`/`MT`/`chrMT` to the mito contig), and regions on contigs the FASTA doesn't have are dropped. If nothing is left, the run stops.

`--gtf` is needed by every module and must have `gene_id` and `gene_name` (`gene_biotype` is optional). The run stops if no gene has a `gene_name`,
and warns if more than 20% are missing it.

## Parameters

Defaults are in `nextflow.config`; override any of them on the command line.

### Core

| parameter | default | meaning |
|---|---|---|
| `--input`, `--outdir` | required, `results` | samplesheet, output directory |
| `--gfasta`, `--gtf` | required | genome FASTA and annotation GTF (see *Input*); `--gfasta` is not needed for module 3 |
| `--genome` | – | label only (GRCh38, hg19, mm10, …): sets MACS3 `-g` and the species check |
| `--effective_genome_size` | from `--genome` | number, `hs` or `mm` |
| `--bowtie2_index` | – | prebuilt Bowtie2 index directory (otherwise built from `--gfasta`) |
| `--blacklist` | – | BED of regions to remove (optional, recommended) |
| `--mito_name` | auto | mitochondrial contig to drop; auto-detected from the FASTA (`chrM`, `chrMT`, `MT`, `M`) if not set |
| `--min_mapq` | 30 | MAPQ filter |
| `--filter_multimappers` | true | also drop reads with a Bowtie2 `XS:i` tag |
| `--macs_qvalue` | 0.01 | MACS3 q-value |
| `--bigwig_bin_size` | 10 | bigWig bin size (bp) |
| `--modules` | `all` | which modules to run, see *Running modules* |

<details>
<summary><b>Differential accessibility (DiffBind)</b></summary>

| parameter | default | meaning |
|---|---|---|
| `--contrast` | auto | CSV `name,factor,numerator,denominator`; if absent, contrasts are made from the `condition` levels (see *Rules*) |
| `--diffbind_min_overlap` | 2 | a consensus site needs a peak in at least N samples |
| `--diffbind_method` | `DESEQ2` | `DESEQ2` or `EDGER` |
| `--diffbind_fdr`, `--diffbind_lfc` | 0.05, 0 | significance cutoffs (also used by plots and enrichment) |
| `--diffbind_summits` | 100 | re-centre counting windows on summits ±N bp; 0 keeps the consensus boundaries |
| `--diffbind_norm` | `default` | `default` or `background` |
| `--diffbind_block` | – | `batch` uses the samplesheet `batch` column as a blocking factor |

**Rules**

- Conditions with fewer than 2 replicates are excluded from DiffBind (warning and `diffbind/dropped_conditions.txt`). They still get
  alignment, peaks, tracks, consensus and footprints.
- Contrasts involving an excluded condition are skipped with a message.
- Without `--contrast`, a level named control / ctrl / wt / wildtype / untreated / vehicle / dmso / mock / normal is the denominator for all
  others. Otherwise all pairwise contrasts are made, with the level that appears first in the samplesheet as denominator.
  The table used is saved as `diffbind/contrasts_used.csv`.
- `Fold` = log2(numerator / denominator).

</details>

<details>
<summary><b>Motifs, footprinting, enrichment, annotation</b></summary>

| parameter | default | meaning |
|---|---|---|
| `--skip_motif` | false | skip HOMER |
| `--homer_size`, `--min_peaks_for_motif` | 200, 100 | HOMER window size; sets with fewer peaks are skipped |
| `--skip_footprinting` | false | skip TOBIAS |
| `--motif_db` | – | JASPAR PFM/MEME file; required for BINDetect and footprint plots |
| `--enrich_gmt` | – | GMT gene sets (any species); enables enrichment of up/down peaks |
| `--enrich_gene_id` | `gene_name` | annotated-table column matching the GMT IDs: `gene_name` or `gene_id_nover` |
| `--enrich_padj`, `--min_genes_enrich` | 0.05, 10 | enrichment cutoff; minimum linked genes per direction |
| `--max_tss_distance` | 50000 | max peak-to-TSS distance for gene linking |
| `--anno_tss_region` | `-3000,0` | ChIPseeker promoter window (`upstream,downstream` of the TSS) |
| `--top_motifs`, `--footprint_top_n` | 15, 12 | motifs per direction in the dot plot; TFs per contrast in footprint profiles |

Enrichment links genes to peaks with ChIPseeker (nearest TSS within `--max_tss_distance`). The foreground is the genes of significant up (or down)
peaks and the universe is the genes of all tested peaks.

</details>

<details>
<summary><b>RNA-seq integration</b></summary>

| parameter | default | meaning |
|---|---|---|
| `--rnaseq_de` | – | RNA-seq DE table(s), one per contrast: a CSV, a folder of CSVs, a glob (`'diffexp/Deseq2_res_*.csv'`) or a comma-separated list; enables integration |
| `--rnaseq_genome` | ATAC genome | build/annotation of the RNA data, e.g. `GRCh38_ensembl110`; set it only if it differs from the ATAC genome |
| `--rnaseq_id_type` | `ensembl` | ID type of the `gene` column: `ensembl` or `symbol` |
| `--rnaseq_padj`, `--min_gene_overlap` | 0.05, 0.7 | RNA significance cutoff; minimum matched-gene fraction before the run fails |
| `--diffbind_dir` | `<outdir>/diffbind` | module `rnaseq` on its own: where to read the annotated DiffBind tables |

Each table needs `gene` (or `gene_id`), `log2FoldChange` and `padj`; `contrast` is optional. A raw DESeq2 results table works as is: other columns
(counts, `baseMean`, ...) are ignored, `gene_name` is used as the gene symbol, and quoted headers are fine.

Give one table per contrast, as in a folder of `Deseq2_res_<contrast>.csv` files. The contrast has to match the DiffBind contrast, including which group
is the numerator. If a table has a `contrast` column, that is used. If not, the table is one contrast and its file name says which: the file name must
contain the contrast name (or `numerator_vs_denominator`) as a separate word, in any case. `treat_vs_control.csv`, `Deseq2_res_Treat_vs_Control.csv` and
`treat_vs_control_deseq2.csv` all match `treat_vs_control`, but `treat_vs_control2.csv` doesn't. If two contrast names match one file, the longer one is used.

If a file matches no contrast it is skipped with a warning, and so is a contrast that has no file. The run stops if no file matches at all, or if
two files match the same contrast. The one exception is a single table with a single contrast, which is used even if the name doesn't match (with a warning).

The contrast name comes from `--contrast` (the `name` column), so if the RNA-seq files use other condition names than the samplesheet, give the contrast
the RNA-seq name, for example `RMC_7d_vs_Vehicle,condition,AtE-4,AtE-2`.

Only the ATAC consensus peaks (`diffbind/consensus.bed`) are used. Rows of the annotated table that aren't consensus sites are ignored and counted in
`join_diagnostics.tsv`. Each gene is represented by its most significant peak within `--max_tss_distance`.

For each contrast you get these files in `rnaseq_integration/<contrast>/`:

| file | content |
|---|---|
| `<contrast>.atac_rna_peak_level.tsv` | one row per peak-gene link (peaks within `--max_tss_distance` of the gene's TSS): DiffBind statistics, annotation, RNA log2FC / padj |
| `<contrast>.atac_rna_gene_level.tsv` | one row per gene: best peak, `n_peaks`, `n_sig_peaks`, RNA values and `category` |
| `<contrast>.concordance.tsv` | genes per category: concordant up / down, ATAC up RNA down, ATAC down RNA up, ATAC only, RNA only, neither |
| `<contrast>.correlation.tsv` | Spearman correlation of the two log2FCs (all matched genes; genes significant in either assay) |
| `<contrast>.concordant_{up,down}_genes.txt` | Ensembl IDs (no version) for enrichment |
| `<contrast>.atac_vs_rna.pdf` | scatter by category; all seven categories stay in the legend, with the number of plotted genes |
| `join_diagnostics.tsv` | genome labels, row counts, consensus counts, species, matched-gene fractions, `status` |

A gene counts as ATAC-significant if its best peak has FDR below `--diffbind_fdr`, and as RNA-significant if its padj is below `--rnaseq_padj`. The scatter
plot and the correlation only use genes that have an RNA log2FC, while `concordance.tsv` counts every linked gene.

`--rnaseq_genome` defaults to the ATAC genome (`--genome`, or `diffbind/run_info.csv` from the earlier run). A different species (from the genome labels
or the ENSG/ENSMUSG prefixes) stops the run, while the same species with a different build or release only gives a warning. The run also stops if fewer
than `--min_gene_overlap` of the RNA genes are in the ATAC annotation. With `--rnaseq_id_type symbol`, symbols are mapped to Ensembl IDs through the GTF;
ambiguous symbols are reported and not joined.

</details>

<details>
<summary><b>Resources and Slurm</b></summary>

| parameter | default | meaning |
|---|---|---|
| `--max_cpus`, `--max_memory`, `--max_time` | 32, 128.GB, 72.h | resource ceilings |
| `--queue` | – | Slurm partition (with `-profile slurm`) |
| `--cluster_options` | – | extra `sbatch` flags, e.g. `'--account=myacct --qos=normal'` |
| `--queue_size` | 200 | max jobs queued/running at once |
| `--array_size` | 20 | tasks per Slurm job array for short per-sample steps (FASTQC, FRIP); `0` disables |
| `--scratch` | false | with `-profile slurm`: run ALIGN_FILTER / MARKDUP in node-local `$TMPDIR` (or a given path) to keep sort temp I/O off the shared filesystem |
| `--bowtie2_preset` | sensitive-local | bowtie2 preset; `*-local` presets run in local mode (soft-clipping, faster). `very-sensitive` is end-to-end and slower |
| `--bowtie2_dovetail` | true | bowtie2 `--dovetail`: treat pairs whose mates extend past each other as concordant; set `false` to turn it off |
| `--skip_fastqc` | false | skip FastQC (fastp already reports quality and adapters) |
| `--fastqc_reads` | 10000000 | FastQC only the first N read pairs (`0` = whole file) |
| `--publish_dir_mode` | copy (`link` with `-profile slurm`) | `link` (hard links) avoids duplicating BAMs/bigWigs when `work/` and `--outdir` share a filesystem |

</details>

### Gene identifiers

ChIPseeker adds `gene_id`, `gene_id_nover` (version stripped), `gene_name`, `gene_biotype`, `distanceToTSS`, `annotation` and `gene_strand` to
the consensus and DiffBind tables. The version-stripped Ensembl ID is the only join key; symbols are kept as annotation.

## Output

Written to `--outdir`:

```
plot/plot_DDMMYY.pdf           every plot in one PDF, one per page, in module order (QC; DiffBind; RNA-seq integration)
plot/parts/                    one PDF per module (1_qc_peaks, 2_diffbind, 3_rnaseq); the final PDF is rebuilt from these
multiqc/                       multiqc_report.html (grows with each module); inputs/<module>.tar.gz = what each module fed into it
trim/                          fastp JSON/HTML/log
align/                         logs/ (Bowtie2), filtered/ (final BAMs, metrics/ Picard duplicates, insert_size/)
bigwig/                        <sample>.<bin>bp_cpm.bigWig (unshifted, CPM)
deeptools/                     fingerprint, TSS matrix and profile
qc/                            frip/, tss_enrichment_mqc.tsv, filtering/ (aligned reads, chrM fraction, reads removed per filter)
peaks/                         <sample>_peaks.narrowPeak, _summits.bed, MACS3 logs
diffbind/                      consensus.bed/.saf, consensus_sites.tsv, consensus.annotated.csv, annotation pie / TSS-distance plots,
                               DBA.rds, consensus_normalized_counts.tsv, sample_counts_FRiP.csv, pca_all.pdf, correlation_heatmap.pdf,
                               contrasts_used.csv, run_info.csv, sessionInfo.txt, dropped_conditions.txt (if any)
diffbind/<contrast>/           diffbind_results(.annotated).tsv, up/down/tested .bed, .ma / .volcano / .pca / .heatmap PDFs,
                               annotation summary, clusterProfiler_ORA/ (with --enrich_gmt)
motifs/                        HOMER results per set and motif dot-plot tables
footprinting/                  atacorrect/ (corrected bigWigs), scores/, bindetect/<contrast>/, profiles/<contrast>/
rnaseq_integration/<contrast>/ merged tables, concordance, correlation, gene lists, join_diagnostics.tsv
pipeline_info/                 trace.txt, report.html, timeline.html, dag.html
```

bigWigs load directly in IGV; no genome-browser figure is produced.

## Testing

`assets/test/` holds a small synthetic dataset: control × 3 and treat × 3, chr1 (400 kb) plus chrM, 24 genes with versioned Ensembl IDs, 60 peaks
(10 more open in treat, 10 in control), a blacklist region, a repeat and about 12% chrM reads. Regenerate it with
`python3 assets/test/make_test_data.py`. Run from the project root, since samplesheet paths are relative to it.

```bash
nextflow run . -preview -profile test      # dry run
```

The full run is the smoke test from *Quick start*. **Expected:** `treat_vs_control` is generated automatically (control is the denominator), about 20
DiffBind-significant peaks, and FRiP and TSS enrichment well above background. The data is synthetic, so motif and footprint results are not meaningful.

<details>
<summary>Further tests</summary>

Enrichment wiring (lenient thresholds, plot check only): add `--enrich_gmt assets/test/gene_sets.gmt --min_genes_enrich 3 --enrich_padj 1`.

Single replicate and `--contrast` (`drug` has one replicate and is dropped from DiffBind, `drug_vs_control` is skipped, and `control_vs_treat`
gives the sign-flipped result of `treat_vs_control`):

```bash
nextflow run . -profile test,docker --input assets/test/samplesheet_single_rep.csv \
  --contrast assets/test/contrasts.csv --min_peaks_for_motif 5 --outdir results_test2 -resume
```

RNA integration: the synthetic RNA-seq tables are not kept in the repo. After a plain test run, build them from its DiffBind output:

```bash
python3 assets/test/make_rna_test.py results/diffbind/treat_vs_control/treat_vs_control.diffbind_results.annotated.tsv
```

This writes `assets/test/rna/{rna_ok,rna_symbol,rna_mouse,rna_unrelated}.csv`. Then run module 3 on its own, or add `--rnaseq_de` to the plain run (with `-resume`):

```bash
nextflow run . -profile test,docker --modules rnaseq --outdir results_test \
  --rnaseq_de assets/test/rna/rna_ok.csv --gtf assets/test/genes.gtf
```

`rna_ok` and `rna_symbol` (use `--rnaseq_id_type symbol`) join all genes with identical results; `rna_mouse` fails the species check and
`rna_unrelated` fails `--min_gene_overlap`.

</details>

## Credits

Built on [fastp](https://github.com/OpenGene/fastp), [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/),
[Bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/), [samtools](https://www.htslib.org/), [Picard](https://broadinstitute.github.io/picard/),
[deepTools](https://deeptools.readthedocs.io/), [MACS3](https://github.com/macs3-project/MACS), [DiffBind](https://bioconductor.org/packages/DiffBind/),
[ChIPseeker](https://bioconductor.org/packages/ChIPseeker/), [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/),
[HOMER](http://homer.ucsd.edu/homer/), [TOBIAS](https://github.com/loosolab/TOBIAS) and [MultiQC](https://multiqc.info/).
Please cite these tools when you use the pipeline.
