# Symbiont establishment in naive juvenile *Codakia orbicularis*

Analysis code for the dual RNA-seq experiment in which aposymbiotic juvenile
*Codakia orbicularis* were exposed to crude sediment, a *Codakia*-derived
symbiont enrichment, or the free-living chemoautotroph *Sedimenticola
thiotaurini*, and sampled after 2, 4 and 8 days.

The pipeline quantifies transcripts of the host, of its sulfur-oxidizing
endosymbiont *Ca.* Thiodiazotropha endolucinida, and of the inoculated
*S. thiotaurini*, then tests for differential host gene expression, groups
genes into temporal expression patterns, and compares the two bacterial
genomes.

## Overview

Reads carry a 12 nt UMI, are trimmed and depleted of rRNA, then mapped
competitively against a joint host + endosymbiont index so that each fragment
is assigned to one organism. *S. thiotaurini* is deliberately excluded from
that joint index and mapped separately, end to end, so its detection is
independent of the symbiont reference. Alignments are split by contig prefix,
deduplicated per organism using the UMI, and counted against BRAKER gene
models. Host counts go to DESeq2; bacterial counts are normalized by reference
genome length and compared across treatments.

## Requirements

Built and run on a SLURM cluster. Versions used in the paper:

| Step | Tool |
| --- | --- |
| Trimming | fastp 1.3.3 |
| rRNA depletion | bowtie2 2.5.4 |
| Alignment | STAR 2.7.11b, bowtie2 2.5.4 |
| BAM handling | SAMtools 1.21 |
| Deduplication | umi-tools 1.1.6 |
| Counting | Subread (featureCounts) 2.1.1 |
| Gene prediction | BRAKER 3.0.8 |
| Annotation | InterProScan, eggNOG-mapper 2.1.15, DIAMOND 2.1.11 |
| Differential expression | R 4.4, DESeq2 1.50.2, ashr 2.2.69 |
| Clustering | dynamicTreeCut |
| Genome comparison | minimap2, skani, sourmash |


## Running the pipeline

Every shell script resolves the project directory from `PIPELINE_ROOT`

```bash
export PIPELINE_ROOT=/path/to/project
bash 00_setup/00_prepare.sh        # create the analysis directory tree
bash 00_setup/00_setup_envs.sh     # build the conda environments
```

Then work through the numbered folders in order. The R scripts in
`09_figures_tables/` find the project directory themselves and are run from
within it. Scripts are numbered in the order of the Methods, so the folder
names double as a map of the pipeline.

Input FASTQ files, reference genomes and intermediate results are not in this
repository (see Data availability).

## Data availability

- Raw sequencing reads: ENA/SRA accession (PRJNA1563989)


## 00_setup — Configuration and environment

- `config.sh` — Project paths and sample table; sourced by every shell script.
- `env.sh` — Module loads for the cluster toolchain.
- `00_prepare.sh` — Creates the analysis directory tree.
- `00_setup_envs.sh` — Builds the conda environments.

## 01_reads — Read processing

- `01_umi_inject.sh` — Moves the 12 nt UMI from the index read into the read name.
- `inject_umi.py` — Helper called by 01_umi_inject.sh.
- `02_fastp.sh` — Adapter and quality trimming (fastp v1.3.3).
- `03a_build_rrna_ref.sh` — Builds the six-sequence rRNA reference.
- `03_rrna_filter.sh` — Removes residual rRNA (bowtie2 v2.5.5).
- `03b_rrna_report.sh` — rRNA removal summary per library.
- `08_read_summary.sh` — Read accounting per library: raw, clean, mRNA, mapped, deduplicated.

## 02_reference_selection — Choosing the symbiont reference genome

- `01_sanitize_ref.sh` — Normalises contig names in the candidate genomes.
- `02_skani_ani.sh` — Dereplicates 355 candidate genomes by ANI (skani v0.3.2).
- `03_cluster_representative.py` — Picks one representative per ANI cluster.
- `04a_build_signatures.sh` — Builds sourmash signatures for the read sets.
- `04_sourmash_screen.sh` — k-mer containment screen (sourmash gather v4.9.4).
- `05_summarize_screen.py` — Summarises the screen; only Ca. T. endolucinida was retained.
- `04a_build_combined_ref.sh` — Builds the joint host + symbiont STAR index.

## 03_alignment — Alignment, splitting and counting

- `04_star_comp.sh` — Competitive alignment to the joint reference (STAR v2.7.11b).
- `04b_star_report.sh` — STAR mapping-rate summary.
- `05_bam_split.sh` — Splits alignments into host and symbiont by contig prefix.
- `06_dedup.sh` — UMI deduplication per organism (umi-tools v1.1.6).
- `07_featurecounts.sh` — Host gene counts against the BRAKER v3.0.8 annotation.

## 04_bacterial_detection — Figure 1 and the symbiont detection statistics

- `22_symbiont_mapping_audit.sh` — Per-library symbiont counts and genome coverage breadth.
- `22b_symbiont_mapping_audit.sh` — Revised audit adding the deduplicated columns.  _(from the revision round)_
- `21a_build_sed_index.sh` — Builds the S. thiotaurini bowtie2 index.
- `21b_map_sedimenticola.sh` — Targeted mapping of each library to S. thiotaurini alone.
- `21c_sed_report.sh` — Summarises the targeted mapping.
- `27_sed_dedup_counts.sh` — Per-library S. thiotaurini counts; reports whether duplicates were marked.
- `28_sed_umi_dedup.sh` — UMI deduplication of the S. thiotaurini alignments.

## 05_differential_expression — DESeq2

- `09_deseq2.sh` — Driver for the differential expression analysis.
- `09_deseq2_main.sh` — Main arm contrasts.
- `deseq2_main_arms.R` — Model fitting and the treatment-versus-control contrasts.
- `deseq2_contrasts_extra.R` — Time-within-arm and interaction contrasts.
- `deseq2_sed_vs_enrich.R` — Direct comparison of the two bacterial treatments.
- `annotate_de.sh` — Joins the InterProScan annotation onto the DESeq2 tables.

## 06_annotation — Protein annotation

- `11_blastp_swissprot.sh` — DIAMOND blastp against Swiss-Prot.
- `12_merge_annotation.py` — Merges InterProScan and Swiss-Prot into one label per gene.
- `13_housekeeping_table.py` — Housekeeping-gene stability table used to verify normalization.

## 07_go_enrichment — Gene Ontology

- `go_enrichment.R` — Hypergeometric GO enrichment for one contrast.
- `run_go_all.sh` — Runs the GO test across the contrasts reported in the paper.

## 08_expression_patterns — Clustering of expression profiles

- `de_patterns.R` — Clusters DE genes into the ten expression patterns.
- `06_pattern_genes.R` — Gene membership per pattern.
- `export_pattern_tables.R` — Writes the pattern tables.
- `plot_patterns_lfc.R` — Pattern trajectory plots.
- `06_pattern_functions.R` — Functional categories per pattern.  _(from the revision round)_


## 10_comparative_genomics — Symbiont versus S. thiotaurini genome comparison

- `20_compare_genomes.sh` — Assembly statistics, ANI, whole-genome alignment, orthologues.
- `21_annotate_compare.sh` — eggNOG-mapper on both proteomes; COG and KEGG comparison.
- `22_circos_prep.py` — Builds the karyotype, GC, density and link tables.
- `23_circos_plot.R` — Circular comparison figure.
- `24_genome_atlas.R` — Genome atlas figure.
- `25_check_v2.sh` — Validation of a candidate replacement assembly.
- `26_check_ref.sh` — Validation of the P32 assembly against strain COS.


## Citing

See `CITATION.cff`. Please cite the paper as well as this repository.

## License

MIT, see `LICENSE`.
