#!/usr/bin/env python3
"""Methods text: full bioinformatics section, with the pattern analysis
described in detail."""
import re
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

OUT = "/home/claude/paper_out/Codakia_methods_bioinformatics.docx"

doc = Document()
st = doc.styles["Normal"]
st.font.name = "Arial"; st.font.size = Pt(10)
st.paragraph_format.space_after = Pt(8)
st.paragraph_format.line_spacing = 1.3
for s in doc.sections:
    s.left_margin = s.right_margin = Inches(1.0)


def para(text, space_after=8, size=10, just=True):
    p = doc.add_paragraph()
    if just:
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after = Pt(space_after)
    bold = ital = False
    buf = []

    def flush():
        if buf:
            r = p.add_run("".join(buf)); r.bold = bold; r.italic = ital
            r.font.size = Pt(size)
            buf.clear()

    i, n = 0, len(text)
    while i < n:
        if text.startswith("**", i):
            flush(); bold = not bold; i += 2
        elif text[i] == "*":
            flush(); ital = not ital; i += 1
        else:
            buf.append(text[i]); i += 1
    flush()
    return p


def head(t, size=11.5, before=14):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(before)
    p.paragraph_format.space_after = Pt(4)
    r = p.add_run(t); r.bold = True; r.font.size = Pt(size)
    return p


def flag(t):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(8)
    p.paragraph_format.left_indent = Inches(0.2)
    r = p.add_run(t); r.font.size = Pt(8.5); r.italic = True
    r.font.color.rgb = RGBColor(0xB0, 0x30, 0x30)
    return p


t = doc.add_paragraph()
r = t.add_run("Methods — bioinformatics"); r.bold = True; r.font.size = Pt(13.5)

# ---------------------------------------------------------------- reads
head("Sequencing and read preprocessing", before=10)
para(
 "Forty-six strand-specific RNA-seq libraries were sequenced as 150 bp "
 "paired-end reads with a separate 12 nt unique molecular identifier (UMI) "
 "index read. Three libraries failed quality control and were excluded, "
 "leaving 43. UMIs were transferred from the index read into the read names "
 "with a custom script that streams R1, R2 and the index file in lockstep and "
 "aborts if they fall out of register. Adapters and low-quality bases were "
 "removed with fastp using default adapter detection. Ribosomal RNA was "
 "depleted in silico with bowtie2 against a curated reference comprising the "
 "host 5S, 18S and 28S genes and the *Ca.* Thiodiazotropha endolucinida PGAP "
 "16S/23S/5S operon (6 sequences, 9.3 kb in total).")

head("Competitive alignment and quantification")
para(
 "Host and symbiont transcripts were separated by competitive alignment "
 "against a joint reference containing the *Codakia orbicularis* genome "
 "(1,190 contigs, 1.78 Gb) and the *Ca.* T. endolucinida genome "
 "(55 contigs, 4.49 Mb), with contig names prefixed per organism so that "
 "alignments could be partitioned unambiguously. Reads were aligned with STAR "
 "using --outFilterMatchNminOverLread 0.66 and --outFilterScoreMinOverLread "
 "0.06. Alignments were split by contig prefix with SAMtools and deduplicated "
 "per organism with umi_tools dedup. Host reads were assigned to genes with "
 "featureCounts against the BRAKER annotation (feature: exon; attribute: "
 "gene_id) in reverse-stranded mode (-s 2), after confirming strandedness "
 "empirically by counting at -s 0, 1 and 2. Symbiont reads were assigned "
 "against the PGAP annotation (feature: CDS; attribute: locus_tag).")
para(
 "The symbiont reference was chosen after screening 355 candidate genomes: "
 "these were dereplicated by average nucleotide identity with skani and "
 "screened against the read sets by k-mer containment with sourmash gather. "
 "Only *Ca.* T. endolucinida was retained; one further candidate (sym_0172) "
 "proved to be background, being more abundant in untreated than in treated "
 "animals and confined to a single repetitive contig.")

head("Symbiont load")
para(
 "Symbiont abundance was quantified in two complementary ways. First, "
 "endolucinida reads were counted at three successive stages — after the "
 "competitive split, after UMI deduplication, and after assignment to CDS "
 "features — so that the effect of each step could be audited; all three "
 "stages agreed in direction. Second, coverage breadth was computed as the "
 "percentage of the 4.49 Mb genome covered at least once by reads with "
 "MAPQ ≥ 20 (samtools depth). Breadth was used in preference to read counts "
 "because it is independent of library size and because host reads "
 "cross-mapping onto conserved bacterial genes concentrate on few loci, "
 "whereas a genuine population is distributed across the genome. The adult "
 "positive controls provide an internal reference on the same measure.")
para(
 "To test for the inoculated bacterium specifically, the rRNA-depleted reads "
 "of the *Sedimenticola* and untreated arms were mapped against the "
 "*Sedimenticola thiotaurini* genome alone (4.0 Mb) with bowtie2 "
 "(--end-to-end --sensitive), retaining alignments with MAPQ ≥ 20. The "
 "untreated arm defines the floor of host reads that cross-map onto conserved "
 "bacterial genes. Groups were compared with untreated animals by "
 "Mann–Whitney test pooled across time points, and within-arm trends over "
 "time were assessed by Spearman correlation.")

# ---------------------------------------------------------------- DE
head("Differential expression")
para(
 "Counts were analysed in DESeq2 with the design ~ group, where group is the "
 "combination of condition and time point. Modelling each condition × time "
 "point cell as one level, rather than fitting an additive condition + time "
 "model, avoids assuming parallel time trends across arms — the very thing "
 "being tested. The analysis was restricted to the 34 juvenile samples; the "
 "adult infection arm and positive controls differ in rRNA content, unique "
 "mapping rate and duplication profile, indicating a different library "
 "chemistry confounded with group, and were analysed separately. Genes were "
 "retained if they had at least 10 counts in at least as many samples as the "
 "smallest group, leaving 10,733; a global row-sum filter was avoided because "
 "it would structurally remove genes that are off in one condition and on in "
 "another. Fold changes were shrunk with lfcShrink using the ashr estimator. "
 "Genes were called differentially expressed at Benjamini–Hochberg "
 "padj < 0.05 with |log₂ fold change| > 1.")
para(
 "Four families of contrast were computed: each treatment against untreated "
 "animals within the matched time point; T2 and T3 against T1 within each "
 "arm; interaction (difference-in-differences) contrasts testing whether a "
 "gene's change over time differed between a treatment and untreated animals; "
 "and a direct contrast between the two bacterial exposures. Because shrunken "
 "fold changes are estimated per contrast, their magnitudes are not strictly "
 "comparable between contrasts, and the direct contrast is therefore also "
 "reported at padj alone.")

# ---------------------------------------------------------------- patterns
head("Expression pattern analysis")
para(
 "To summarise the differentially expressed genes by their behaviour over "
 "time rather than contrast by contrast, the union of all genes "
 "differentially expressed in any contrast (n = 424) was clustered by "
 "trajectory. For each gene, normalised counts were averaged within each of "
 "the twelve condition × time-point groups, giving a twelve-value profile, "
 "which was then converted to a z-score across those twelve values. Scaling "
 "per gene makes the *shape* of the response the clustering criterion and "
 "removes absolute expression level, so that a weakly and a strongly "
 "expressed gene responding in the same way are grouped together. The scaled "
 "profiles were clustered hierarchically and the tree cut into ten patterns, "
 "designated P01 to P10 in order of decreasing size (144, 95, 42, 34, 30, 28, "
 "18, 14, 10 and 9 genes).")
flag(
 "[Confirm against de_patterns.R before submission: the distance metric "
 "(correlation vs Euclidean), the linkage method, and whether the tree was "
 "cut at a fixed k = 10 or with dynamicTreeCut. The sentence above is "
 "deliberately general; replace it with the exact call.]")
para(
 "Two points of interpretation follow from this construction. First, cluster "
 "membership is determined by trajectory alone and carries no information "
 "about treatment labels: a pattern is named after the group in which it "
 "peaks only as a description of the result. Second, because the z-score is "
 "taken across groups, no single group is a baseline, and the heatmap "
 "therefore shows relative change rather than fold change. For the "
 "trajectory plots the same group means are instead expressed as log₂ fold "
 "change relative to untreated animals at T1, which keeps the vertical axis "
 "interpretable as effect size and makes the untreated T1 group an explicit "
 "reference.")
para(
 "Patterns were characterised functionally by intersecting their members with "
 "gene sets built from InterProScan domain descriptions. An earlier version "
 "of these sets was compromised by an unanchored pattern ('Pelle') that "
 "matches the substring 'pro-pelle-r' and therefore captured every "
 "beta-propeller domain in the genome; all sets were rebuilt with anchored, "
 "word-safe patterns, and the genes behind every count are listed in "
 "Table S5 so that each claim can be checked. Two patterns, P02 and P06, "
 "change with time in every arm including untreated animals and are "
 "interpreted as handling or developmental effects rather than treatment "
 "responses.")
para(
 "A weighted gene co-expression network (WGCNA) was also attempted but was "
 "not pursued: with two to three replicates per cell the scale-free topology "
 "criterion was not met at any soft threshold and module assignment was "
 "unstable, so the simpler correlation-based clustering above was used "
 "instead. Results from the two approaches should not be mixed in reporting.")

# ---------------------------------------------------------------- function
head("Functional annotation and enrichment")
para(
 "Predicted proteins from the BRAKER annotation were annotated with "
 "InterProScan, yielding 77,400 domain assignments across 14,665 genes. "
 "InterPro accessions were mapped to Gene Ontology terms with interpro2go, "
 "giving 23,542 gene–term pairs over 10,001 genes. GO enrichment was tested "
 "by hypergeometric test implemented in base R, with the set of genes passing "
 "prefiltering as the background and Benjamini–Hochberg correction across "
 "terms. Terms supported by a single gene are reported as gene-level "
 "observations rather than as pathway enrichment.")
para(
 "A reference-guided transcriptome assembly (StringTie) was evaluated as an "
 "alternative to the BRAKER annotation, because only 17.1 % of host reads "
 "were assigned to features. The low rate reflects the BRAKER models being "
 "CDS-only, with no untranslated regions: exon- and CDS-level counts were "
 "identical. StringTie raised assignment only to 22.2 %, so the BRAKER "
 "annotation was retained for the main analysis and StringTie results are "
 "reported as a sensitivity analysis.")

head("Software and reproducibility")
para(
 "fastp; bowtie2 2.5.5; STAR 2.7.11b; SAMtools 1.21; umi_tools; "
 "Subread/featureCounts 2.1.1; R 4.5.2 with DESeq2 and ashr; InterProScan; "
 "skani; sourmash; StringTie. All scripts, the input tables they read and a "
 "single command that regenerates every figure and table are provided with "
 "this manuscript; Table S0 maps each figure and table to the script and "
 "input file that produced it.")

doc.save(OUT)
print("wrote", OUT)
