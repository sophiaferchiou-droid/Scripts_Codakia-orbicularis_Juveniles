#!/usr/bin/env python3
"""Methods, revised: passive voice, journal register, versions inline."""
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

OUT = "/home/claude/paper_out/Codakia_methods_v2.docx"

doc = Document()
st = doc.styles["Normal"]
st.font.name = "Arial"; st.font.size = Pt(10)
st.paragraph_format.space_after = Pt(8)
st.paragraph_format.line_spacing = 1.4
for s in doc.sections:
    s.left_margin = s.right_margin = Inches(1.0)


def para(text, size=10, indent=0.0):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.left_indent = Inches(indent)
    bold = ital = red = False
    buf = []

    def flush():
        if buf:
            r = p.add_run("".join(buf))
            r.bold, r.italic = bold, ital
            r.font.size = Pt(size)
            if red:
                r.font.color.rgb = RGBColor(0xC0, 0x30, 0x30)
            buf.clear()

    i, n = 0, len(text)
    while i < n:
        if text.startswith("**", i):
            flush(); bold = not bold; i += 2
        elif text[i] == "@":
            flush(); red = not red; i += 1
        elif text[i] == "*":
            flush(); ital = not ital; i += 1
        else:
            buf.append(text[i]); i += 1
    flush()
    return p


def head(t, size=11.5, before=14):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(before)
    p.paragraph_format.space_after = Pt(3)
    r = p.add_run(t); r.bold = True; r.font.size = Pt(size)


t = doc.add_paragraph()
r = t.add_run("Methods"); r.bold = True; r.font.size = Pt(14)
n = doc.add_paragraph()
r = n.add_run("Passive voice throughout, software versions inline. "
              "Text in red marks a value still to be supplied — see the "
              "notes at the end.")
r.font.size = Pt(8.5); r.italic = True
r.font.color.rgb = RGBColor(0x80, 0x80, 0x80)

# ---------------------------------------------------------------- RNA
head("RNA extraction and sequencing", before=10)
para(
 "Total RNA, including small RNAs, was extracted with the Norgen Biotek "
 "microRNA kit (Norgen Biotek, Thorold, ON, Canada), with the protocol "
 "adapted to lyse both host cells and bacterial symbionts. Each sample "
 "consisted of a pool of approximately 10–12 juveniles. RNA was quantified "
 "with the RNA HS Assay on a Qubit 4.0 fluorometer (Thermo Fisher "
 "Scientific, Waltham, MA, USA) according to the manufacturer's "
 "instructions, and RNA integrity was assessed on an Agilent 4200 TapeStation "
 "with High Sensitivity ScreenTape. Libraries were prepared and sequenced at "
 "the Vienna BioCenter Core Facilities on a NovaSeq X 10B XP flow cell in "
 "paired-end 150 bp mode, with ribosomal RNA depleted using custom "
 "oligonucleotides @[probe set and supplier]@. Thirty-six strand-specific "
 "libraries were sequenced, each with a separate 12 nt unique molecular "
 "identifier (UMI) index read: 34 juvenile pools, comprising four treatments "
 "sampled at three time points (n = 3 per group, except crude sediment at T2 "
 "and T3, n = 2), and two adult positive controls. Libraries yielded a mean "
 "of @XX.X@ million read pairs after trimming and in silico rRNA removal "
 "(range @XX.X–XX.X@).")

# ---------------------------------------------------------------- preproc
head("Read preprocessing and alignment")
para(
 "Adapters and low-quality bases were removed with fastp v@X.X.X@ using "
 "default adapter detection. Residual ribosomal RNA was removed in silico "
 "with bowtie2 v2.5.5 against a curated reference of six sequences "
 "(9,327 bp in total) comprising the *Codakia orbicularis* 5S (121 bp), 18S "
 "(1,777 bp) and 28S (2,893 bp) genes together with the 16S, 23S and 5S genes "
 "of *Ca.* Thiodiazotropha endolucinida, taken from the PGAP annotation of "
 "that genome.")
para(
 "Host and symbiont transcripts were separated by competitive alignment "
 "against a joint reference comprising the *C. orbicularis* genome "
 "(1,190 contigs, 1.78 Gb) and the *Ca.* T. endolucinida genome (4.49 Mb), "
 "with contig names prefixed by organism so that alignments could be "
 "partitioned unambiguously. Reads were aligned with STAR v2.7.11b using "
 "--outFilterMatchNminOverLread 0.66 and --outFilterScoreMinOverLread 0.06. "
 "Alignments were split by contig prefix with SAMtools v1.21 and "
 "deduplicated per organism with umi_tools dedup v@X.X.X@. Host reads were "
 "assigned to genes with featureCounts (Subread v2.1.1) against the BRAKER "
 "v@X.X.X@ annotation, using exon features and the gene_id attribute in "
 "reverse-stranded mode; strandedness was confirmed empirically by counting "
 "at -s 0, 1 and 2.")
para(
 "The symbiont reference was selected after screening 355 candidate genomes, "
 "which were dereplicated by average nucleotide identity with skani "
 "v@X.X.X@ and screened against the read sets by k-mer containment with "
 "sourmash gather v@X.X.X@; only *Ca.* T. endolucinida was retained. The "
 "genome of *Sedimenticola thiotaurini* (4.0 Mb), the inoculated strain, was "
 "deliberately excluded from this joint reference and used instead for a "
 "separate targeted mapping, so that detection of the inoculum could not be "
 "influenced by competition with the native symbiont.")

# ---------------------------------------------------------------- symbiont
head("Symbiont load")
para(
 "Symbiont abundance was quantified as coverage breadth, defined as the "
 "percentage of the 4.49 Mb *Ca.* T. endolucinida genome covered at least "
 "once by reads with MAPQ ≥ 20. Breadth was preferred to read counts "
 "because it is independent of library size, and because host reads that "
 "cross-map onto conserved bacterial genes concentrate on a few loci whereas "
 "a genuine population is distributed across the genome. The two adult "
 "positive controls provide an internal reference on the same measure.")
para(
 "Detection of the inoculated strain was tested separately by mapping the "
 "rRNA-depleted reads of the *Sedimenticola* and untreated treatments "
 "against the *S. thiotaurini* genome alone with bowtie2 v2.5.5 "
 "(--end-to-end --sensitive), retaining alignments with MAPQ ≥ 20. The "
 "untreated treatment defines the background arising from host reads that "
 "cross-map to conserved bacterial genes. Treatments were compared with "
 "untreated juveniles using Mann–Whitney tests pooled across time points, "
 "and within-treatment trends over time were assessed by Spearman "
 "correlation.")

# ---------------------------------------------------------------- DE
head("Differential expression")
para(
 "Counts were normalised by the DESeq2 v@X.XX.X@ median-of-ratios method, "
 "which scales each library by the median ratio of its counts to the "
 "geometric mean across samples. Gene length was not divided out, as it is "
 "constant across samples; counts are therefore comparable between samples "
 "for a given gene but not between genes. Differential expression was modelled "
 "in DESeq2 with the design ~ group, where group is the combination of "
 "treatment and time point. A single combined factor was used in preference "
 "to an additive treatment + time model so that time trends were not "
 "constrained to be parallel across treatments. Testing was restricted to the "
 "34 juvenile libraries; the two adult positive controls were used only as a "
 "reference for symbiont coverage. Genes with at least 10 counts in at least "
 "as many samples as the smallest group were retained, leaving 10,733. Fold "
 "changes were shrunk with lfcShrink using the ashr estimator "
 "(ashr v@X.X@), and genes were called differentially expressed at "
 "Benjamini–Hochberg padj < 0.05 with |log₂ fold change| > 1. All analyses "
 "were carried out in R v4.5.2.")
para(
 "Four families of contrast were computed: each treatment against untreated "
 "juveniles within the matched time point; T2 and T3 against T1 within each "
 "treatment; interaction contrasts testing whether a gene's change over time "
 "differed between a treatment and untreated juveniles; and a direct contrast "
 "between the two bacterial exposures. As shrunken fold changes are estimated "
 "per contrast, their magnitudes are not strictly comparable between "
 "contrasts, and the direct contrast is therefore also reported at padj "
 "alone.")
para(
 "Normalisation was verified post hoc on transcripts expected to be stable. "
 "Of 220 genes carrying housekeeping domains, three were differentially "
 "expressed in any treatment-versus-untreated contrast (Table S7): none of 45 "
 "tubulin, 41 polyubiquitin, 20 cyclophilin or 16 ATP synthase genes, and the "
 "single glyceraldehyde-3-phosphate dehydrogenase gene varied by no more than "
 "|log₂ fold change| = 0.02 across all nine contrasts (padj ≥ 0.84). The "
 "three exceptions, two actin-family genes and one ribosomal protein, were "
 "confined to the *Sedimenticola* treatment at T1.")

# ---------------------------------------------------------------- patterns
head("Expression pattern analysis")
para(
 "Differentially expressed genes were grouped by the shape of their response "
 "over the experiment, rather than examined contrast by contrast. Only genes "
 "reaching significance in at least one of the contrasts above were "
 "considered: the union of these sets comprised 424 of the 10,733 genes "
 "tested, and genes that were never significant were excluded from this "
 "analysis entirely.")
para(
 "For each of these 424 genes, normalised counts were averaged within each of "
 "the twelve treatment × time-point groups, giving a twelve-value expression "
 "profile. Each profile was then converted to z-scores across those twelve "
 "values, so that clustering was determined by the relative shape of a gene's "
 "response and not by its absolute expression level; genes expressed at very "
 "different levels but responding in the same way are thereby grouped "
 "together. The scaled profiles were clustered hierarchically and the tree "
 "cut into ten patterns, designated P01 to P10 in order of decreasing size "
 "(144, 95, 42, 34, 30, 28, 18, 14, 10 and 9 genes). "
 "@[Insert the exact distance metric, linkage method, and whether the tree "
 "was cut at fixed k = 10 or with dynamicTreeCut, from de_patterns.R.]@")
para(
 "Treatment labels were not supplied to the clustering, which used the shape "
 "of each gene's response alone; a pattern is therefore named after the group "
 "in which it peaks as a description of the result rather than as an input to "
 "it. Because scaling is applied across groups, no single group serves as a "
 "baseline in the resulting heatmap, which shows relative change; the "
 "trajectory plots instead express the same group means as log₂ fold change "
 "relative to untreated juveniles at T1.")
para(
 "Patterns were characterised functionally by intersecting their members with "
 "gene sets built from InterProScan domain descriptions, using anchored "
 "search patterns; the genes underlying every set are listed in Table S5.")

# ---------------------------------------------------------------- function
head("Functional annotation and enrichment")
para(
 "Proteins predicted from the BRAKER annotation were annotated with "
 "InterProScan v@X.XX-XX.X@, yielding 77,400 domain assignments across "
 "14,665 genes. InterPro accessions were mapped to Gene Ontology terms with "
 "interpro2go, giving 23,542 gene–term pairs over 10,001 genes. GO "
 "enrichment was assessed by hypergeometric test, with the genes passing "
 "prefiltering as background and Benjamini–Hochberg correction applied "
 "across terms. Terms supported by a single gene are reported as gene-level "
 "observations rather than as pathway enrichment.")

head("Data and code availability")
para(
 "Raw sequencing reads have been deposited in @[repository, accession]@. All "
 "analysis scripts, the input tables they read, and a single command that "
 "regenerates every figure and table are provided with this manuscript; "
 "Table S0 maps each figure and table to the script and input file that "
 "produced it.")

# ---------------------------------------------------------------- notes
doc.add_page_break()
head("Notes — values still required", before=0)
for x in [
  "**rRNA depletion oligonucleotides.** The wet-lab paragraph says 'custom "
  "oligos'. Name the probe set and supplier (for example a siTOOLs riboPOOL "
  "or a VBCF in-house probe set), since custom depletion is a known source of "
  "coverage bias and reviewers ask which was used.",
  "**Mean read depth.** The 18 libraries for which the figure is to hand "
  "(the *Sedimenticola* and untreated treatments, after trimming and rRNA "
  "removal) average 13.3 million read pairs, median 13.3, range 11.6–16.9. "
  "For the full 36, parse the STAR logs: "
  "grep 'input reads' analysis/04_star_competitive/*Log.final.out",
  "**Software versions.** The versions I hold are inline (bowtie2 2.5.5, "
  "STAR 2.7.11b, SAMtools 1.21, Subread 2.1.1, R 4.5.2). The remainder are "
  "marked in red; most can be read from the module names on the cluster or "
  "with sessionInfo() for the R packages.",
  "**Clustering parameters.** The one substantive gap. The sentence in the "
  "pattern section is deliberately general until de_patterns.R can be "
  "consulted.",
  "**Positive controls.** Written as used for symbiont coverage only and "
  "excluded from differential expression. The six adult infection libraries "
  "are not mentioned, consistent with a juveniles-only paper; confirm that "
  "this is intended.",
]:
    para(x, size=9, indent=0.0)

doc.save(OUT)
print("wrote", OUT)
