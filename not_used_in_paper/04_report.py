#!/usr/bin/env python3
"""Build the revised results report (V3)."""
import os
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT

FIG = "/home/claude/paper_out/figures"
OUT = "/home/claude/paper_out/Codakia_juveniles_results_V3.docx"

doc = Document()
st = doc.styles["Normal"]
st.font.name = "Arial"; st.font.size = Pt(10)
st.paragraph_format.space_after = Pt(6)
st.paragraph_format.line_spacing = 1.15
for s in doc.sections:
    s.left_margin = s.right_margin = Inches(1.0)
    s.top_margin = s.bottom_margin = Inches(0.9)


def H(t, size=12, space_before=14):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(space_before)
    p.paragraph_format.space_after = Pt(4)
    r = p.add_run(t); r.bold = True; r.font.size = Pt(size)
    r.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)
    return p


def P(text, just=True, size=10):
    """*italic* and **bold** markers."""
    p = doc.add_paragraph()
    if just:
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    import re
    for tok in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*)", text):
        if not tok:
            continue
        if tok.startswith("**"):
            r = p.add_run(tok[2:-2]); r.bold = True
        elif tok.startswith("*"):
            r = p.add_run(tok[1:-1]); r.italic = True
        else:
            r = p.add_run(tok)
        r.font.size = Pt(size)
    return p


def CAP(text):
    p = P(text, size=8.5)
    p.paragraph_format.space_after = Pt(12)
    return p


def FIGURE(name, width=6.5):
    doc.add_picture(os.path.join(FIG, name), width=Inches(width))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER


def TABLE(header, rows, widths=None):
    t = doc.add_table(rows=1, cols=len(header))
    t.style = "Table Grid"; t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, h in enumerate(header):
        c = t.rows[0].cells[i]; c.text = ""
        r = c.paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(9)
        c.paragraphs[0].alignment = (WD_ALIGN_PARAGRAPH.CENTER if i
                                     else WD_ALIGN_PARAGRAPH.LEFT)
    for row in rows:
        cells = t.add_row().cells
        for i, v in enumerate(row):
            cells[i].text = ""
            par = cells[i].paragraphs[0]
            txt = str(v)
            if txt.startswith("*") and txt.count("*") >= 2:
                a, b = txt[1:].split("*", 1)
                r = par.add_run(a); r.italic = True; r.font.size = Pt(9)
                r = par.add_run(b); r.font.size = Pt(9)
            else:
                r = par.add_run(txt); r.font.size = Pt(9)
            par.alignment = (WD_ALIGN_PARAGRAPH.CENTER if i
                             else WD_ALIGN_PARAGRAPH.LEFT)
    if widths:
        for i, w in enumerate(widths):
            for row in t.rows:
                row.cells[i].width = Inches(w)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)
    return t


# ===========================================================================
ttl = doc.add_paragraph(); ttl.alignment = WD_ALIGN_PARAGRAPH.LEFT
r = ttl.add_run("Symbiont acquisition and host discrimination in juvenile ")
r.bold = True; r.font.size = Pt(14)
r = ttl.add_run("Codakia orbicularis"); r.bold = True; r.italic = True
r.font.size = Pt(14)
sub = doc.add_paragraph()
r = sub.add_run("Results summary  ·  V3, October 2026"); r.font.size = Pt(9)
r.font.color.rgb = RGBColor(0x66, 0x66, 0x66)

H("Summary of the main result", 11, 10)
P("Juvenile *Codakia orbicularis* acquired their native symbiont, *Ca.* "
  "Thiodiazotropha endolucinida, from both sediment-derived treatments, and "
  "the symbiont population grew three- to four-fold over the eight-day "
  "experiment. The same juveniles did not acquire *Sedimenticola thiotaurini*: "
  "the inoculum was transcriptionally detectable two days after exposure and "
  "was eliminated thereafter. The two outcomes are mirrored in the host "
  "transcriptome. Acquisition of the native symbiont proceeded almost "
  "silently, with three differentially expressed genes in the crude-sediment "
  "arm, while the rejected *Sedimenticola* provoked 103 genes, dominated by "
  "ubiquitin-ligase and autophagy-receptor transcripts, which returned to "
  "baseline as soon as the bacterium was cleared. **The host therefore "
  "discriminates between the two bacteria, and the discrimination is visible "
  "both in the symbiont counts and in the host response.**")

# ---------------------------------------------------------------- design
H("Experimental design")
P("Aposymbiotic or early-colonisation juvenile *Codakia orbicularis* were "
  "exposed to one of three treatments — a change of crude sediment, an "
  "enrichment derived from adult *Codakia*, or the free-living candidate "
  "symbiont *Sedimenticola thiotaurini* — alongside an untreated control. "
  "Juveniles were sampled 2, 4 and 8 days after the start of treatment "
  "(T1, T2, T3). Whole-body RNA from every juvenile pool was sequenced after "
  "rRNA depletion, capturing host and bacterial transcripts together "
  "(Table 1).")
TABLE(["Condition", "T1 (day 2)", "T2 (day 4)", "T3 (day 8)"],
      [["Untreated", 3, 3, 3], ["Crude sediment", 3, 2, 2],
       ["*Codakia* enrichment", 3, 3, 3], ["*Sedimenticola*", 3, 3, 3]],
      widths=[2.6, 1.3, 1.3, 1.3])
CAP("Table 1. Number of biological replicates (pools of juveniles) per "
    "condition and time point. Adult infection treatments (RRT, NRR) and "
    "positive controls (PLR, PRR) differ in rRNA content, mapping rate and "
    "duplication profile, indicating a different library chemistry; they are "
    "not analysed here.")

P("Reads were processed with UMI injection, fastp trimming, bowtie2 rRNA "
  "removal and STAR alignment against a competitive reference containing the "
  "host genome and the *Ca.* Thiodiazotropha endolucinida genome, then split "
  "by organism. Each condition × time point combination was modelled as one "
  "group in DESeq2 (~ group). Each treatment is compared with Untreated at "
  "the matched time point. Significance throughout is padj < 0.05 "
  "(Benjamini–Hochberg) with |log₂ fold change| > 1 unless stated otherwise.")

# ------------------------------------------------- symbiont establishment
H("1.  The native symbiont establishes; the inoculated one does not")
P("Reads assigned to *Ca.* Thiodiazotropha endolucinida increased over the "
  "experiment in the two sediment-derived treatments and were flat everywhere "
  "else. In the crude-sediment arm the mean rose from roughly 1,100 reads per "
  "sample at T1 to 4,000 at T3, and in the *Codakia* enrichment from about "
  "1,000 to 3,000. Untreated juveniles stayed at approximately 50 reads and "
  "*Sedimenticola*-exposed juveniles at about 150 throughout, with no "
  "trend (Fig. 1A). Against an untreated background of ~50, a stable "
  "20- to 80-fold excess that grows with time is the expected signature of a "
  "symbiont population replicating inside the host, rather than of transient "
  "ingestion.")
P("The inoculated bacterium behaved in the opposite way. Mapping the "
  "rRNA-depleted mRNA reads of the *Sedimenticola* and Untreated arms "
  "directly against the *Sedimenticola* genome alone shows a clear signal at "
  "T1 and its disappearance thereafter (Fig. 1B, Table 2). Untreated animals "
  "define the floor of host reads that cross-map onto conserved bacterial "
  "genes; that floor is effectively zero, so the entire T1 signal is "
  "attributable to the bacterium. Coverage breadth — the percentage of the "
  "4.0 Mb genome covered at least once — is the stronger evidence, because "
  "host cross-mapping concentrates on a few conserved loci whereas a real "
  "population spreads across the genome. Breadth was 1.62 % at T1, falling to "
  "0.07 % and 0.03 % at T2 and T3. All three T1 replicates carried the signal "
  "(807–3,042 reads; 0.56–3.34 % breadth).")
FIGURE("Fig1_symbiont_establishment.png", 6.6)
CAP("Figure 1. Symbiont acquisition in juvenile *Codakia orbicularis*. "
    "(A) Mean reads assigned to *Ca.* Thiodiazotropha endolucinida per "
    "sample, from the competitive-mapping split; note the logarithmic axis. "
    "(B) Focused mapping of the same libraries against the *Sedimenticola* "
    "genome alone (bowtie2 end-to-end, MAPQ ≥ 20). Bars show the percentage "
    "of the genome covered at ≥ 1×; labels give the mean mapped read count.")
TABLE(["Group", "Mapped reads", "% of mRNA reads", "Breadth (%)"],
      [["*Sedimenticola* T1", "1,707", "0.0068", "1.62"],
       ["*Sedimenticola* T2", "91", "0.0004", "0.07"],
       ["*Sedimenticola* T3", "42", "0.0002", "0.03"],
       ["Untreated T1", "0", "0.0000", "0.00"],
       ["Untreated T2", "6", "0.0000", "0.00"],
       ["Untreated T3", "3", "0.0000", "0.00"]],
      widths=[2.0, 1.5, 1.6, 1.4])
CAP("Table 2. Mapping of juvenile mRNA reads against the *Sedimenticola* "
    "genome. Means of three biological replicates. Breadth = percentage of "
    "the 4.0 Mb genome covered at ≥ 1× by reads with MAPQ ≥ 20.")

# ------------------------------------------------------- host response
H("2.  Acquisition is silent; rejection is not")
P("The host transcriptome separates the two outcomes sharply, and does so "
  "only at T1 (Fig. 2A). Relative to Untreated at the matched time point, the "
  "*Sedimenticola* arm differed in 103 genes (98 up), the *Codakia* "
  "enrichment in 35 (33 up), and the crude-sediment arm in 3. By T2 and T3 no "
  "treatment differed from Untreated by more than four genes. The crude-"
  "sediment arm is the most informative of the three: it is the treatment in "
  "which symbiont reads rose fastest, and it is the treatment with almost no "
  "host response at any time point. **Acquisition of the native symbiont is "
  "therefore not accompanied by a detectable transcriptional defence.**")
P("The two bacterial exposures were also compared with each other directly. "
  "At T1, 68 genes separated them — 59 higher in *Sedimenticola*, 9 higher in "
  "the enrichment — and at T2 and T3 the two arms were indistinguishable "
  "(0 and 0 genes; smallest padj at T2 was 0.42). Crossing this contrast with "
  "each arm's own comparison against Untreated assigns every gene to a source: "
  "47 are *Sedimenticola*-specific, 4 are enrichment-specific, and 17 are "
  "significant only in the direct contrast because each arm moved modestly in "
  "opposite directions (Fig. 5). No gene was significantly changed in both "
  "arms in opposite directions.")
FIGURE("Fig2_DE_counts.png", 6.6)
CAP("Figure 2. Magnitude of the host response. (A) Genes up-regulated "
    "relative to Untreated at the matched time point (padj < 0.05, "
    "|log₂FC| > 1). (B) Direct contrast between the two bacterial exposures "
    "at T1; the same contrast returns no genes at T2 or T3.")

# ------------------------------------------------------- modules
H("3.  Two opposing functional programmes")
P("Clustering the differentially expressed genes by their trajectory across "
  "all twelve condition × time-point groups gives ten patterns (Fig. 3). Two "
  "of them carry the biology, and they are activated by different treatments.")
P("**The rejection programme (P01, P03; peak at *Sedimenticola* T1).** P01 "
  "(144 genes) contains five E3 ubiquitin ligases — three of them of the RBR "
  "family — two E2 conjugating enzymes, four OTU-domain deubiquitinases and "
  "an autophagy receptor, and P03 (42 genes) adds two further E2 enzymes, a "
  "deubiquitinase, a TIR-domain protein and an NF-κB inhibitor. These are the "
  "components of ubiquitin-dependent intracellular degradation: RBR-family "
  "ligases coat cytosolic bacteria in ubiquitin, ubiquitin-binding autophagy "
  "receptors deliver the coated bacterium to the autophagosome, and OTU "
  "deubiquitinases edit the chains. GO enrichment of the genes up-regulated "
  "in *Sedimenticola* versus Untreated at T1 returns protein ubiquitination "
  "(GO:0016567; 4 genes, 12.8-fold, padj = 0.006) and ubiquitin-protein "
  "transferase activity (GO:0004842; 4 genes, 11.6-fold, padj = 0.006) as the "
  "strongest terms, which is the same signal reached independently.")
P("**The symbiosis-metabolism programme (P05; peak at *Codakia* enrichment "
  "T1).** P05 (30 genes) contains the alternative oxidase, an ammonium/urea "
  "transporter, a nitrate transporter, glucosamine–fructose-6-phosphate "
  "aminotransferase (GFAT, the rate-limiting enzyme of UDP-N-acetylglucosamine "
  "synthesis), a dual-oxidase maturation factor, an animal haem peroxidase and "
  "a netrin receptor UNC5. These are the functions a host needs in order to "
  "*hold* a sulfur-oxidising symbiont rather than to destroy one: respiration "
  "that continues when cytochrome c oxidase is inhibited by sulfide, nitrogen "
  "exchange, glycan and mucin precursors for the symbiont interface, and "
  "controlled epithelial ROS production. P04 (34 genes) has a similar shape "
  "but is led by *Sedimenticola*, and carries a second alternative oxidase, "
  "glutamine synthetase and Ets and bZIP transcription factors.")
FIGURE("Fig3_pattern_trajectories_log2FC.png", 6.9)
CAP("Figure 3. Mean trajectory of each expression pattern, expressed as log₂ "
    "fold change relative to Untreated at T1 rather than as a z-score, so the "
    "vertical axis is interpretable as effect size. n = number of genes.")
P("Plotting the two programmes side by side on the same scale shows that they "
  "are activated by different treatments and at the same time point (Fig. 4). "
  "The rejection module is red only in the *Sedimenticola* T1 row; the "
  "symbiosis-metabolism module is red only in the *Codakia* enrichment T1 row. "
  "Both return to baseline by T2.")
FIGURE("Fig4_opposing_modules.png", 6.9)
CAP("Figure 4. The two opposing modules across all twelve groups, as log₂ "
    "fold change relative to Untreated at T1. Genes are ordered by their "
    "response in the treatment that drives the module. White lines separate "
    "time points.")

H("4.  What distinguishes the two bacterial exposures")
P("The direct *Sedimenticola*-versus-enrichment contrast at T1 recovers the "
  "same two programmes without reference to the untreated control (Fig. 5). "
  "Among the 59 genes higher in *Sedimenticola* are three RBR-family E3 "
  "ligases (log₂FC 2.4–3.8 against Untreated), a RING-finger E3 ligase, two "
  "E2 conjugating enzymes, four OTU deubiquitinases and a TIR-domain protein, "
  "with the enrichment arm flat for all of them (log₂FC 0.04–0.69). Among the "
  "9 genes higher in the enrichment, the two with a genuine enrichment-"
  "specific response are the alternative oxidase (log₂FC +3.00 versus "
  "Untreated, against +0.10 in *Sedimenticola*) and the ammonium/urea "
  "transporter (+1.39 versus +0.03). This matters because the ubiquitin "
  "signal was previously supported only by comparison with untreated animals, "
  "where it could have reflected bacterial contact in general; it survives "
  "comparison with a second bacterial exposure, so it is specific to this "
  "bacterium.")
FIGURE("Fig5_Sed_vs_Enrich_T1.png", 5.4)
CAP("Figure 5. Each gene's response in the two bacterial arms, for the 68 "
    "genes that separate them at T1. The dashed diagonal marks an equal "
    "response in both arms; genes far from it respond to one exposure only. "
    "Colour gives the arm in which the gene is significant against Untreated.")

H("5.  Responses shared by all treatments")
P("Three patterns are not treatment-specific and should be read as handling "
  "or developmental effects. P02 (95 genes, including five papain-family "
  "peptidases and caveolins) rises between T1 and T3 in every arm including "
  "Untreated. P06 (28 genes; five aminoacyl-tRNA ligases and five HSP "
  "chaperones) declines in every arm but falls furthest in crude sediment, "
  "the only sign of a cost in that treatment. Untreated animals themselves "
  "changed in 39 genes between T1 and T3, which sets the floor for any "
  "cross-time comparison.")
P("Antibacterial effectors were expressed but did not differ from Untreated "
  "at any matched time point: no lysozyme, no antimicrobial peptides (0 of 8), "
  "no C-type lectins (0 of 33), no fibrinogen-related proteins (0 of 9) and "
  "no cathepsins (0 of 99) reached significance. The host appears to recognise "
  "and respond intracellularly without deploying extracellular killing.")

# ------------------------------------------------------- limitations
H("6.  Limitations and corrections")
P("**Corrections to the previous version of this report.** The gene set "
  "previously labelled TRAF/MyD88/IRAK was built with a regular expression "
  "that matched the string 'Pelle' inside 'pro-pelle-r'; every beta-propeller "
  "domain in the genome was counted as an IRAK/Pelle kinase. Of the genes in "
  "any expression pattern, exactly one is a genuine TRAF and none is a MyD88 "
  "or IRAK orthologue, so the statements that P03 contains TRAF/MyD88 genes "
  "and that P05 contains five TRAF/MyD88/IRAK signalling genes are withdrawn. "
  "All gene-set counts in this version use anchored patterns and are listed "
  "gene by gene in Table S5.")
P("**GO enrichment for the enrichment arm rests on single genes.** Each of "
  "the four functions reported previously — hexosamine biosynthesis, "
  "netrin/UNC5 signalling, alternative oxidase activity and ammonium "
  "transport — is supported by one gene in a background of one to three. "
  "These should be presented as gene-level observations, not as pathway "
  "enrichment. Two of them, the alternative oxidase and the ammonium "
  "transporter, are independently recovered by the direct contrast between "
  "the two bacterial arms, which is the stronger evidence.")
P("**Annotation is domain-level.** Gene models come from BRAKER and "
  "annotations from InterProScan, so 'RBR-family E3 ligase' is a family "
  "assignment rather than an identified orthologue; naming specific ligases "
  "would require reciprocal BLAST and phylogenetic placement. The autophagy "
  "receptor is the weakest link in the proposed mechanism (log₂FC 0.98) and "
  "is the single gene most worth confirming directly.")
P("**The symbiont counts are low in absolute terms.** The endolucinida "
  "signal rests on hundreds to low thousands of reads per sample out of "
  "13–18 million, consistent with whole-body tissue sampled during early "
  "colonisation. The trend across time and the contrast with the untreated "
  "and *Sedimenticola* arms are the evidence, not the absolute counts. "
  "Per-sample counts and a formal test of the time trend are still to be "
  "added (see below).")
P("**No histology.** The transcriptional signature is consistent with "
  "intracellular recognition and ubiquitin-dependent degradation, but nothing "
  "here demonstrates that the bacteria were ever intracellular. FISH on T1 "
  "animals from the *Sedimenticola* and crude-sediment arms would settle it "
  "and would be the natural companion experiment.")
P("One further caveat carried over from the earlier analysis: sequencing "
  "depth differs systematically between arms, with the crude-sediment samples "
  "shallower than the rest, and PC1 correlates with depth (r = −0.52, "
  "p = 0.0017). Sample CC12T3 breaks the naming convention of its arm and may "
  "be a pool; it leaves crude sediment with n = 2 at T3.")

H("7.  Outstanding items")
P("1.  Per-sample *Ca.* Thiodiazotropha endolucinida counts, so that Fig. 1A "
    "can show replicates and the increase over time can be tested formally "
    "rather than described from group means.\n"
    "2.  Confirmation of the *Sedimenticola* strain used as inoculum.\n"
    "3.  Whether CC12T3 is a pooled sample or a naming error.\n"
    "4.  The library kit used for the adult infection arm, if those samples "
    "are ever to be reconciled with the juveniles.\n"
    "5.  Optional: eggNOG annotation and BLAST of the unannotated "
    "high-effect genes (g7170 +4.8, g18667 +3.5, g4479 +2.5), and "
    "identification of the autophagy receptor g14205.")

doc.save(OUT)
print("wrote", OUT)
