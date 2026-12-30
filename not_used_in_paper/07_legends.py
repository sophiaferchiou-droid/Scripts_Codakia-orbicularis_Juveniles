#!/usr/bin/env python3
"""Figure legends for Figures 1-5, as a Word file ready to paste."""
import re
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

OUT = "/home/claude/paper_out/Codakia_figure_legends.docx"

doc = Document()
st = doc.styles["Normal"]
st.font.name = "Arial"; st.font.size = Pt(10)
st.paragraph_format.space_after = Pt(10)
st.paragraph_format.line_spacing = 1.3
for s in doc.sections:
    s.left_margin = s.right_margin = Inches(1.0)


def para(text, space_after=10):
    """**bold**, *italic*."""
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after = Pt(space_after)
    for tok in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*)", text):
        if not tok:
            continue
        if tok.startswith("**"):
            r = p.add_run(tok[2:-2]); r.bold = True
        elif tok.startswith("*"):
            r = p.add_run(tok[1:-1]); r.italic = True
        else:
            r = p.add_run(tok)
    return p


h = doc.add_paragraph()
r = h.add_run("Figure legends"); r.bold = True; r.font.size = Pt(13)
n = doc.add_paragraph()
r = n.add_run("Juvenile Codakia orbicularis, dual RNA-seq. "
              "T1, T2 and T3 denote 2, 4 and 8 days after the start of "
              "treatment throughout.")
r.font.size = Pt(9); r.font.color.rgb = RGBColor(0x66, 0x66, 0x66)

L = [
# ---------------------------------------------------------------- Fig 1
"**Figure 1. Juvenile *Codakia orbicularis* acquire their native symbiont "
"from sediment but eliminate an inoculated non-native relative.** "
"**(A)** Coverage of the *Ca.* Thiodiazotropha endolucinida genome (4.49 Mb) "
"by deduplicated RNA-seq reads, expressed as the percentage of the genome "
"covered at least once and plotted on a logarithmic scale. Points are "
"individual biological replicates (pools of juveniles; n = 3 per group, "
"except crude sediment at T2 and T3, n = 2); lines connect group means. The "
"dashed line marks the mean coverage of the adult positive controls (88 %), "
"which shows the signal a fully established symbiont population gives on the "
"same pipeline, and therefore that the juvenile values are not a detection "
"limit. Both sediment-derived treatments lie 50- to 100-fold above the "
"untreated background, whereas *Sedimenticola*-exposed juveniles are "
"statistically indistinguishable from untreated animals (Mann–Whitney, "
"pooled across time points: crude sediment p = 0.0002; *Codakia* enrichment "
"p = 0.0004; *Sedimenticola* p = 0.93). **(B)** Reads mapped against the "
"*Sedimenticola thiotaurini* genome alone (bowtie2, end-to-end, MAPQ ≥ 20), "
"shown as group means of three biological replicates with the mean read "
"count above each bar. The untreated arm defines the floor of host reads "
"that cross-map onto conserved bacterial genes; that floor is effectively "
"zero, so the entire day-2 signal is attributable to the inoculum.",

# ---------------------------------------------------------------- Fig 2
"**Figure 2. The host transcriptional response is confined to day 2 and is "
"largest against the bacterium that is rejected.** "
"**(A)** Number of host genes significantly up-regulated relative to "
"untreated juveniles at the matched time point (DESeq2, Wald test, "
"Benjamini–Hochberg padj < 0.05 and |log₂ fold change| > 1). Values are "
"printed above each bar. The crude-sediment arm carries the highest native "
"symbiont load yet differs from untreated animals in a single gene, while "
"the *Sedimenticola* arm carries none and differs in 98. **(B)** Genes "
"separating the two bacterial exposures from each other in a direct contrast "
"at T1, by the arm in which expression is higher. The same contrast returns "
"no significant genes at T2 or T3 (smallest padj at T2 = 0.42), so the two "
"treatments are transcriptionally indistinguishable once the inoculum has "
"been cleared.",

# ---------------------------------------------------------------- Fig 3
"**Figure 3. Differentially expressed genes resolve into ten temporal "
"patterns, two of which are treatment-specific.** "
"The 424 genes differentially expressed in any contrast were clustered by "
"their trajectory across the twelve condition × time-point groups. Each "
"panel shows one pattern, with the mean log₂ fold change of its member genes "
"relative to untreated juveniles at T1; n gives the number of genes, and the "
"subtitle names the functions most represented in it. Expressing the "
"trajectories as log₂ fold change rather than as row-scaled z-scores keeps "
"the vertical axis interpretable as effect size. P01 and P03 peak in the "
"*Sedimenticola* arm at T1 and P05 peaks in the *Codakia* enrichment arm at "
"T1; all return to baseline by T2. P02 and P06 change over time in every "
"arm, including untreated animals, and are therefore handling or "
"developmental effects rather than treatment responses.",

# ---------------------------------------------------------------- Fig 4
"**Figure 4. Two opposing functional programmes are induced by different "
"treatments at the same time point.** "
"Expression of the genes making up each module across all twelve condition "
"× time-point groups, as log₂ fold change relative to untreated juveniles "
"at T1. Left: the rejection module (18 genes) — E3 ubiquitin ligases "
"including three of the RBR family, E2 conjugating enzymes, OTU-domain "
"deubiquitinases, an autophagy receptor, TIR-domain proteins and an NF-κB "
"inhibitor. Right: the symbiosis-metabolism module (10 genes) — alternative "
"oxidases, ammonium/urea and nitrate transporters, glutamine synthetase, "
"glucosamine–fructose-6-phosphate aminotransferase, a dual-oxidase "
"maturation factor, an animal haem peroxidase and a netrin receptor. Genes "
"are ordered by their response in the treatment that drives the module; "
"white lines separate time points; row labels are coloured by treatment. The "
"rejection module is induced only in the *Sedimenticola* arm at T1 and the "
"symbiosis-metabolism module only in the *Codakia* enrichment arm at T1, and "
"both return to baseline by T2. Module membership was assigned from "
"InterProScan domain annotations; gene-level membership is given in "
"Table S5.",

# ---------------------------------------------------------------- Fig 5
"**Figure 5. The two bacterial exposures diverge at day 2, and the "
"divergence is driven almost entirely by *Sedimenticola*.** "
"Each point is one of the 68 genes that significantly separate the two "
"bacterial arms in a direct contrast at T1 (padj < 0.05 and |log₂ fold "
"change| > 1), plotted by its response in each arm relative to untreated "
"juveniles. The dashed diagonal marks an equal response in both arms, so "
"distance from it measures how treatment-specific a gene is. Colour gives "
"the arm in which the gene is itself significant against untreated animals: "
"47 are *Sedimenticola*-specific, 4 are enrichment-specific, and 17 reach "
"significance only in the direct contrast because each arm moved modestly in "
"opposite directions. Selected genes are labelled. Note that the autophagy "
"receptor is coloured as neither-arm-specific because its fold change "
"against untreated animals (log₂FC = 0.98) falls just below the threshold, "
"despite being highly significant (padj = 1 × 10⁻⁶).",
]

for t in L:
    para(t)

doc.add_paragraph()
f = doc.add_paragraph()
r = f.add_run(
    "Note on nomenclature: 'Ca.' is italicised and the taxon name left in "
    "roman, following ICSP usage. If the target journal italicises the whole "
    "name, change it consistently throughout.")
r.font.size = Pt(8.5); r.font.color.rgb = RGBColor(0x66, 0x66, 0x66)

doc.save(OUT)
print("wrote", OUT)
