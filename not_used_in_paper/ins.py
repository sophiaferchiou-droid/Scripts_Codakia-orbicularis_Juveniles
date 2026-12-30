#!/usr/bin/env python3
import re

DOC = 'unpacked/word/document.xml'
d = open(DOC).read()

RPR = '<w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:cs="Arial"/>'

def run(text, bold=False, ital=False):
    rpr = RPR + ('<w:b/><w:bCs/>' if bold else '') + ('<w:i/><w:iCs/>' if ital else '')
    text = text.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
    return ('<w:r><w:rPr>' + rpr + '</w:rPr>'
            '<w:t xml:space="preserve">' + text + '</w:t></w:r>')

def runs(spec):
    """spec: list of (text, bold, ital)"""
    return ''.join(run(t, b, i) for t, b, i in spec)

def para(spec, just=True):
    ppr = '<w:pPr>' + ('<w:jc w:val="both"/>' if just else '') + \
          '<w:rPr>' + RPR + '</w:rPr></w:pPr>'
    return '<w:p>' + ppr + runs(spec) + '</w:p>'

def empty():
    return '<w:p><w:pPr><w:jc w:val="both"/><w:rPr>' + RPR + '</w:rPr></w:pPr></w:p>'

# ---- italic-aware shorthand: *Sedimenticola* markers ------------------------
def mk(text, bold=False):
    out = []
    for i, chunk in enumerate(text.split('*')):
        if chunk:
            out.append((chunk, bold, i % 2 == 1))
    return out

# ---------------------------------------------------------------------------
H = mk('*Sedimenticola* is detected at T1 and cleared by T2: the host rejected '
       'the inoculum.', bold=True)

P1 = mk('To test whether the inoculated bacterium was actually present in the '
        'juveniles, the rRNA-depleted mRNA reads of the *Sedimenticola* and '
        'Untreated arms were mapped directly against the *Sedimenticola* genome '
        'alone (bowtie2, end-to-end, MAPQ ≥ 20). The Untreated animals define '
        'the floor of host reads that cross-map onto conserved bacterial genes, so '
        'only the excess above that floor is evidence of the bacterium. Alongside '
        'read counts we measured coverage breadth, the percentage of the 4.0 Mb '
        'genome covered at least once, which separates a real population (reads '
        'spread across the genome) from cross-mapping (reads piled onto a few '
        'conserved loci).')

P2 = mk('*Sedimenticola* was detectable only at T1. Mapped reads averaged 1,707 '
        'per sample (0.007 % of mRNA reads) spread over 1.62 % of the genome, '
        'against a complete absence in the matched Untreated controls (0–1 reads, '
        '0.00 % breadth). All three T1 replicates carried the signal (807–3,042 '
        'reads; 0.56–3.34 % breadth). By T2 it had fallen about 19-fold (91 reads, '
        '0.07 % breadth) and by T3 it was indistinguishable from the untreated '
        'background (42 reads, 0.03 % breadth, against 3 reads in Untreated_T3) '
        '(Table 2).')

P3 = mk('The bacterium therefore reached the juveniles and was transcriptionally '
        'detectable two days after exposure, but it did not establish: by day 4 it '
        'was essentially gone and by day 8 it was absent. The host rejected the '
        'inoculum rather than acquiring it. This matches the host response exactly '
        'in time. The 103 differentially expressed genes, the '
        '*Sedimenticola*-specific patterns P03 and P07, and the GO signal for '
        'protein ubiquitination are all confined to T1 and return to baseline by '
        'T2. The transcriptional response is thus the signature of recognition and '
        'clearance, not of colonization, which is also consistent with the absence '
        'of *Ca.* Thiodiazotropha endolucinida transcripts in these animals.')

CAP = (mk('Table 2. Mapping of juvenile mRNA reads against the *Sedimenticola* '
          'genome.', bold=True)
       + mk(' Means of three biological replicates per group. Breadth = percentage '
            'of the 4.0 Mb genome covered at ≥ 1× by reads with MAPQ ≥ 20. '
            'The Untreated groups define the host cross-mapping floor.'))

# ---- table ----------------------------------------------------------------
COLS = [2800, 1400, 1400, 1301]

def cell(spec, w, bold=False, center=False):
    ppr = ('<w:pPr><w:spacing w:after="60" w:line="278" w:lineRule="auto"/>'
           + ('<w:jc w:val="center"/>' if center else '')
           + '<w:rPr>' + RPR + ('<w:b/><w:bCs/>' if bold else '') + '</w:rPr></w:pPr>')
    return ('<w:tc><w:tcPr><w:tcW w:w="%d" w:type="dxa"/><w:vAlign w:val="center"/>'
            '</w:tcPr><w:p>' % w + ppr + runs(spec) + '</w:p></w:tc>')

def row(cells, bold=False):
    out = '<w:tr>'
    for j, c in enumerate(cells):
        out += cell(c, COLS[j], bold=bold, center=(j > 0))
    return out + '</w:tr>'

HEAD = ['Group', 'Mapped reads', '% of mRNA reads', 'Breadth (%)']
DATA = [
    ('*Sedimenticola* T1', '1,707', '0.0068', '1.62'),
    ('*Sedimenticola* T2', '91',    '0.0004', '0.07'),
    ('*Sedimenticola* T3', '42',    '0.0002', '0.03'),
    ('Untreated T1',       '0',     '0.0000', '0.00'),
    ('Untreated T2',       '6',     '0.0000', '0.00'),
    ('Untreated T3',       '3',     '0.0000', '0.00'),
]

tbl = ('<w:tbl><w:tblPr><w:tblStyle w:val="TableGrid"/>'
       '<w:tblW w:w="6901" w:type="dxa"/>'
       '<w:tblLook w:val="04A0" w:firstRow="1" w:lastRow="0" w:firstColumn="1"'
       ' w:lastColumn="0" w:noHBand="0" w:noVBand="1"/></w:tblPr><w:tblGrid>'
       + ''.join('<w:gridCol w:w="%d"/>' % c for c in COLS) + '</w:tblGrid>')
tbl += row([mk(h, bold=True) for h in HEAD], bold=True)
for r in DATA:
    tbl += row([mk(r[0])] + [[(v, False, False)] for v in r[1:]])
tbl += '</w:tbl>'

NEW = (para(H) + para(P1) + empty() + para(P2) + empty() + para(P3) + empty()
       + para(CAP) + empty() + tbl + empty())

# ---- splice in before the "Which genes are significantly..." paragraph -----
i = d.find('Which genes are significantly')
assert i > 0
s = d.rfind('<w:p ', 0, i)
assert s > 0
d = d[:s] + NEW + d[s:]
open(DOC, 'w').write(d)
print('inserted at offset', s)
