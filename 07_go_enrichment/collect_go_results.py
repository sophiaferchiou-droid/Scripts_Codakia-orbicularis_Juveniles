#!/usr/bin/env python3
"""Collect the per-contrast GO enrichment tables into one Excel workbook.

Reads every  analysis/12_go/<contrast>_<geneset>_GO.csv  written by
run_go_all.sh and writes:

    analysis/12_go/Table_S_GO_enrichment.xlsx   README + Summary + All_significant
                                                + one sheet per contrast
    analysis/12_go/GO_enrichment_long.tsv       the same rows in one flat table

Standard library only - no pandas, no openpyxl. Runs under any python3 >= 3.8,
so the cluster's bare module is enough:

    module load Python/3.13.5-GCCcore-14.3.0
    cd /lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics
    python3 -I scripts/collect_go_results.py
"""

import csv
import re
import sys
import zipfile
from datetime import date
from pathlib import Path
from xml.sax.saxutils import escape

GO_DIR = Path("analysis/12_go")
XLSX = GO_DIR / "Table_S_GO_enrichment.xlsx"
LONG = GO_DIR / "GO_enrichment_long.tsv"
ALPHA = 0.05
CELL_MAX = 32000          # Excel's own limit is 32,767 characters
SHEET_MAX = 31            # and sheet names may not exceed 31

# Shorter sheet names, matching the contrast labels used in the manuscript.
SHORT = {
    "CrudeSed_vs_Untreated": "Crude_v_Untr",
    "EnrichCod_vs_Untreated": "Enrich_v_Untr",
    "Sedimenticola_vs_Untreated": "Sed_v_Untr",
    "CrudeSed": "Crude",
    "EnrichCod": "Enrich",
    "Sedimenticola": "Sed",
    "Untreated": "Untr",
}


# --------------------------------------------------------------------------
# A very small xlsx writer: a workbook is a zip of XML parts.
# --------------------------------------------------------------------------
def col_ref(i):
    """0-based column index to A, B, ... Z, AA, AB, ..."""
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def cell_xml(row, col, value):
    ref = f"{col_ref(col)}{row}"
    if value is None or value == "":
        return ""
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return f'<c r="{ref}"><v>{value!r}</v></c>'
    text = str(value)
    if len(text) > CELL_MAX:
        text = text[:CELL_MAX - 3] + "..."
    # Control characters are illegal in XML and do turn up in free-text
    # description fields.
    text = re.sub(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", "", text)
    return (f'<c r="{ref}" t="inlineStr" s="0">'
            f"<is><t xml:space=\"preserve\">{escape(text)}</t></is></c>")


def sheet_xml(rows, header=True):
    out = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
           '<worksheet xmlns="http://schemas.openxmlformats.org/'
           'spreadsheetml/2006/main"><sheetData>']
    for r, row in enumerate(rows, start=1):
        cells = "".join(cell_xml(r, c, v) for c, v in enumerate(row))
        style = ' s="1"' if (header and r == 1) else ""
        out.append(f'<row r="{r}"{style}>{cells}</row>')
    out.append("</sheetData></worksheet>")
    return "".join(out)


def write_xlsx(path, sheets):
    """sheets: list of (name, rows). rows: list of lists."""
    names, seen = [], set()
    for name, _ in sheets:
        n = re.sub(r"[\[\]:*?/\\]", "_", name)[:SHEET_MAX] or "Sheet"
        base, k = n, 2
        while n.lower() in seen:
            n = f"{base[:SHEET_MAX - 2]}_{k}"
            k += 1
        seen.add(n.lower())
        names.append(n)

    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Types xmlns="http://schemas.openxmlformats.org/'
                   'package/2006/content-types">'
                   '<Default Extension="rels" ContentType="application/'
                   'vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="xml" ContentType="application/xml"/>'
                   '<Override PartName="/xl/workbook.xml" ContentType='
                   '"application/vnd.openxmlformats-officedocument.'
                   'spreadsheetml.sheet.main+xml"/>'
                   '<Override PartName="/xl/styles.xml" ContentType='
                   '"application/vnd.openxmlformats-officedocument.'
                   'spreadsheetml.styles+xml"/>'
                   + "".join(
                       f'<Override PartName="/xl/worksheets/sheet{i}.xml" '
                       'ContentType="application/vnd.openxmlformats-'
                       'officedocument.spreadsheetml.worksheet+xml"/>'
                       for i in range(1, len(sheets) + 1))
                   + "</Types>")
        z.writestr("_rels/.rels",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Relationships xmlns="http://schemas.openxmlformats.org/'
                   'package/2006/relationships"><Relationship Id="rId1" '
                   'Type="http://schemas.openxmlformats.org/officeDocument/'
                   '2006/relationships/officeDocument" Target="xl/workbook.xml"'
                   "/></Relationships>")
        z.writestr("xl/workbook.xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<workbook xmlns="http://schemas.openxmlformats.org/'
                   'spreadsheetml/2006/main" xmlns:r="http://schemas.'
                   'openxmlformats.org/officeDocument/2006/relationships">'
                   "<sheets>"
                   + "".join(f'<sheet name="{escape(n)}" sheetId="{i}" '
                             f'r:id="rId{i}"/>'
                             for i, n in enumerate(names, start=1))
                   + "</sheets></workbook>")
        z.writestr("xl/_rels/workbook.xml.rels",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Relationships xmlns="http://schemas.openxmlformats.org/'
                   'package/2006/relationships">'
                   + "".join(
                       f'<Relationship Id="rId{i}" Type="http://schemas.'
                       'openxmlformats.org/officeDocument/2006/relationships/'
                       f'worksheet" Target="worksheets/sheet{i}.xml"/>'
                       for i in range(1, len(sheets) + 1))
                   + f'<Relationship Id="rId{len(sheets) + 1}" Type="http://'
                   'schemas.openxmlformats.org/officeDocument/2006/'
                   'relationships/styles" Target="styles.xml"/>'
                   "</Relationships>")
        z.writestr("xl/styles.xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<styleSheet xmlns="http://schemas.openxmlformats.org/'
                   'spreadsheetml/2006/main">'
                   '<fonts count="2"><font><sz val="11"/><name val="Calibri"/>'
                   '</font><font><b/><sz val="11"/><name val="Calibri"/>'
                   "</font></fonts>"
                   '<fills count="1"><fill><patternFill patternType="none"/>'
                   "</fill></fills>"
                   '<borders count="1"><border/></borders>'
                   '<cellStyleXfs count="1"><xf/></cellStyleXfs>'
                   '<cellXfs count="2"><xf fontId="0" applyAlignment="1">'
                   '<alignment vertical="top" wrapText="0"/></xf>'
                   '<xf fontId="1" applyFont="1"/></cellXfs>'
                   "</styleSheet>")
        for i, (_, rows) in enumerate(sheets, start=1):
            z.writestr(f"xl/worksheets/sheet{i}.xml", sheet_xml(rows))


# --------------------------------------------------------------------------
def num(x):
    """Numbers as numbers so Excel can sort and filter them."""
    if x is None or x == "" or x == "NA":
        return ""
    try:
        f = float(x)
    except ValueError:
        return x
    return int(f) if f.is_integer() and abs(f) < 1e15 else f


def shorten(contrast):
    s = contrast
    for long, short in SHORT.items():
        s = s.replace(long, short)
    return s


def main():
    if not GO_DIR.is_dir():
        sys.exit(f"{GO_DIR} not found. Run this from the project root, after "
                 f"bash scripts/run_go_all.sh")

    files = sorted(GO_DIR.glob("*_GO.csv"))
    if not files:
        sys.exit(f"No *_GO.csv in {GO_DIR}. Run: bash scripts/run_go_all.sh")

    tables, summary, allsig = {}, [], []
    header = None

    for f in files:
        contrast, _, gene_set = f.stem[:-3].rstrip("_").rpartition("_")
        if not contrast:                       # filename without a gene set
            contrast, gene_set = f.stem[:-3].rstrip("_"), "all"
        with f.open(newline="") as fh:
            rows = list(csv.reader(fh))
        if not rows:
            continue
        head, body = rows[0], rows[1:]
        header = header or head
        try:
            j_padj = head.index("padj")
        except ValueError:
            j_padj = None

        conv = [[num(v) for v in r] for r in body]
        n_sig = sum(1 for r in conv
                    if j_padj is not None and isinstance(r[j_padj], float)
                    and r[j_padj] < ALPHA)

        key = contrast
        tables.setdefault(key, []).append((gene_set, head, conv))
        summary.append([shorten(contrast), gene_set, len(conv), n_sig, f.name])
        for r in conv:
            if j_padj is not None and isinstance(r[j_padj], float) \
                    and r[j_padj] < ALPHA:
                allsig.append([shorten(contrast), gene_set] + r)

    readme = [
        ["Table S_. GO term enrichment"],
        [""],
        ["Generated", date.today().isoformat()],
        ["Source", str(GO_DIR.resolve())],
        ["Files read", len(files)],
        [""],
        ["Method", "Hypergeometric test of GO terms mapped from InterPro "
                   "domains (InterPro2GO), Benjamini-Hochberg corrected. The "
                   "background is the set of genes passing DESeq2 independent "
                   "prefiltering in the same contrast. Terms are tested "
                   "independently; the GO hierarchy is not propagated, so a "
                   "parent term is not credited with its children's genes."],
        ["Significance", f"padj < {ALPHA}"],
        ["Gene sets", "up = significantly up-regulated genes; down = "
                      "significantly down-regulated; all = both directions "
                      "together."],
        [""],
        ["Sheets", "Summary - terms tested and terms enriched per contrast "
                   "and gene set."],
        ["", "All_significant - every enriched term, all contrasts pooled."],
        ["", "One sheet per contrast, gene sets stacked."],
        [""],
        ["Columns", "go - GO identifier and name."],
        ["", "n_sig / n_bg - genes carrying the term in the gene set and in "
             "the background."],
        ["", "n_sig_tot / n_bg_tot - sizes of the gene set and background."],
        ["", "expected - genes expected under the null; fold - n_sig divided "
             "by expected."],
        ["", "pvalue / padj - raw and Benjamini-Hochberg corrected."],
        ["", "genes - the gene identifiers carrying the term."],
        ["", "example_domains - representative InterPro domains behind it."],
    ]

    sheets = [("README", readme),
              ("Summary", [["contrast", "gene_set", "terms_tested",
                            f"terms_padj_lt_{ALPHA}", "source_file"]]
               + sorted(summary))]
    if allsig and header:
        sheets.append(("All_significant",
                       [["contrast", "gene_set"] + header] + allsig))
    for contrast in sorted(tables):
        rows = [["gene_set"] + tables[contrast][0][1]]
        for gene_set, _, body in sorted(tables[contrast]):
            rows += [[gene_set] + r for r in body]
        sheets.append((shorten(contrast), rows))

    write_xlsx(XLSX, sheets)

    with LONG.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["contrast", "gene_set"] + (header or []))
        for contrast in sorted(tables):
            for gene_set, _, body in sorted(tables[contrast]):
                for r in body:
                    w.writerow([shorten(contrast), gene_set] + r)

    print(f"{XLSX}  ({len(sheets)} sheets from {len(files)} files)")
    print(f"{LONG}")
    print()
    print(f"{'contrast':<22}{'set':<6}{'tested':>8}{'enriched':>10}")
    for row in sorted(summary):
        print(f"{row[0]:<22}{row[1]:<6}{row[2]:>8}{row[3]:>10}")


if __name__ == "__main__":
    main()
