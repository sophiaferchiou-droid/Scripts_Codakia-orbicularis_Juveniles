#!/usr/bin/env python3
"""
Build one master annotation table per gene, combining InterProScan domains with
Swiss-Prot best hits.

The two annotations are NOT merged by e-value: an InterPro e-value comes from a
domain HMM and a Swiss-Prot e-value from a local alignment against a sequence
database, so comparing them numerically is meaningless. Both are kept in full,
and a single `best_label` column is derived by a fixed precedence rule that is
stated in the output and can be quoted in the methods:

  1. Swiss-Prot description, when the hit is strong (E <= SPROT_EVAL, default
     1e-10) and is not an uncharacterised/hypothetical entry.   -> swissprot
  2. InterProScan domain description, when present.             -> interpro
  3. A weak Swiss-Prot hit, if that is all there is.            -> swissprot_weak
  4. Otherwise "unannotated".                                   -> none

Rationale: Swiss-Prot names a protein, InterPro names a fold. Where Swiss-Prot
is confident it gives the more informative label (e.g. "Big defensin" rather
than "Myotoxin/Anemone neurotoxin domain superfamily"); where it is not, the
domain is the safer statement.

IMPORTANT: use `best_label` for display only - figure labels, tables, reading
through a gene list. Gene-set and category membership should continue to be
defined on the InterPro columns, or on both sources explicitly, not on
`best_label`, whose composition varies from gene to gene.

Usage
-----
  python3 12_merge_annotation.py \
      --sprot    analysis/11_blastp_swissprot/sprot_best_hit.tsv \
      --interpro analysis/09_deseq2_main/annotated/Sedimenticola_vs_Untreated_T1.annotated.csv \
      --out      analysis/11_blastp_swissprot/gene_annotation_master.tsv

--interpro accepts either one of the *.annotated.csv DE tables (which carry the
columns db/accession/description/interpro/interpro_desc/evalue) or a plain
InterProScan TSV; the format is detected automatically.
"""

import argparse
import csv
import re
import sys
from collections import OrderedDict

SPROT_EVAL = 1e-10
VAGUE = re.compile(r"uncharacteri[sz]ed|hypothetical|putative uncharacteri",
                   re.IGNORECASE)


def na(v):
    """Normalise the several ways 'missing' is spelled in these files."""
    if v is None:
        return ""
    v = v.strip().strip('"')
    return "" if v.upper() in ("", "NA", "NAN", "NONE", "-") else v


# The blastp script writes pident/evalue/bitscore; older or hand-made versions
# may prefix them. Normalise so the rest of the code sees one set of names.
SPROT_ALIAS = {"pident": "sprot_pident", "evalue": "sprot_evalue",
               "bitscore": "sprot_bitscore", "acc": "sprot_acc",
               "gene": "sprot_gene", "desc": "sprot_desc",
               "qseqid": "protein_id"}


def read_sprot(path):
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            row = {SPROT_ALIAS.get(k, k): v for k, v in r.items() if k}
            g = na(row.get("gene_id"))
            if g:
                out[g] = row
    if out:
        missing = [c for c in ("sprot_desc", "sprot_evalue")
                   if c not in next(iter(out.values()))]
        if missing:
            sys.exit(f"ERROR: {path} lacks column(s) {missing}. "
                     f"Found: {sorted(next(iter(out.values())))}")
    return out


def read_interpro(path):
    """Accept an annotated DE csv or a raw InterProScan tsv."""
    with open(path, newline="") as fh:
        head = fh.readline()
    delim = "\t" if head.count("\t") > head.count(",") else ","
    out = {}
    with open(path, newline="") as fh:
        rdr = csv.DictReader(fh, delimiter=delim)
        cols = rdr.fieldnames or []
        if "gene_id" in cols and "interpro_desc" in cols:
            for r in rdr:                      # annotated DE table
                g = na(r.get("gene_id"))
                if g and g not in out:
                    out[g] = {
                        "db":       na(r.get("db")),
                        "acc":      na(r.get("accession")),
                        "desc":     na(r.get("description")),
                        "interpro": na(r.get("interpro")),
                        "ip_desc":  na(r.get("interpro_desc")),
                        "evalue":   na(r.get("evalue")),
                    }
        else:                                   # raw InterProScan output
            fh.seek(0)
            for row in csv.reader(fh, delimiter="\t"):
                if len(row) < 6:
                    continue
                g = re.sub(r"\.t\d+$", "", na(row[0]))
                if not g or g in out:
                    continue
                out[g] = {
                    "db": na(row[3]), "acc": na(row[4]), "desc": na(row[5]),
                    "interpro": na(row[11]) if len(row) > 11 else "",
                    "ip_desc":  na(row[12]) if len(row) > 12 else "",
                    "evalue":   na(row[8]) if len(row) > 8 else "",
                }
    return out


def choose(ip, sp):
    """Apply the precedence rule. Returns (label, source)."""
    sp_desc = na(sp.get("sprot_desc")) if sp else ""
    sp_gene = na(sp.get("sprot_gene")) if sp else ""
    ip_desc = na(ip.get("ip_desc")) if ip else ""
    ip_any = ip_desc or (na(ip.get("desc")) if ip else "")

    ev = None
    if sp:
        try:
            ev = float(na(sp.get("sprot_evalue")) or "nan")
        except ValueError:
            ev = None

    strong = (sp_desc and ev is not None and ev <= SPROT_EVAL
              and not VAGUE.search(sp_desc))
    if strong:
        return (f"{sp_desc} ({sp_gene})" if sp_gene else sp_desc), "swissprot"
    if ip_any:
        return ip_any, "interpro"
    if sp_desc:
        return sp_desc, "swissprot_weak"
    return "unannotated", "none"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sprot", required=True)
    ap.add_argument("--interpro", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sprot-evalue", type=float, default=SPROT_EVAL)
    a = ap.parse_args()

    globals()["SPROT_EVAL"] = a.sprot_evalue

    sp = read_sprot(a.sprot)
    ip = read_interpro(a.interpro)
    def sort_key(g):
        m = re.fullmatch(r"g(\d+)", g)
        return (0, int(m.group(1)), "") if m else (1, 0, g)

    genes = sorted(set(sp) | set(ip), key=sort_key)

    cols = ["gene_id", "tested", "interpro_db", "interpro_acc", "interpro_desc",
            "interpro_entry", "interpro_evalue", "sprot_acc", "sprot_gene",
            "sprot_desc", "sprot_pident", "sprot_evalue", "sprot_bitscore",
            "best_label", "best_source"]

    counts = OrderedDict((k, 0) for k in
                         ("swissprot", "interpro", "swissprot_weak", "none"))
    both = ip_only = sp_only = 0

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for g in genes:
            i, s = ip.get(g), sp.get(g)
            has_i = bool(i and (na(i.get("ip_desc")) or na(i.get("desc"))))
            has_s = bool(s and na(s.get("sprot_desc")))
            both += has_i and has_s
            ip_only += has_i and not has_s
            sp_only += has_s and not has_i

            label, source = choose(i, s)
            counts[source] += 1
            w.writerow([
                g,
                "yes" if i else "no",
                na(i.get("db")) if i else "", na(i.get("acc")) if i else "",
                na(i.get("ip_desc")) if i else "",
                na(i.get("interpro")) if i else "",
                na(i.get("evalue")) if i else "",
                na(s.get("sprot_acc")) if s else "",
                na(s.get("sprot_gene")) if s else "",
                na(s.get("sprot_desc")) if s else "",
                na(s.get("sprot_pident")) if s else "",
                na(s.get("sprot_evalue")) if s else "",
                na(s.get("sprot_bitscore")) if s else "",
                label, source,
            ])

    n = len(genes)
    print(f"genes written          : {n}")
    print(f"  in the tested set    : {sum(1 for g in genes if g in ip)}")
    print(f"  Swiss-Prot hit only  : {sp_only}")
    print(f"  InterPro only        : {ip_only}")
    print(f"  both                 : {both}")
    print(f"  neither              : {n - both - ip_only - sp_only}")
    print("\nbest_label source:")
    for k, v in counts.items():
        print(f"  {k:<16} {v:>7}  ({100*v/n:.1f}%)")
    print(f"\nwritten to {a.out}")


if __name__ == "__main__":
    main()
