#!/usr/bin/env python3
"""
Prepare the tables the circular comparison figure needs.

There is no nucleotide synteny between these genomes (fastANI below its floor,
no minimap2 block surviving 1 kb at 70%), so the links are drawn between the
coordinates of 1:1 orthologous proteins instead. That also makes the figure
answer a sharper question than a nucleotide plot would: whether gene order is
conserved at all between a symbiont and a free-living relative.

Thiodiazotropha is 55 WGS contigs and Sedimenticola is closed, so the contigs
are ordered by the median position of their orthologues on the Sedimenticola
chromosome. Contigs with no orthologue follow, largest first.

Usage, from the project root:
  python3 scripts/22_circos_prep.py \
      --dir       analysis/40_genome_comparison \
      --endo-fna  references/Comparisons_Sed_Endo/Endolucinida_Ref/Endolucinida_genomic.fna \
      --sed-fna   references/Comparisons_Sed_Endo/Setimenticola_genomic.fna

  The endo FASTA is isolate P32 (PacBio, 4 contigs). Gene coordinates come
  from genes_endolucinida.tsv, written by 20_compare_genomes.sh, whose contig
  names were mapped there from contig_1..contig_4 to the CDXHCG accessions
  used in this FASTA - so the two agree without further translation.
"""

import argparse, csv, os, sys
from collections import defaultdict
from statistics import median

ENDO = "Thiodiazotropha_endolucinida"
SED  = "Sedimenticola_thiotaurini"


def read_fasta_lengths_gc(path, window):
    """Contig length, and GC fraction plus GC skew in non-overlapping windows.

    GC skew is (G - C) / (G + C). On a closed chromosome it flips sign at the
    replication origin and terminus, which is why published bacterial circos
    plots almost always carry it."""
    lengths, win = {}, []
    cid, chunks = None, []

    def flush():
        if cid is None:
            return
        s = "".join(chunks)
        lengths[cid] = len(s)
        for i in range(0, len(s), window):
            seg = s[i:i + window]
            if len(seg) < window // 2:
                continue
            g = seg.count("G") + seg.count("g")
            c = seg.count("C") + seg.count("c")
            at = sum(seg.count(x) for x in "ATat")
            if g + c + at:
                skew = (g - c) / (g + c) if (g + c) else 0.0
                win.append((cid, i, i + len(seg), (g + c) / (g + c + at), skew))

    for line in open(path):
        if line.startswith(">"):
            flush(); cid = line[1:].split()[0]; chunks = []
        else:
            chunks.append(line.strip())
    flush()
    return lengths, win


def read_genes(path):
    out = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                out.append((r["contig"], int(r["start"]), int(r["end"]),
                            r["protein_id"], r.get("gene", ""),
                            r.get("product", ""), r.get("strand", "+")))
            except (ValueError, KeyError):
                continue
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--endo-fna", required=True)
    ap.add_argument("--sed-fna", required=True)
    ap.add_argument("--window", type=int, default=5000)
    ap.add_argument("--min-contig", type=int, default=0,
                    help="drop contigs shorter than this from the figure")
    a = ap.parse_args()
    D = a.dir

    for f in ("genes_endolucinida.tsv", "genes_sedimenticola.tsv",
              "rbh_orthologues.tsv"):
        if not os.path.exists(os.path.join(D, f)):
            sys.exit(f"ERROR: {f} not found in {D}. Run 20_compare_genomes.sh first.")

    endo_len, endo_gc = read_fasta_lengths_gc(a.endo_fna, a.window)
    sed_len,  sed_gc  = read_fasta_lengths_gc(a.sed_fna,  a.window)
    endo_genes = read_genes(os.path.join(D, "genes_endolucinida.tsv"))
    sed_genes  = read_genes(os.path.join(D, "genes_sedimenticola.tsv"))
    print(f"  {ENDO}: {len(endo_len)} contigs, {sum(endo_len.values()):,} bp, "
          f"{len(endo_genes)} CDS")
    print(f"  {SED}: {len(sed_len)} sequences, {sum(sed_len.values()):,} bp, "
          f"{len(sed_genes)} CDS")

    pos_e = {g[3]: (g[0], (g[1] + g[2]) // 2) for g in endo_genes}
    pos_s = {g[3]: (g[0], (g[1] + g[2]) // 2) for g in sed_genes}

    # category per protein, if 20_compare_genomes.sh produced one
    cat = {}
    fc = os.path.join(D, "functional_categories.tsv")
    if os.path.exists(fc):
        with open(fc) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                cat[r["protein_id"]] = r["category"]

    links, missing = [], 0
    with open(os.path.join(D, "rbh_orthologues.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s, e = r["sed_protein"], r["endo_protein"]
            if s not in pos_s or e not in pos_e:
                missing += 1
                continue
            sc, sp = pos_s[s]; ec, ep = pos_e[e]
            links.append((ec, ep, sc, sp, float(r["pident"]), e, s,
                          cat.get(e) or cat.get(s) or ""))
    print(f"  orthologue links: {len(links)}"
          + (f" ({missing} dropped, protein not in the GFF)" if missing else ""))

    # Order the Thiodiazotropha contigs by where their orthologues sit on the
    # Sedimenticola chromosome, so the links fan out instead of criss-crossing.
    by_contig = defaultdict(list)
    for ec, ep, sc, sp, *_ in links:
        by_contig[ec].append(sp if sc == max(sed_len, key=sed_len.get) else sp)
    rank = {}
    for c, v in by_contig.items():
        rank[c] = median(v)
    placed   = sorted(rank, key=lambda c: rank[c])
    unplaced = sorted((c for c in endo_len if c not in rank),
                      key=lambda c: -endo_len[c])
    endo_order = placed + unplaced
    sed_order  = sorted(sed_len, key=lambda c: -sed_len[c])
    print(f"  contigs ordered by orthologue position: {len(placed)}; "
          f"with no orthologue: {len(unplaced)}")

    keep = {c for c in endo_len if endo_len[c] >= a.min_contig} | set(sed_len)

    def w(name, header, rows):
        p = os.path.join(D, name)
        with open(p, "w") as fh:
            fh.write("\t".join(header) + "\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
        print(f"    {name}: {len(rows)} rows")

    w("circos_karyotype.tsv", ["genome", "contig", "length", "order"],
      [(ENDO, c, endo_len[c], i) for i, c in enumerate(endo_order) if c in keep] +
      [(SED,  c, sed_len[c],  i) for i, c in enumerate(sed_order)  if c in keep])

    w("circos_gc.tsv", ["genome", "contig", "start", "end", "gc", "skew"],
      [(ENDO,) + t for t in endo_gc if t[0] in keep] +
      [(SED,)  + t for t in sed_gc  if t[0] in keep])

    # Forward and reverse strands separately: published bacterial circos plots
    # conventionally show the two coding strands as facing tracks.
    dens = []
    for genes, lens, g in ((endo_genes, endo_len, ENDO), (sed_genes, sed_len, SED)):
        fwd, rev = defaultdict(int), defaultdict(int)
        for rec in genes:
            c, st = rec[0], (rec[1] // a.window) * a.window
            (rev if rec[6] == "-" else fwd)[(c, st)] += 1
        for key in sorted(set(fwd) | set(rev)):
            c, st = key
            if c in keep:
                dens.append((g, c, st, min(st + a.window, lens[c]),
                             fwd.get(key, 0), rev.get(key, 0),
                             fwd.get(key, 0) + rev.get(key, 0)))
    w("circos_gene_density.tsv",
      ["genome", "contig", "start", "end", "n_fwd", "n_rev", "n_genes"], dens)

    w("circos_links.tsv",
      ["endo_contig", "endo_pos", "sed_contig", "sed_pos", "pident",
       "endo_protein", "sed_protein", "category"],
      [l for l in links if l[0] in keep and l[2] in keep])

    # ---- per-gene identity to the other genome -------------------------
    # For the genome-atlas figure: every gene of one genome with the percent
    # identity of its best hit in the other, or nothing where there is no hit.
    # Taken from the DIAMOND runs rather than from the reciprocal best hits,
    # because a one-sided best hit is what "does this gene have a counterpart"
    # means; requiring reciprocity would call paralogues absent.
    def best_hits(path):
        out = {}
        if not os.path.exists(path):
            return out
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            q, pid, bits = f[0], float(f[2]), float(f[5])
            if q not in out or bits > out[q][1]:
                out[q] = (pid, bits)
        return out

    hits_e = best_hits(os.path.join(D, "endo_vs_sed.tsv"))
    hits_s = best_hits(os.path.join(D, "sed_vs_endo.tsv"))
    ident = []
    for genes, hits, g in ((endo_genes, hits_e, ENDO), (sed_genes, hits_s, SED)):
        for rec in genes:
            h = hits.get(rec[3])
            ident.append((g, rec[0], rec[1], rec[2], rec[3],
                          f"{h[0]:.1f}" if h else "", "yes" if h else "no",
                          (rec[5] or "").replace("\t", " ")))
    w("circos_identity.tsv",
      ["genome", "contig", "start", "end", "protein_id", "pident",
       "has_hit", "product"], ident)
    for g, hits, genes in ((ENDO, hits_e, endo_genes), (SED, hits_s, sed_genes)):
        n = sum(1 for r in genes if r[3] in hits)
        print(f"  {g}: {n} of {len(genes)} genes have a hit in the other genome "
              f"({100*n/len(genes):.0f}%)")

    # ---- how conserved is gene order? ----------------------------------
    # Two statistics, because the obvious one is misleading. The global
    # correlation uses the contig ordering computed above, which was itself
    # derived from orthologue positions on the Sedimenticola chromosome, so it
    # is circular and biased upward. The within-contig correlation is not: it
    # asks, for each contig separately, whether the orthologues it carries keep
    # their relative order on the other genome. Report that one.
    main_sed = max(sed_len, key=sed_len.get)

    def spearman(x, y):
        def ranks(v):
            order = sorted(range(len(v)), key=lambda i: v[i])
            rk = [0.0] * len(v)
            i = 0
            while i < len(order):                 # average ties
                j = i
                while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                    j += 1
                avg = (i + j) / 2.0
                for k in range(i, j + 1):
                    rk[order[k]] = avg
                i = j + 1
            return rk
        rx, ry = ranks(x), ranks(y)
        n = len(x)
        mx, my = sum(rx) / n, sum(ry) / n
        num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
        dx = sum((rx[i] - mx) ** 2 for i in range(n)) ** .5
        dy = sum((ry[i] - my) ** 2 for i in range(n)) ** .5
        return num / (dx * dy) if dx and dy else float("nan")

    per_contig = defaultdict(list)
    for ec, ep, sc, sp, *_ in links:
        if sc == main_sed:
            per_contig[ec].append((ep, sp))

    rows, tot = [], 0
    for c, v in sorted(per_contig.items(), key=lambda kv: -len(kv[1])):
        if len(v) < 10:
            continue
        r = spearman([p[0] for p in v], [p[1] for p in v])
        rows.append((c, len(v), r))
        tot += len(v)
    with open(os.path.join(D, "gene_order_conservation.tsv"), "w") as fh:
        fh.write("contig\tn_orthologues\tspearman_rho\tabs_rho\n")
        for c, n, r in rows:
            fh.write(f"{c}\t{n}\t{r:.3f}\t{abs(r):.3f}\n")

    if rows:
        # Sign is arbitrary: a contig assembled in the opposite orientation
        # gives a negative rho for perfectly collinear genes, so |rho| is the
        # quantity of interest.
        wmean = sum(abs(r) * n for _, n, r in rows) / tot
        strong = sum(1 for _, _, r in rows if abs(r) >= 0.7)
        print(f"\n  gene order, within contigs (the unbiased measure):")
        print(f"    {len(rows)} contigs with >= 10 orthologues, {tot} orthologues")
        print(f"    weighted mean |rho| = {wmean:.3f}")
        print(f"    contigs with |rho| >= 0.7: {strong} of {len(rows)}")
        print("    -> local gene order is largely collinear within contigs"
              if wmean >= 0.7 else
              "    -> gene order is only partly conserved within contigs")
        print("    written to gene_order_conservation.tsv")
    print("\n  NOTE: a correlation computed across the whole ordered contig set")
    print("  would be circular - the contig order was derived from these same")
    print("  orthologue positions - so it is not reported.")


if __name__ == "__main__":
    main()
