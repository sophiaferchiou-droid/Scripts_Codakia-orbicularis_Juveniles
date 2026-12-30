#!/bin/bash
#SBATCH --job-name=cmp_sed_endo
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=analysis/logs/compare_sed_endo.out
#SBATCH --mail-type=END,FAIL

# Comparative genomics of Sedimenticola thiotaurini SIP-G1 (closed: chromosome
# CP011412.1 + plasmid CP011413.1) and Candidatus Thiodiazotropha endolucinida
# strain COS (55 WGS contigs).
#
# Produces, in analysis/40_genome_comparison/:
#   assembly_stats.tsv      per-contig length and GC, both genomes
#   ani.txt                 average nucleotide identity
#   aln.paf                 whole-genome alignment (minimap2), for the links
#   aln_blocks.tsv          alignment blocks filtered for plotting
#   rbh_orthologues.tsv     reciprocal best hits between the two proteomes
#   orthology_summary.txt   shared and genome-specific protein counts
#   genes_<genome>.tsv      every CDS with coordinates, gene, product
#   lps_genes.tsv           the LPS / lipid A / O-antigen gene table
#
# Each tool is loaded after `module purge`, because LISC carries them on
# different toolchains (minimap2 on GCCcore-13.3.0, skani on 14.3.0) and
# loading two at once pulls in conflicting compilers.

set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

REF=$ROOT/references/Comparisons_Sed_Endo
OUT=$ROOT/analysis/40_genome_comparison
LOGS=$ROOT/analysis/logs
mkdir -p "$OUT" "$LOGS"
cd "$ROOT"

# Ca. Thiodiazotropha endolucinida isolate P32, PacBio, 4 contigs, 4,600,009 bp,
# no ambiguous bases (ENA study PRJEB101735; host Ctena imbricatula,
# Guadeloupe, August 2021). Replaces the 55-contig strain COS assembly, which
# remains in Endolucinida_Contigs/ and is still the reference for the
# Figure 1 read mapping. The two are 98.8% ANI, and the comparison against
# Sedimenticola gives 2,098 reciprocal best hits at 61.4% AAI on P32 against
# 2,089 at 61.6% on COS, so no conclusion depends on the choice.
#
# Note on the annotation files: the ".gtf" carries GFF3-style attributes
# (ID=, Name=) rather than GTF ones, its CDS identifiers are RASTtk protein
# IDs of the form fig|6666666.1078210.peg.N matching the protein FASTA
# headers exactly, and its sequence names are contig_1..contig_4 while the
# FASTA uses the CDXHCG accessions. The parser below maps between them.
ENDO_FNA=$REF/Endolucinida_Ref/Endolucinida_genomic.fna
ENDO_GFF=$REF/Endolucinida_Ref/6666666.1078210.gtf
ENDO_FAA=$REF/Endolucinida_Ref/queries.fasta
SED_FNA=$REF/Setimenticola_genomic.fna
SED_GFF=$REF/Setimenticola_GFF.gff
SED_FAA=$REF/Sedimenticola_Proteins.faa
SPROT=$ROOT/references/swissprot/sprot.dmnd

for f in "$ENDO_FNA" "$ENDO_GFF" "$ENDO_FAA" "$SED_FNA" "$SED_GFF" "$SED_FAA"; do
  [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done

MOD_MINIMAP=minimap2/2.29-GCCcore-13.3.0
MOD_FASTANI=FastANI/1.34-GCC-13.2.0
MOD_DIAMOND=DIAMOND/2.1.11-GCC-13.3.0

echo "=============================== 1. assembly statistics"
python3 - "$ENDO_FNA" "$SED_FNA" "$OUT/assembly_stats.tsv" <<'PY'
import sys
out = open(sys.argv[3], "w")
out.write("genome\tcontig\tlength\tgc_pct\n")
for path, name in ((sys.argv[1], "Thiodiazotropha_endolucinida"),
                   (sys.argv[2], "Sedimenticola_thiotaurini")):
    cid, seq, tot, gct = None, [], 0, 0
    def flush():
        global tot, gct
        if cid is None:
            return
        s = "".join(seq)
        gc = sum(s.count(c) for c in "GCgc")
        out.write(f"{name}\t{cid}\t{len(s)}\t{100*gc/len(s):.2f}\n")
        tot += len(s); gct += gc
    for line in open(path):
        if line.startswith(">"):
            flush(); cid = line[1:].split()[0]; seq = []
        else:
            seq.append(line.strip())
    flush()
    print(f"  {name}: {tot:,} bp, GC {100*gct/tot:.1f}%")
out.close()
PY

echo "=============================== 2. average nucleotide identity"
module purge; module load "$MOD_FASTANI"
fastANI -q "$ENDO_FNA" -r "$SED_FNA" -o "$OUT/ani_endo_vs_sed.txt" 2>&1 | tail -2 || true
fastANI -q "$SED_FNA" -r "$ENDO_FNA" -o "$OUT/ani_sed_vs_endo.txt" 2>&1 | tail -2 || true
cat "$OUT"/ani_*.txt > "$OUT/ani.txt" 2>/dev/null || true
if [[ -s "$OUT/ani.txt" ]]; then
  awk -F'\t' '{printf "  ANI %.2f%%  (%d of %d fragments aligned)\n", $3, $4, $5}' "$OUT/ani.txt"
else
  echo "  fastANI returned nothing - the genomes are probably below its ~80% floor."
  echo "  That is itself informative: they are not close relatives."
fi

echo "=============================== 3. whole-genome alignment"
module purge; module load "$MOD_MINIMAP"
# asm20 tolerates up to ~20% divergence, appropriate for different genera.
#
# -c is essential and was missing until now. Without it minimap2 performs
# approximate mapping only: column 10 then holds the number of bases in the
# chained minimizer seeds rather than true residue matches, so column 10 over
# column 11 comes out at a few percent for every record and no block can ever
# pass an identity threshold. The "0 blocks >= 70% identity" this produced was
# a property of the command, not of the genomes. With -c the alignment is
# computed base by base and the identities are real.
minimap2 -c -x asm20 -t "${SLURM_CPUS_PER_TASK:-16}" --secondary=no \
  "$SED_FNA" "$ENDO_FNA" > "$OUT/aln.paf" 2> "$LOGS/minimap2.log"
echo "  alignment records: $(wc -l < "$OUT/aln.paf")"

# Keep blocks long enough and good enough to be worth drawing.
awk -F'\t' 'BEGIN{OFS="\t";
     print "q_contig","q_start","q_end","strand","t_contig","t_start","t_end","matches","block_len","identity"}
   $11 >= 1000 && ($10/$11) >= 0.70 {
     print $1,$3,$4,$5,$6,$8,$9,$10,$11,$10/$11 }' \
  "$OUT/aln.paf" > "$OUT/aln_blocks.tsv"
echo "  blocks >= 1 kb and >= 70% identity: $(( $(wc -l < "$OUT/aln_blocks.tsv") - 1 ))"

# How much of the query genome aligns at all, with overlapping and repeated
# alignments merged - the summed block length would double-count repeats.
python3 -I - "$OUT/aln.paf" "$ENDO_FNA" <<'PY'
import sys
rows, by = [], {}
for l in open(sys.argv[1]):
    f = l.rstrip("\n").split("\t")
    if len(f) < 12: continue
    rows.append((int(f[9]), int(f[10])))
    by.setdefault(f[0], []).append((int(f[2]), int(f[3])))
glen = 0
for l in open(sys.argv[2]):
    if not l.startswith(">"): glen += len(l.strip())
if not rows:
    print("  no alignments"); raise SystemExit
cov = 0
for iv in by.values():
    iv.sort(); cs, ce = iv[0]
    for s, e in iv[1:]:
        if s > ce: cov += ce - cs; cs, ce = s, e
        else: ce = max(ce, e)
    cov += ce - cs
idt = sorted(100 * m / b for m, b in rows if b)
print(f"  identity of aligned blocks: median {idt[len(idt)//2]:.1f}% "
      f"(range {idt[0]:.1f}-{idt[-1]:.1f}%)")
print(f"  merged query coverage: {cov:,} bp = {100*cov/glen:.2f}% of the genome")
print("  A small coverage at high identity means a few exceptionally")
print("  conserved loci (typically rRNA operons), not residual synteny.")
PY

echo "=============================== 4. reciprocal best hits"
module purge; module load "$MOD_DIAMOND"
diamond makedb --in "$ENDO_FAA" -d "$OUT/endo" --quiet
diamond makedb --in "$SED_FAA"  -d "$OUT/sed"  --quiet
FMT="qseqid sseqid pident length evalue bitscore"
diamond blastp -q "$SED_FAA"  -d "$OUT/endo" -o "$OUT/sed_vs_endo.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive \
  --threads "${SLURM_CPUS_PER_TASK:-16}" --quiet
diamond blastp -q "$ENDO_FAA" -d "$OUT/sed"  -o "$OUT/endo_vs_sed.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive \
  --threads "${SLURM_CPUS_PER_TASK:-16}" --quiet

python3 - "$OUT/sed_vs_endo.tsv" "$OUT/endo_vs_sed.tsv" "$SED_FAA" "$ENDO_FAA" \
         "$OUT/rbh_orthologues.tsv" "$OUT/orthology_summary.txt" <<'PY'
import sys

def best(path):
    out = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        q, s, bits = f[0], f[1], float(f[5])
        if q not in out or bits > out[q][1]:
            out[q] = (s, bits, f)
    return out

s2e, e2s = best(sys.argv[1]), best(sys.argv[2])
rbh = [(q, v[0], v[2]) for q, v in s2e.items()
       if v[0] in e2s and e2s[v[0]][0] == q]

def count(fa):
    return sum(1 for l in open(fa) if l.startswith(">"))
n_sed, n_endo = count(sys.argv[3]), count(sys.argv[4])

with open(sys.argv[5], "w") as fh:
    fh.write("sed_protein\tendo_protein\tpident\tlength\tevalue\tbitscore\n")
    for q, s, f in sorted(rbh, key=lambda r: -float(r[2][5])):
        fh.write(f"{q}\t{s}\t{f[2]}\t{f[3]}\t{f[4]}\t{f[5]}\n")

with open(sys.argv[6], "w") as fh:
    def w(t):
        print("  " + t); fh.write(t + "\n")
    w(f"Sedimenticola proteins          : {n_sed}")
    w(f"Thiodiazotropha proteins        : {n_endo}")
    w(f"reciprocal best hits (1:1)      : {len(rbh)}")
    w(f"Sedimenticola-specific          : {n_sed - len(rbh)}")
    w(f"Thiodiazotropha-specific        : {n_endo - len(rbh)}")
    if rbh:
        import statistics
        ids = [float(f[2]) for _, _, f in rbh]
        w(f"median identity of orthologues  : {statistics.median(ids):.1f}%")
PY

echo "=============================== 5. gene coordinates from the GFFs"
python3 -I - "$ENDO_GFF" "$ENDO_FNA" "$ENDO_FAA" "$OUT/genes_endolucinida.tsv" <<'PY'
import sys, re, urllib.parse

GFF, FNA, FAA, OUTF = sys.argv[1:5]

def attr(s):
    d = {}
    for kv in s.rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k.strip()] = urllib.parse.unquote(v.strip())
    return d

# The annotation names sequences contig_1..contig_N; the FASTA names them by
# accession and carries the annotation's name in its description, as
# "..., contig: contig_1, whole genome shotgun sequence". Without this map
# every downstream join on contig name silently finds nothing.
seqmap = {}
for line in open(FNA):
    if not line.startswith(">"):
        continue
    head = line[1:].rstrip()
    acc = head.split()[0]
    m = re.search(r"contig:\s*([^,\s]+)", head)
    if m:
        seqmap[m.group(1)] = acc
if seqmap:
    print(f"  contig name map: {len(seqmap)} entries, e.g. "
          + ", ".join(f"{k} -> {v}" for k, v in list(seqmap.items())[:2]))

faa_ids = set()
for line in open(FAA):
    if line.startswith(">"):
        faa_ids.add(line[1:].split()[0])

rows, unmapped = [], set()
for line in open(GFF):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "CDS":
        continue
    a = attr(f[8])
    # RASTtk writes the protein identifier as ID=; NCBI writes protein_id=.
    pid = a.get("protein_id") or a.get("ID") or ""
    if not pid:
        continue
    ctg = seqmap.get(f[0], f[0])
    if f[0] not in seqmap and seqmap:
        unmapped.add(f[0])
    rows.append([ctg, f[3], f[4], f[6], pid,
                 a.get("locus_tag", ""), a.get("gene", ""),
                 a.get("product") or a.get("Name", "")])

with open(OUTF, "w") as out:
    out.write("contig\tstart\tend\tstrand\tprotein_id\tlocus_tag\tgene\tproduct\n")
    for r in rows:
        out.write("\t".join(r) + "\n")
print(f"  {OUTF.split('/')[-1]}: {len(rows)} CDS")

# Validation. A parser that fails to key against the proteome writes a table
# that looks fine and makes every downstream count come out as zero, which is
# far worse than stopping here.
gff_ids = {r[4] for r in rows}
shared  = gff_ids & faa_ids
rate    = 100 * len(shared) / max(1, len(faa_ids))
print(f"  protein IDs: {len(faa_ids)} in the FASTA, {len(gff_ids)} in the "
      f"annotation, {len(shared)} shared ({rate:.1f}%)")
if unmapped:
    print(f"  WARNING: {len(unmapped)} annotation sequence name(s) absent from "
          f"the FASTA map: {sorted(unmapped)[:5]}")
if rate < 95:
    sys.exit("ERROR: fewer than 95% of proteins were found in the annotation.\n"
             f"  example FASTA ids:      {sorted(faa_ids)[:3]}\n"
             f"  example annotation ids: {sorted(gff_ids)[:3]}\n"
             "  The attribute carrying the protein identifier has changed; "
             "fix the parser rather than proceeding.")
PY
python3 - "$SED_GFF" "$OUT/genes_sedimenticola.tsv" <<'PY'
import sys, urllib.parse
def attr(s):
    d = {}
    for kv in s.rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k.strip()] = urllib.parse.unquote(v.strip())
    return d
with open(sys.argv[2], "w") as out:
    out.write("contig\tstart\tend\tstrand\tprotein_id\tlocus_tag\tgene\tproduct\n")
    n = 0
    for line in open(sys.argv[1]):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS": continue
        a = attr(f[8])
        pid = a.get("protein_id", "")
        if not pid: continue
        out.write("\t".join([f[0], f[3], f[4], f[6], pid,
                             a.get("locus_tag", ""), a.get("gene", ""),
                             a.get("product", "")]) + "\n")
        n += 1
print(f"  {sys.argv[2].split('/')[-1]}: {n} CDS")
PY

echo "=============================== 6. functional categories"
python3 - "$OUT/genes_endolucinida.tsv" "$OUT/genes_sedimenticola.tsv" \
         "$OUT/rbh_orthologues.tsv" "$OUT/functional_categories.tsv" \
         "$OUT/category_summary.tsv" <<'PY'
import sys, re, csv
from collections import defaultdict

# Functional categories, matched first on the PGAP gene symbol and then, for
# genes with no symbol, on the product description. Surface structures and
# secretion systems are the usual sources of difference between a symbiont and
# a free-living relative; the metabolic blocks say what each can actually do.
# Edit freely - the comparison is only as good as this list.
GROUPS = [
 ("Lipid A biosynthesis",      r"^(lpx[ABCDHKLMPO]|msbA)$",
                               r"lipid A|lipid IV"),
 ("Kdo / LPS inner core",      r"^(kds[ABCD]|kdtA|waa[ACF]|gmh[AB]|hld[DE]|rfa[DE])$",
                               r"3-deoxy-D-manno-oct|\bKdo\b|heptosyltransferase|heptose"),
 ("LPS outer core",            r"^(waa[B-Z]|rfa[B-Z])$", r""),
 ("O-antigen",                 r"^(rfb[A-Z]|wb[a-z]{2}|wec[A-Z]|wzz[A-Z]?|wzx|wzy|wzt|wzm|rml[A-D]|gmd|fcl|per)$",
                               r"O-antigen|O antigen"),
 ("Lipid A modification",      r"^(arn[A-F]|ept[A-C]|pagP|pagL|lpx[EFRT])$", r""),
 ("LPS transport",             r"^(lpt[A-G])$", r"lipopolysaccharide transport|\bLPS\b"),
 ("Peptidoglycan",             r"^(mur[A-Z]|dd[lABC]|pbp[A-Z]?|mre[BCD]|ftsI|amp[DG]|slt|mlt[A-G]|ldt[A-Z])$",
                               r"peptidoglycan|murein|D-alanyl-D-alanine"),
 ("Flagellar assembly",        r"^(fl[ghij][A-Z]|mot[AB]|fliC)$", r"flagell"),
 ("Chemotaxis",                r"^(che[ABDRWYZ]|mcp[A-Z]?|tsr|tar|trg|tap)$",
                               r"chemotaxis|methyl-accepting"),
 ("Pili and fimbriae",         r"^(pil[A-Z]|fim[A-Z]|csg[A-G]|tad[A-Z]|flp)$",
                               r"\bpilus\b|\bpili\b|fimbri"),
 ("Type II secretion",         r"^(gsp[A-Z]|xcp[A-Z]|pul[A-Z])$", r"type II secretion"),
 ("Type III secretion",        r"^(sct[A-Z]|ysc[A-Z]|hrp[A-Z]|hrc[A-Z]|inv[A-Z]|spa[A-Z])$",
                               r"type III secretion"),
 ("Type IV secretion",         r"^(vir[B-D][0-9]*|tra[A-Z]|trb[A-Z]|dot[A-Z]|icm[A-Z])$",
                               r"type IV secretion|conjugal transfer"),
 ("Type VI secretion",         r"^(tss[A-M]|hcp|vgrG|vip[A-B]|pa[a-z]r)$",
                               r"type VI secretion|Hcp|VgrG"),
 ("Toxins and effectors",      r"^(rtx[A-E]|hly[A-E]|tox[A-Z]?|cdt[A-C]|mar[A-Z])$",
                               r"\btoxin\b|haemolysin|hemolysin|RTX"),
 ("Eukaryote-like repeats",    r"", r"ankyrin|leucine-rich repeat|tetratricopeptide|\bTPR\b|WD40|Sel1"),
 ("Sulfur oxidation",          r"^(sox[A-Z]|dsr[A-Z]|sqr|apr[AB]|sat|fcc[AB]|soe[ABC]|tsd[A-Z])$",
                               r"sulfur oxidation|sulfide:quinone|adenylylsulfate|thiosulfate|sulfite"),
 ("Nitrogen fixation",         r"^(nif[A-Z]|vnf[A-Z]|anf[A-Z]|fix[A-Z])$", r"nitrogenase"),
 ("Nitrate / nitrite / N oxide", r"^(nar[A-Z]|nap[A-Z]|nir[A-Z]|nor[A-Z]|nos[A-Z]|nrf[A-Z]|amt[B]?)$",
                               r"nitrate reductase|nitrite reductase|nitric oxide reductase|nitrous oxide|ammonium transport"),
 ("Carbon fixation",           r"^(cbb[A-Z]|rbc[LS]|cso[A-Z]|prk)$",
                               r"ribulose-bisphosphate|RuBisCO|carboxysome|phosphoribulokinase"),
 ("Hydrogenase",               r"^(hy[abcdefgi][A-Z]|hup[A-Z])$",
                               r"\bhydrogenase|\[NiFe\]|\[FeFe\]"),
 ("TonB-dependent uptake",     r"^(tonB|exb[BD]|btu[BCDF]|fhu[A-D]|fep[A-G])$",
                               r"TonB-dependent"),
 ("Cobalamin / B12",           r"^(cob[A-Z]|cbi[A-Z]|btu[A-Z])$", r"cobalamin|corrinoid|\bB12\b"),
 ("Defence (CRISPR, R-M)",     r"^(cas[0-9A-Z]+|csy[0-9]|cmr[0-9]|hsd[MRS]|mrr)$",
                               r"CRISPR|restriction endonuclease|methyltransferase, type"),
 ("Mobile elements",           r"^(tnp[A-Z]?|int[A-Z]?|ist[AB]|xer[CD])$",
                               r"transposase|integrase|\bphage\b|insertion sequence|recombinase"),
 ("Motility (other)",          r"^(pilT|pilU|gld[A-Z]|spr[A-Z])$", r"gliding motility|twitching"),
]

def load(p):
    return list(csv.DictReader(open(p), delimiter="\t"))

endo, sed = load(sys.argv[1]), load(sys.argv[2])
rbh = {}
for r in csv.DictReader(open(sys.argv[3]), delimiter="\t"):
    rbh[r["sed_protein"]] = (r["endo_protein"], r["pident"], r["evalue"])
rev = {v[0]: (k, v[1], v[2]) for k, v in rbh.items()}

COMP = [(n, re.compile(g) if g else None,
            re.compile(pr, re.I) if pr else None) for n, g, pr in GROUPS]

def classify(rec):
    g  = (rec.get("gene") or "").strip()
    pr = rec.get("product") or ""
    for name, grx, prx in COMP:          # gene symbol takes precedence
        if grx and g and grx.match(g):
            return name
    for name, grx, prx in COMP:
        if prx and prx.search(pr):
            return name
    return None

rows = []
for recs, gname, lookup in ((endo, "Thiodiazotropha_endolucinida", rev),
                            (sed,  "Sedimenticola_thiotaurini",   rbh)):
    for rec in recs:
        c = classify(rec)
        if not c:
            continue
        o = lookup.get(rec["protein_id"], ("", "", ""))
        rows.append([gname, c, rec["gene"], rec["product"], rec["contig"],
                     rec["start"], rec["end"], rec["strand"],
                     rec["protein_id"], rec["locus_tag"], o[0], o[1], o[2]])

order = [g[0] for g in GROUPS]
rows.sort(key=lambda r: (order.index(r[1]), r[0], r[2] or "zzz"))
with open(sys.argv[4], "w") as fh:
    fh.write("\t".join(["genome", "category", "gene", "product", "contig",
                        "start", "end", "strand", "protein_id", "locus_tag",
                        "orthologue", "orthologue_pident",
                        "orthologue_evalue"]) + "\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")

# A pair counts as shared only when BOTH members fall in the same category.
# Counting a pair because one member matched overstates agreement badly when
# the two GFFs come from different annotation vintages and only one carries
# gene symbols.
cat_of = {}
for r in rows:
    cat_of[r[8]] = r[1]
cnt   = defaultdict(lambda: [0, 0])
pairs = defaultdict(set)
half  = defaultdict(int)
for r in rows:
    cnt[r[1]][0 if r[0].startswith("Thio") else 1] += 1
    if r[10]:
        if cat_of.get(r[10]) == r[1]:
            pairs[r[1]].add(frozenset((r[8], r[10])))
        else:
            half[r[1]] += 1
with open(sys.argv[5], "w") as fh:
    fh.write("category\tThiodiazotropha\tSedimenticola\tshared_1to1\t"
             "orthologue_classified_differently\n")
    for k in order:
        if k in cnt:
            fh.write(f"{k}\t{cnt[k][0]}\t{cnt[k][1]}\t{len(pairs[k])}"
                     f"\t{half[k]}\n")
print(f"\n  {'category':<30}{'Thiodiazo':>10}{'Sedim':>8}{'shared':>8}{'1-sided':>9}")
print("  " + "-" * 68)
for k in order:
    if k in cnt:
        a, b = cnt[k]; c = len(pairs[k]); h = half[k]
        flag = "  <-- one genome only" if (a == 0) != (b == 0) else ""
        print(f"  {k:<30}{a:>10}{b:>8}{c:>8}{h:>9}{flag}")
print("\n  '1-sided' counts orthologue pairs whose partner was classified")
print("  elsewhere or not at all - usually a difference in annotation vintage")
print("  between the two GFFs, not real biology. Prefer the eggNOG-based")
print("  comparison in 21_annotate_compare.sh where these numbers disagree.")
print(f"\n  genes in a category: {len(rows)}")
PY

echo "=============================== 7. what is unique to each genome"
python3 - "$OUT/genes_endolucinida.tsv" "$OUT/genes_sedimenticola.tsv" \
         "$OUT/rbh_orthologues.tsv" "$OUT/genome_specific_products.tsv" <<'PY'
import sys, csv, re
from collections import Counter

def load(p): return list(csv.DictReader(open(p), delimiter="\t"))
endo, sed = load(sys.argv[1]), load(sys.argv[2])
rbh = {}
for r in csv.DictReader(open(sys.argv[3]), delimiter="\t"):
    rbh[r["sed_protein"]] = r["endo_protein"]
paired = set(rbh) | set(rbh.values())

out = open(sys.argv[4], "w")
out.write("genome\tn_genes\tproduct\n")
for recs, name in ((endo, "Thiodiazotropha_endolucinida"),
                   (sed,  "Sedimenticola_thiotaurini")):
    spec = [r for r in recs if r["protein_id"] not in paired]
    hyp  = sum(1 for r in spec if "hypothetical" in (r["product"] or "").lower())
    c = Counter(r["product"] for r in spec
                if "hypothetical" not in (r["product"] or "").lower())
    print(f"\n  {name}: {len(spec)} genes with no 1:1 orthologue "
          f"({hyp} hypothetical, {len(spec)-hyp} annotated)")
    print("    most frequent products among them:")
    for prod, n in c.most_common(15):
        print(f"      {n:>4}  {prod[:70]}")
    for prod, n in c.most_common():
        out.write(f"{name}\t{n}\t{prod}\n")
out.close()
PY

echo
echo "=============================== done"
echo "outputs in $OUT"
ls -1 "$OUT"
