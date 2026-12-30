#!/bin/bash
#SBATCH --job-name=eggnog_sed_endo
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=6:00:00
#SBATCH --output=analysis/logs/eggnog_sed_endo.out
#SBATCH --mail-type=BEGIN,END,FAIL

# Functional annotation of both proteomes with eggNOG-mapper, then a
# systematic comparison: COG categories, KEGG orthologues, KEGG modules and
# pathways. Run 20_compare_genomes.sh first - this reuses its orthologue table
# to mark which functions are shared 1:1 and which are genome-specific.
#
# Outputs in analysis/40_genome_comparison/:
#   *.emapper.annotations     raw eggNOG output, one file per genome
#   cog_categories.tsv        COG category counts per genome
#   ko_table.tsv              every KO, which genomes have it, gene names
#   ko_shared_unique.tsv      KOs unique to one genome or shared
#   kegg_modules.tsv          KEGG modules per genome, with gene counts
#   kegg_pathways.tsv         KEGG pathways per genome, with gene counts
#   pathway_differences.tsv   pathways ranked by how unequal the two genomes are
#
# eggNOG 5.0 is installed with the module, so nothing needs downloading.

set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

REF=$ROOT/references/Comparisons_Sed_Endo
OUT=$ROOT/analysis/40_genome_comparison
LOGS=$ROOT/analysis/logs
mkdir -p "$OUT" "$LOGS"
cd "$ROOT"

# Isolate P32, PacBio (see 20_compare_genomes.sh for the provenance). The
# annotations supplied alongside this assembly are deliberately not used:
# they were produced from the same RAST gene calls but through a separate
# eggNOG run, and comparing those against our own run on Sedimenticola would
# reintroduce the database- and version-asymmetry that invalidated the
# product-keyword comparison. Both proteomes go through the command below.
ENDO_FAA=$REF/Endolucinida_Ref/queries.fasta
SED_FAA=$REF/Sedimenticola_Proteins.faa
MOD_EGGNOG=eggnogmapper/2.1.15-foss-2024a

[[ -s "$ENDO_FAA" && -s "$SED_FAA" ]] || { echo "ERROR: proteome missing" >&2; exit 1; }

echo "=============================== 1. eggNOG-mapper"
module purge; module load "$MOD_EGGNOG"
echo "  database: $EGGNOG_DATA_DIR"
[[ -s "$EGGNOG_DATA_DIR/eggnog.db" ]] || {
  echo "ERROR: eggnog.db not found in $EGGNOG_DATA_DIR" >&2; exit 1; }

# -m diamond rather than hmmer: minutes instead of hours, and for whole
# bacterial proteomes the orthology assignment is equivalent in practice.
# --tax_scope auto lets the annotation be transferred from the narrowest
# eggNOG level that still contains the query, which for gammaproteobacteria
# gives more specific calls than forcing the bacterial root.
for pair in "endolucinida:$ENDO_FAA" "sedimenticola:$SED_FAA"; do
  tag=${pair%%:*}; faa=${pair#*:}
  # Reuse an existing annotation only when it was produced from THIS proteome.
  # Switching assemblies changes the query identifiers, so a stale file would
  # otherwise be silently carried forward and compared against the new one.
  if [[ -s "$OUT/$tag.emapper.annotations" ]]; then
    # awk rather than 'grep -v | head -1': head closes the pipe, grep dies of
    # SIGPIPE with exit 2, and pipefail turns that into a failed job.
    first_q=$(awk -F'\t' '!/^#/ && NF {print $1; exit}' \
                "$OUT/$tag.emapper.annotations")
    if [[ -n "$first_q" ]] && grep -q -F -- ">$first_q" "$faa"; then
      echo "  $tag: annotations already present and match this proteome, skipping"
      echo "    annotated: $(grep -vc '^#' "$OUT/$tag.emapper.annotations")"
      continue
    fi
    echo "  $tag: existing annotations are from a different proteome"
    echo "    (first query '$first_q' is not in $(basename "$faa")) - re-running"
    mv "$OUT/$tag.emapper.annotations" \
       "$OUT/$tag.emapper.annotations.superseded.$(date +%Y%m%d%H%M%S)"
  fi
  echo "  $tag: $(grep -c '^>' "$faa") proteins"
  emapper.py \
    -i "$faa" -o "$tag" --output_dir "$OUT" \
    -m diamond --itype proteins \
    --data_dir "$EGGNOG_DATA_DIR" \
    --tax_scope auto --go_evidence non-electronic \
    --cpu "${SLURM_CPUS_PER_TASK:-16}" --override \
    --temp_dir "${TMPDIR:-/tmp}" \
    > "$LOGS/emapper_$tag.log" 2>&1
  echo "    annotated: $(grep -vc '^#' "$OUT/$tag.emapper.annotations")"
done

echo "=============================== 2. comparison"
python3 - "$OUT/endolucinida.emapper.annotations" \
         "$OUT/sedimenticola.emapper.annotations" \
         "$OUT/rbh_orthologues.tsv" "$OUT" <<'PY'
import sys, os, csv
from collections import defaultdict, Counter

ENDO, SED, RBH, OUT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
G_ENDO, G_SED = "Thiodiazotropha_endolucinida", "Sedimenticola_thiotaurini"

# Single-letter COG functional categories. A protein may carry several.
COG = {
 "J":"Translation, ribosome", "A":"RNA processing", "K":"Transcription",
 "L":"Replication, recombination, repair", "B":"Chromatin structure",
 "D":"Cell cycle, division", "Y":"Nuclear structure", "V":"Defence mechanisms",
 "T":"Signal transduction", "M":"Cell wall / membrane / envelope",
 "N":"Cell motility", "Z":"Cytoskeleton", "W":"Extracellular structures",
 "U":"Secretion, vesicular transport", "O":"Protein turnover, chaperones",
 "C":"Energy production and conversion", "G":"Carbohydrate metabolism",
 "E":"Amino acid metabolism", "F":"Nucleotide metabolism",
 "H":"Coenzyme metabolism", "I":"Lipid metabolism",
 "P":"Inorganic ion transport", "Q":"Secondary metabolites",
 "R":"General function prediction", "S":"Function unknown"}

def read_emapper(path):
    """eggNOG annotations: '##' comments, a '#query' header, then rows."""
    if not os.path.exists(path):
        sys.exit(f"ERROR: {path} not found - did eggNOG-mapper finish?")
    hdr, rows = None, []
    for line in open(path):
        if line.startswith("##"):
            continue
        if line.startswith("#"):
            hdr = line[1:].rstrip("\n").split("\t")
            continue
        if hdr is None:
            continue
        f = line.rstrip("\n").split("\t")
        rows.append(dict(zip(hdr, f)))
    return rows

def split(v):
    """eggNOG writes '-' for empty and comma-separates multiple values."""
    v = (v or "").strip()
    return [] if v in ("", "-") else [x.strip() for x in v.split(",") if x.strip()]

endo, sed = read_emapper(ENDO), read_emapper(SED)
print(f"  annotated proteins: {G_ENDO} {len(endo)}, {G_SED} {len(sed)}")

# RBH, to mark shared vs specific
rbh = {}
if os.path.exists(RBH):
    for r in csv.DictReader(open(RBH), delimiter="\t"):
        rbh[r["sed_protein"]] = r["endo_protein"]
paired = set(rbh) | set(rbh.values())

def qid(r):
    return r.get("query") or r.get("query_name") or ""

# ---------------------------------------------------------------- COG
cog = {G_ENDO: Counter(), G_SED: Counter()}
for rows, g in ((endo, G_ENDO), (sed, G_SED)):
    for r in rows:
        c = (r.get("COG_category") or "").strip()
        if c in ("", "-"):
            cog[g]["(none)"] += 1
            continue
        # eggNOG writes several categories as "U,M"; count the letters only.
        for ch in c.replace(",", "").strip():
            cog[g][ch] += 1
with open(f"{OUT}/cog_categories.tsv", "w") as fh:
    fh.write("code\tcategory\tThiodiazotropha\tSedimenticola\n")
    for code in sorted(set(cog[G_ENDO]) | set(cog[G_SED])):
        fh.write(f"{code}\t{COG.get(code, 'unassigned')}\t"
                 f"{cog[G_ENDO][code]}\t{cog[G_SED][code]}\n")
print(f"  COG categories written: {len(set(cog[G_ENDO]) | set(cog[G_SED]))}")

# ---------------------------------------------------------------- KO
ko = {G_ENDO: defaultdict(list), G_SED: defaultdict(list)}
name = {}
for rows, g in ((endo, G_ENDO), (sed, G_SED)):
    for r in rows:
        nm = (r.get("Preferred_name") or "").strip()
        for k in split(r.get("KEGG_ko")):
            k = k.replace("ko:", "")
            ko[g][k].append(qid(r))
            if nm not in ("", "-"):
                name.setdefault(k, nm)
all_ko = sorted(set(ko[G_ENDO]) | set(ko[G_SED]))
with open(f"{OUT}/ko_table.tsv", "w") as fh:
    fh.write("KO\tgene\tn_Thiodiazotropha\tn_Sedimenticola\tstatus\t"
             "Thiodiazotropha_proteins\tSedimenticola_proteins\n")
    for k in all_ko:
        a, b = ko[G_ENDO].get(k, []), ko[G_SED].get(k, [])
        st = "both" if a and b else ("Thiodiazotropha only" if a
                                     else "Sedimenticola only")
        fh.write(f"{k}\t{name.get(k,'')}\t{len(a)}\t{len(b)}\t{st}\t"
                 f"{';'.join(a)}\t{';'.join(b)}\n")
n_both = sum(1 for k in all_ko if ko[G_ENDO].get(k) and ko[G_SED].get(k))
n_e = sum(1 for k in all_ko if ko[G_ENDO].get(k) and not ko[G_SED].get(k))
n_s = sum(1 for k in all_ko if ko[G_SED].get(k) and not ko[G_ENDO].get(k))
print(f"  KOs: {len(all_ko)} total, {n_both} shared, "
      f"{n_e} Thiodiazotropha-only, {n_s} Sedimenticola-only")

with open(f"{OUT}/ko_shared_unique.tsv", "w") as fh:
    fh.write("status\tKO\tgene\n")
    for k in all_ko:
        a, b = ko[G_ENDO].get(k, []), ko[G_SED].get(k, [])
        if a and b:
            continue
        fh.write(f"{'Thiodiazotropha only' if a else 'Sedimenticola only'}"
                 f"\t{k}\t{name.get(k,'')}\n")

# ------------------------------------------------- modules and pathways
def collect(field, prefix=None):
    d = {G_ENDO: defaultdict(set), G_SED: defaultdict(set)}
    for rows, g in ((endo, G_ENDO), (sed, G_SED)):
        for r in rows:
            for v in split(r.get(field)):
                if prefix and not v.startswith(prefix):
                    continue
                d[g][v].add(qid(r))
    return d

mod = collect("KEGG_Module")
with open(f"{OUT}/kegg_modules.tsv", "w") as fh:
    fh.write("module\tn_Thiodiazotropha\tn_Sedimenticola\tstatus\n")
    for m in sorted(set(mod[G_ENDO]) | set(mod[G_SED])):
        a, b = len(mod[G_ENDO].get(m, ())), len(mod[G_SED].get(m, ()))
        st = "both" if a and b else ("Thiodiazotropha only" if a
                                     else "Sedimenticola only")
        fh.write(f"{m}\t{a}\t{b}\t{st}\n")
print(f"  KEGG modules: {len(set(mod[G_ENDO]) | set(mod[G_SED]))}")

# "ko" pathway identifiers only; eggNOG also emits the redundant 'map' ones.
pw = collect("KEGG_Pathway", prefix="ko")
rows_pw = []
for p in sorted(set(pw[G_ENDO]) | set(pw[G_SED])):
    a, b = len(pw[G_ENDO].get(p, ())), len(pw[G_SED].get(p, ()))
    rows_pw.append((p, a, b, a - b))
with open(f"{OUT}/kegg_pathways.tsv", "w") as fh:
    fh.write("pathway\tn_Thiodiazotropha\tn_Sedimenticola\tdifference\n")
    for p, a, b, d in rows_pw:
        fh.write(f"{p}\t{a}\t{b}\t{d}\n")
with open(f"{OUT}/pathway_differences.tsv", "w") as fh:
    fh.write("pathway\tn_Thiodiazotropha\tn_Sedimenticola\tdifference\n")
    for p, a, b, d in sorted(rows_pw, key=lambda r: -abs(r[3])):
        fh.write(f"{p}\t{a}\t{b}\t{d}\n")
print(f"  KEGG pathways: {len(rows_pw)}")
print("\n  the ten most unequal pathways:")
for p, a, b, d in sorted(rows_pw, key=lambda r: -abs(r[3]))[:10]:
    print(f"    {p:<12} Thiodiazotropha {a:>4}   Sedimenticola {b:>4}   diff {d:+d}")
PY

echo
echo "=============================== done"
ls -1 "$OUT"
