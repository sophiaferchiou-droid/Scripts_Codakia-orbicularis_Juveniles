#!/bin/bash
#SBATCH --job-name=check_endo_ref
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=analysis/logs/check_endo_ref.out

# Is the P32 PacBio assembly of Ca. Thiodiazotropha endolucinida usable in
# place of the 55-contig WGS assembly (strain COS) for the Sedimenticola
# comparison?
#
# Provenance, already established from the literature rather than from the
# files: isolate P32, host Ctena imbricatula, Guadeloupe seagrass bed,
# August 2021, PacBio; ENA study PRJEB101735; reference genome of the ISME J
# paper on host species-specific symbiont gene expression. Four contigs,
# 4,600,009 bp, no ambiguous bases.
#
# What the files cannot tell us, and this script can:
#   1. How contiguous is each assembly, side by side?
#   2. Is P32 the same organism as strain COS?   (ANI - the decisive number)
#   3. Is the supplied annotation internally sound?
#   4. What does P32 add or lose relative to COS?
#   5. Does the choice change the Sedimenticola comparison?
#
# The supplied eggNOG annotations are deliberately NOT used anywhere here.
# They were produced from RAST gene calls (the 6666666.* identifier is a
# RASTtk private-genome ID) in a separate eggNOG run, and mixing those with
# our own run on Sedimenticola reintroduces exactly the gene-caller and
# database asymmetry that invalidated the earlier product-keyword comparison.
# If P32 is adopted, its proteins go through our own eggNOG command.
#
# Runs in a few minutes; fine on the login node with bash, or via sbatch.

set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

REF=$ROOT/references/Comparisons_Sed_Endo
OUT=$ROOT/analysis/42_check_ref
mkdir -p "$OUT" "$ROOT/analysis/logs"
cd "$ROOT"

# strain COS, 55-contig WGS assembly - the current basis of the comparison
V1_FNA=$REF/Endolucinida_Contigs/Endolucinida_genomic.fna
V1_FAA=$REF/Endolucinida_Contigs/Endolucina_protein.faa
V1_GFF=$REF/Endolucinida_Contigs/Endolucina.gff

# isolate P32, 4-contig PacBio assembly
P32_FNA=$REF/Endolucinida_Ref/Endolucinida_genomic.fna
P32_FAA=$REF/Endolucinida_Ref/queries.fasta          # RAST protein calls
P32_GTF=$REF/Endolucinida_Ref/6666666.1078210.gtf

SED_FNA=$REF/Setimenticola_genomic.fna
SED_FAA=$REF/Sedimenticola_Proteins.faa

for f in "$V1_FNA" "$V1_FAA" "$V1_GFF" "$P32_FNA" "$P32_FAA" "$SED_FAA"; do
  [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done

echo "=============================== 1. assembly contiguity"
python3 -I - "$V1_FNA" "$P32_FNA" "$SED_FNA" <<'PY'
import sys
names = ("endolucinida COS  (55-contig WGS)",
         "endolucinida P32  (PacBio)",
         "Sedimenticola SIP-G1 (closed)")
for path, name in zip(sys.argv[1:4], names):
    lens, cur, nN, hdr = [], 0, 0, []
    for line in open(path):
        if line.startswith(">"):
            if cur: lens.append(cur)
            cur = 0
            if len(hdr) < 4: hdr.append(line[1:].rstrip())
        else:
            s = line.strip()
            cur += len(s); nN += s.upper().count("N")
    if cur: lens.append(cur)
    lens.sort(reverse=True)
    tot = sum(lens); half, run, n50 = tot / 2, 0, 0
    for x in lens:
        run += x
        if run >= half:
            n50 = x; break
    print(f"  {name}")
    print(f"    {len(lens)} sequence(s), {tot:,} bp, longest {lens[0]:,}, "
          f"N50 {n50:,}, ambiguous bases {nN:,}")
    for h in hdr:
        print(f"      >{h[:95]}")
PY

echo "=============================== 2. same organism? (ANI)"
# The decisive number. >=99%: same strain, P32 is simply a better assembly of
# the organism under study. 95-99%: same species, different strain - still
# sound for a between-genus comparison, but say so in the methods. <95%: a
# different species, and the Ctena imbricatula host then matters.
module purge; module load FastANI/1.34-GCC-13.2.0
ani () {   # ani <query> <ref> <label>
  local o="$OUT/ani_$3.txt"
  fastANI -q "$1" -r "$2" -o "$o" >/dev/null 2>&1 || true
  if [[ -s "$o" ]]; then
    awk -F'\t' -v l="$3" '{printf "  %-22s %.2f%%  (%d of %d fragments)\n", l, $3, $4, $5}' "$o"
  else
    printf "  %-22s below ~80%% - fastANI reports nothing\n" "$3"
  fi
}
ani "$P32_FNA" "$V1_FNA"  "P32_vs_COS"
ani "$V1_FNA"  "$P32_FNA" "COS_vs_P32"
ani "$P32_FNA" "$SED_FNA" "P32_vs_Sedimenticola"
echo "  (the third is expected to return nothing: the genera do not align)"

echo "=============================== 3. annotation integrity"
python3 -I - "$P32_FAA" "$V1_FAA" "$P32_GTF" "$V1_GFF" <<'PY'
import sys, os
def faa(path):
    ids, seqs, cur = [], [], []
    for line in open(path):
        if line.startswith(">"):
            if cur: seqs.append("".join(cur))
            ids.append(line[1:].split()[0]); cur = []
        else:
            cur.append(line.strip())
    if cur: seqs.append("".join(cur))
    return ids, seqs

for fa, tag in ((sys.argv[1], "P32 (RAST calls)"), (sys.argv[2], "COS")):
    ids, seqs = faa(fa)
    internal = sum(1 for s in seqs if "*" in s.rstrip("*"))
    short    = sum(1 for s in seqs if len(s) < 30)
    dup      = len(ids) - len(set(ids))
    med      = sorted(len(s) for s in seqs)[len(seqs) // 2]
    print(f"  {tag}: {len(ids)} proteins, median {med} aa")
    print(f"      internal stop codons: {internal}   shorter than 30 aa: {short}"
          f"   duplicate IDs: {dup}")

for gf, tag in ((sys.argv[3], "P32 GTF"), (sys.argv[4], "COS GFF")):
    if not os.path.exists(gf):
        print(f"  {tag}: not found"); continue
    feats, cds = {}, 0
    for line in open(gf):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9: continue
        feats[f[2]] = feats.get(f[2], 0) + 1
        if f[2] == "CDS": cds += 1
    top = ", ".join(f"{k} {v}" for k, v in
                    sorted(feats.items(), key=lambda kv: -kv[1])[:6])
    print(f"  {tag}: {cds} CDS features; {top}")
# A large gap between the protein count and the CDS count, or many internal
# stops, would mean the supplied annotation is not self-consistent.
PY

echo "=============================== 4. what P32 adds or loses vs COS"
module purge; module load DIAMOND/2.1.11-GCC-13.3.0
FMT="qseqid sseqid pident length evalue bitscore"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
diamond makedb --in "$V1_FAA"  -d "$OUT/cos" --quiet
diamond makedb --in "$P32_FAA" -d "$OUT/p32" --quiet
diamond makedb --in "$SED_FAA" -d "$OUT/sed" --quiet
diamond blastp -q "$P32_FAA" -d "$OUT/cos" -o "$OUT/p32_vs_cos.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive --quiet --threads "$THREADS"
diamond blastp -q "$V1_FAA" -d "$OUT/p32" -o "$OUT/cos_vs_p32.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive --quiet --threads "$THREADS"
python3 -I - "$OUT/p32_vs_cos.tsv" "$OUT/cos_vs_p32.tsv" "$P32_FAA" "$V1_FAA" <<'PY'
import sys
def q(p): return {l.split("\t")[0] for l in open(p)}
def n(p): return sum(1 for l in open(p) if l.startswith(">"))
def ident(p):
    v = [float(l.split("\t")[2]) for l in open(p)]
    v.sort(); return v[len(v)//2] if v else float("nan")
hp, hc = q(sys.argv[1]), q(sys.argv[2])
np_, nc = n(sys.argv[3]), n(sys.argv[4])
print(f"  P32 proteins with a hit in COS: {len(hp)} of {np_} "
      f"({100*len(hp)/np_:.1f}%)  -> {np_-len(hp)} absent from COS")
print(f"  COS proteins with a hit in P32: {len(hc)} of {nc} "
      f"({100*len(hc)/nc:.1f}%)  -> {nc-len(hc)} absent from P32")
print(f"  median identity of the best hits: P32->COS {ident(sys.argv[1]):.1f}%, "
      f"COS->P32 {ident(sys.argv[2]):.1f}%")
print("  Near-complete overlap at very high identity means the same organism,")
print("  better assembled. Many COS proteins missing from P32 is a warning.")
PY

echo "=============================== 5. effect on the Sedimenticola comparison"
diamond blastp -q "$P32_FAA" -d "$OUT/sed" -o "$OUT/p32_vs_sed.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive --quiet --threads "$THREADS"
diamond blastp -q "$SED_FAA" -d "$OUT/p32" -o "$OUT/sed_vs_p32.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive --quiet --threads "$THREADS"
python3 -I - "$OUT/p32_vs_sed.tsv" "$OUT/sed_vs_p32.tsv" "$P32_FAA" "$SED_FAA" \
             "$ROOT/analysis/40_genome_comparison/endo_vs_sed.tsv" "$V1_FAA" <<'PY'
import sys, os
def q(p): return {l.split("\t")[0] for l in open(p)} if os.path.exists(p) else set()
def n(p): return sum(1 for l in open(p) if l.startswith(">"))
def best(p):
    b = {}
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        s = float(f[5])
        if f[0] not in b or s > b[f[0]][1]: b[f[0]] = (f[1], s, float(f[2]))
    return b

p2s, s2p = best(sys.argv[1]), best(sys.argv[2])
np_, ns  = n(sys.argv[3]), n(sys.argv[4])
rbh = [k for k, v in p2s.items() if s2p.get(v[0], ("",))[0] == k]
idv = sorted(p2s[k][2] for k in rbh)

print(f"  P32 vs Sedimenticola: {len(p2s)} of {np_} have a homologue "
      f"({100*len(p2s)/np_:.0f}%)")
print(f"  Sedimenticola vs P32: {len(s2p)} of {ns} have a homologue "
      f"({100*len(s2p)/ns:.0f}%)")
print(f"  reciprocal best hits: {len(rbh)}")
if idv:
    print(f"  AAI over the RBH set: median {idv[len(idv)//2]:.1f}%, "
          f"mean {sum(idv)/len(idv):.1f}%")
old = q(sys.argv[5]); nold = n(sys.argv[6])
if old:
    print(f"\n  for comparison, COS vs Sedimenticola: {len(old)} of {nold} "
          f"({100*len(old)/nold:.0f}%), 2089 RBH at 61.6% AAI")
    print("  If the RBH count and AAI are close to those, the conclusions of")
    print("  the comparison do not depend on which assembly is used, and the")
    print("  choice can be made on assembly quality alone.")
PY

echo
echo "=============================== done -> $OUT"
