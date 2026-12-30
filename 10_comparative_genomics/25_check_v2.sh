#!/bin/bash
#SBATCH --job-name=check_endo_v2
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=analysis/logs/check_endo_v2.out

# Is the PacBio assembly of Ca. Thiodiazotropha endolucinida usable in place
# of the 55-contig WGS assembly?
#
# Five questions, in order of what would disqualify it fastest:
#   1. How contiguous is it, and how large?
#   2. Is it the same organism?            (ANI against v1)
#   3. Is the annotation internally sound? (GFF vs FASTA, internal stops)
#   4. What does it add or lose?           (orthologues between v1 and v2)
#   5. Does it change the Sedimenticola comparison?
#
# Runs in a few minutes; fine on the login node with bash, or via sbatch.

set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

REF=$ROOT/references/Comparisons_Sed_Endo
OUT=$ROOT/analysis/41_check_v2
mkdir -p "$OUT" "$ROOT/analysis/logs"
cd "$ROOT"

V1_FNA=$REF/Endolucinida_genomic.fna
V1_FAA=$REF/Endolucina_protein.faa
V1_GFF=$REF/Endolucina.gff
V2_FNA=$REF/Endolucinida_genomic_v2.fna
V2_FAA=$REF/Endolucinida_Proteins_v2.faa
V2_GFF=$REF/Endolucinida_GFF_v2.gff
SED_FAA=$REF/Sedimenticola_Proteins.faa

for f in "$V1_FNA" "$V1_FAA" "$V1_GFF" "$V2_FNA" "$V2_FAA" "$V2_GFF" "$SED_FAA"; do
  [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done

echo "=============================== 1. assembly contiguity"
python3 - "$V1_FNA" "$V2_FNA" "$REF/Setimenticola_genomic.fna" <<'PY'
import sys
for path, name in zip(sys.argv[1:4], ("endolucinida v1 (WGS)",
                                      "endolucinida v2 (PacBio)",
                                      "Sedimenticola (closed)")):
    L, cid, buf, hdr = [], None, [], []
    def flush():
        if cid is not None:
            L.append(len("".join(buf)))
    for line in open(path):
        if line.startswith(">"):
            flush(); cid = line[1:].rstrip(); buf = []
            if len(hdr) < 3: hdr.append(cid)
        else:
            buf.append(line.strip())
    flush()
    L.sort(reverse=True)
    tot = sum(L); half, run, n50 = tot / 2, 0, 0
    for x in L:
        run += x
        if run >= half:
            n50 = x; break
    print(f"  {name}")
    print(f"    {len(L)} sequence(s), {tot:,} bp, longest {L[0]:,}, N50 {n50:,}")
    for h in hdr:
        print(f"      >{h[:95]}")
PY

echo "=============================== 2. same organism? (ANI v1 vs v2)"
module purge; module load FastANI/1.34-GCC-13.2.0
fastANI -q "$V2_FNA" -r "$V1_FNA" -o "$OUT/ani_v2_vs_v1.txt" 2>&1 | tail -1 || true
if [[ -s "$OUT/ani_v2_vs_v1.txt" ]]; then
  awk -F'\t' '{printf "  ANI v2 vs v1: %.2f%%  (%d of %d fragments aligned)\n", $3,$4,$5}' \
    "$OUT/ani_v2_vs_v1.txt"
  echo "  >=99%: same strain.  95-99%: same species, different strain."
  echo "  <95%:  a different species - do not substitute one for the other."
else
  echo "  fastANI returned nothing: below ~80% ANI, so NOT the same species."
fi

echo "=============================== 3. annotation integrity"
python3 - "$V2_GFF" "$V2_FAA" "$V1_GFF" "$V1_FAA" <<'PY'
import sys, urllib.parse
def gff_pids(path):
    out = []
    for line in open(path):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS": continue
        for kv in f[8].rstrip(";").split(";"):
            if kv.startswith("protein_id="):
                out.append(urllib.parse.unquote(kv.split("=", 1)[1]))
    return out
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

for gff, fa, tag in ((sys.argv[1], sys.argv[2], "v2"), (sys.argv[3], sys.argv[4], "v1")):
    g, (ids, seqs) = gff_pids(gff), faa(fa)
    internal = sum(1 for s in seqs if "*" in s.rstrip("*"))
    short = sum(1 for s in seqs if len(s) < 30)
    print(f"  {tag}: {len(g)} CDS in GFF, {len(ids)} proteins in FASTA")
    print(f"      IDs matching between the two: {len(set(g) & set(ids))}")
    print(f"      only in GFF: {len(set(g) - set(ids))}   only in FASTA: {len(set(ids) - set(g))}")
    print(f"      proteins with an internal stop: {internal}   shorter than 30 aa: {short}")
    print(f"      median protein length: {sorted(len(s) for s in seqs)[len(seqs)//2]} aa")
PY

echo "=============================== 4. what v2 adds or loses"
module purge; module load DIAMOND/2.1.11-GCC-13.3.0
diamond makedb --in "$V1_FAA" -d "$OUT/v1" --quiet
diamond makedb --in "$V2_FAA" -d "$OUT/v2" --quiet
FMT="qseqid sseqid pident length evalue bitscore"
diamond blastp -q "$V2_FAA" -d "$OUT/v1" -o "$OUT/v2_vs_v1.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive --quiet \
  --threads "${SLURM_CPUS_PER_TASK:-8}"
diamond blastp -q "$V1_FAA" -d "$OUT/v2" -o "$OUT/v1_vs_v2.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive --quiet \
  --threads "${SLURM_CPUS_PER_TASK:-8}"
python3 - "$OUT/v2_vs_v1.tsv" "$OUT/v1_vs_v2.tsv" "$V2_FAA" "$V1_FAA" <<'PY'
import sys
def q(p):
    return {l.split("\t")[0] for l in open(p)}
def n(p):
    return sum(1 for l in open(p) if l.startswith(">"))
h2, h1 = q(sys.argv[1]), q(sys.argv[2])
n2, n1 = n(sys.argv[3]), n(sys.argv[4])
print(f"  v2 proteins with a hit in v1: {len(h2)} of {n2} "
      f"({100*len(h2)/n2:.1f}%)  -> {n2-len(h2)} new in v2")
print(f"  v1 proteins with a hit in v2: {len(h1)} of {n1} "
      f"({100*len(h1)/n1:.1f}%)  -> {n1-len(h1)} absent from v2")
print("  A near-complete overlap means v2 is the same organism, better")
print("  assembled. Many v1 proteins missing from v2 would be a warning.")
PY

echo "=============================== 5. effect on the Sedimenticola comparison"
diamond makedb --in "$SED_FAA" -d "$OUT/sed" --quiet
diamond blastp -q "$V2_FAA" -d "$OUT/sed" -o "$OUT/v2_vs_sed.tsv" -f 6 $FMT \
  --evalue 1e-5 --max-target-seqs 1 --very-sensitive --quiet \
  --threads "${SLURM_CPUS_PER_TASK:-8}"
python3 - "$OUT/v2_vs_sed.tsv" "$V2_FAA" \
         "$ROOT/analysis/40_genome_comparison/endo_vs_sed.tsv" "$V1_FAA" <<'PY'
import sys, os
def q(p):
    return {l.split("\t")[0] for l in open(p)} if os.path.exists(p) else set()
def n(p):
    return sum(1 for l in open(p) if l.startswith(">"))
h2, n2 = q(sys.argv[1]), n(sys.argv[2])
h1, n1 = q(sys.argv[3]), n(sys.argv[4])
print(f"  v2 vs Sedimenticola: {len(h2)} of {n2} have a counterpart "
      f"({100*len(h2)/n2:.0f}%)")
if h1:
    print(f"  v1 vs Sedimenticola: {len(h1)} of {n1} have a counterpart "
          f"({100*len(h1)/n1:.0f}%)")
    print(f"  genome-specific genes: v2 {n2-len(h2)}, v1 {n1-len(h1)}")
PY

echo
echo "=============================== done -> $OUT"
