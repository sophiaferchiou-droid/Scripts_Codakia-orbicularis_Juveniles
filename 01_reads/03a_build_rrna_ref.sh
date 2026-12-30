#!/bin/bash
#SBATCH --job-name=rrna_ref
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/rrna_ref_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/rrna_ref_%j.err
#SBATCH --mail-type=END,FAIL
#
# Build the rRNA bowtie2 index for the Codakia system.
#
# The Loripes rRNA reference is not reusable: different host, different
# symbionts. This assembles four sources:
#   1. Host nuclear rRNA  - your curated Codakia_rRNA_genes.fa (5S/18S/28S)
#   2. Host mitochondrial rRNA - barrnap --kingdom mito on the host genome
#   3. Symbiont rRNA      - the 3 rRNA features in the Endolucinida PGAP GFF
#   4. (optional) extra sequences you drop into rrna/extra_rrna.fa
#
# Sources 2 and 4 are optional; the script reports what it found and carries
# on. Mitochondrial rRNA matters here: in a gill transcriptome it can be
# several percent of reads, and none of the nuclear sequences will catch it.
#
# Run ONCE:   cd $ROOT && sbatch scripts/03a_build_rrna_ref.sh
set -euo pipefail

# NOTE: absolute path. Under sbatch, $0 is the SLURM spool copy of this
# script, so $(dirname $0) does NOT point at scripts/.
PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

OUT=$REFS/rrna
mkdir -p "$OUT"
cd "$OUT"

module purge
module load $MOD_SAMTOOLS
module load $MOD_BOWTIE2

echo "=========================================================="
echo " rRNA reference build   $(date)"
echo "=========================================================="

# ---------------------------------------------------------------------------
# 1. HOST NUCLEAR rRNA (curated)
# ---------------------------------------------------------------------------
CURATED=$REFS/Codakia_rRNA_genes.fa
echo
echo "--- 1. host nuclear rRNA ---"
if [ -s "$CURATED" ]; then
    # Headers in the curated file contain spaces; bowtie2 truncates names at
    # the first whitespace, so normalise them to unambiguous single tokens.
    awk '/^>/{h=$0; sub(/^>/,"",h); gsub(/[^A-Za-z0-9]+/,"_",h);
              sub(/_+$/,"",h); print ">HOST_NUC_"h; next} {print}' \
        "$CURATED" > host_nuclear_rrna.fa
    echo "  from $(basename "$CURATED"):"
    awk '/^>/{if(n)printf "    %-40s %6d bp\n", n, l; n=substr($0,2); l=0; next}
         {l+=length($0)} END{printf "    %-40s %6d bp\n", n, l}' host_nuclear_rrna.fa
else
    echo "  ERROR: $CURATED not found." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# 2. HOST MITOCHONDRIAL rRNA (optional, auto-detected)
# ---------------------------------------------------------------------------
echo
echo "--- 2. host mitochondrial rRNA ---"
: > host_mito_rrna.fa
if module load barrnap/1.10.5-gompi-2025b 2>/dev/null; then
    samtools faidx "$HOST_FASTA"
    barrnap --kingdom mito --threads "${SLURM_CPUS_PER_TASK:-4}" "$HOST_FASTA" \
        2> barrnap_mito.log | awk -F'\t' '$3=="rRNA"' > host_mito_rrna.gff || true

    n=$(wc -l < host_mito_rrna.gff)
    echo "  barrnap --kingdom mito: ${n} rRNA features"
    if [ "$n" -gt 0 ]; then
        while IFS=$'\t' read -r c s so ss e sc st ph at; do
            lab=$(printf '%s' "$at" | grep -oP '(?<=Name=)[^;]+' | head -1 || echo rRNA)
            samtools faidx "$HOST_FASTA" "${c}:${ss}-${e}" \
                | sed "1s/.*/>HOST_MITO_${lab}_${c}_${ss}/"
        done < host_mito_rrna.gff > host_mito_rrna.fa
        grep '^>' host_mito_rrna.fa | sed 's/^/    /'
    else
        echo "  none found - the mitogenome may not be in this assembly."
        echo "  If rRNA rates look low later, add Codakia mito 12S/16S from"
        echo "  NCBI to ${OUT}/extra_rrna.fa and re-run this script."
    fi
    module unload barrnap/1.10.5-gompi-2025b 2>/dev/null || true
else
    echo "  barrnap module not available - skipping (not fatal)."
fi

# ---------------------------------------------------------------------------
# 3. SYMBIONT rRNA from the PGAP annotation
# ---------------------------------------------------------------------------
echo
echo "--- 3. symbiont rRNA (Endolucinida PGAP GFF) ---"
[ -s "$ENDOLUC_FASTA" ] || { echo "  ERROR: $ENDOLUC_FASTA missing" >&2; exit 1; }
[ -s "$ENDOLUC_GFF" ]   || { echo "  ERROR: $ENDOLUC_GFF missing" >&2; exit 1; }

samtools faidx "$ENDOLUC_FASTA"
awk -F'\t' '$3=="rRNA"' "$ENDOLUC_GFF" > endoluc_rrna.gff
n=$(wc -l < endoluc_rrna.gff)
echo "  rRNA features in GFF: ${n}"

: > symbiont_rrna.fa
if [ "$n" -gt 0 ]; then
    while IFS=$'\t' read -r c s so ss e sc st ph at; do
        lab=$(printf '%s' "$at" | grep -oP '(?<=product=)[^;]+' | head -1 || echo rRNA)
        lab=$(printf '%s' "$lab" | tr ' ' '_' | tr -cd 'A-Za-z0-9_')
        samtools faidx "$ENDOLUC_FASTA" "${c}:${ss}-${e}" \
            | sed "1s/.*/>ENDOLUC_${lab}_${c}_${ss}/"
    done < endoluc_rrna.gff > symbiont_rrna.fa
    awk '/^>/{if(n)printf "    %-46s %6d bp\n", n, l; n=substr($0,2); l=0; next}
         {l+=length($0)} END{printf "    %-46s %6d bp\n", n, l}' symbiont_rrna.fa
fi

# NOTE: a PGAP annotation typically has 5S, 16S and 23S. If only one or two
# appear, the missing ones are still in the genome but unannotated (common
# when an rRNA operon sits at a contig break). That is not fatal - unfiltered
# symbiont rRNA simply shows up as high-coverage regions later.

# ---------------------------------------------------------------------------
# 4. OPTIONAL extra sequences
# ---------------------------------------------------------------------------
echo
echo "--- 4. extra sequences ---"
if [ -s extra_rrna.fa ]; then
    echo "  extra_rrna.fa: $(grep -c '^>' extra_rrna.fa) sequences"
else
    : > extra_rrna.fa
    echo "  none (drop any additional rRNA into ${OUT}/extra_rrna.fa)"
fi

# ---------------------------------------------------------------------------
# 5. COMBINE + VALIDATE
# ---------------------------------------------------------------------------
echo
echo "--- 5. combined reference ---"
cat host_nuclear_rrna.fa host_mito_rrna.fa symbiont_rrna.fa extra_rrna.fa \
    | awk 'NF' > rrna_combined.fa

TOTAL=$(grep -c '^>' rrna_combined.fa)
echo "  sequences: ${TOTAL}"
echo "  total bp : $(grep -v '^>' rrna_combined.fa | tr -d '\n' | wc -c)"

# duplicate names would make bowtie2-build fail confusingly
dups=$(grep '^>' rrna_combined.fa | sort | uniq -d)
[ -n "$dups" ] && { echo "  ERROR: duplicate sequence names:" >&2; echo "$dups" >&2; exit 1; }

[ "$TOTAL" -ge 3 ] || { echo "  ERROR: only ${TOTAL} sequences - something went wrong." >&2; exit 1; }

echo
echo "  contents:"
grep '^>' rrna_combined.fa | sed 's/^/    /'

# ---------------------------------------------------------------------------
# 6. INDEX
# ---------------------------------------------------------------------------
echo
echo "--- 6. bowtie2-build ---"
mkdir -p "$REFS/bowtie2_rrna_index"
bowtie2-build --threads "${SLURM_CPUS_PER_TASK:-8}" \
    rrna_combined.fa "$REFS/bowtie2_rrna_index/rrna" > bowtie2_build.log 2>&1
echo "  index files:"
ls -lh "$REFS/bowtie2_rrna_index/" | sed 's/^/    /'

echo
echo "Done $(date). Next: sbatch scripts/03_rrna_filter.sh"
