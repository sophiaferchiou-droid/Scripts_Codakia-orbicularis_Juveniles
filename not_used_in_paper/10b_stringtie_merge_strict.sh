#!/bin/bash
#SBATCH --job-name=st_merge
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=6:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/st_merge_strict_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/st_merge_strict_%j.err
#SBATCH --mail-type=END,FAIL
#
# Merge the per-sample assemblies into one non-redundant annotation, then
# compare it against BRAKER.
#
# A transcript must appear in the merged set to be counted, so merging across
# all samples avoids a feature existing for some samples and not others -
# which would create a batch effect out of nothing.
#
#   cd $ROOT && sbatch scripts/10b_stringtie_merge.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/10_stringtie_strict
OUT=$ANALYSIS/10_stringtie_strict
GTF=$COMB/host.HOSTpref.gtf
cd "$WORK"

module purge
module load StringTie/3.0.3-GCC-14.3.0

ls "$IN"/*.gtf | grep -v merged > "$OUT/gtf_list.txt"
N=$(wc -l < "$OUT/gtf_list.txt")
echo "merging ${N} per-sample assemblies"
[ "$N" -ge 2 ] || { echo "ERROR: need at least 2 GTFs" >&2; exit 1; }

# -m 200 : minimum transcript length
# -c 1   : minimum coverage to include a transcript in the merge
# -T 1   : minimum TPM
# -f 0.05: minimum isoform fraction
stringtie --merge \
    -G "$GTF" \
    -o "$OUT/merged.gtf" \
    -m 200 -c 5 -T 5 -f 0.15 \
    -l MSTRG \
    -p "${SLURM_CPUS_PER_TASK:-8}" \
    "$OUT/gtf_list.txt"

echo
echo "=== merged annotation ==="
awk -F'\t' '$3=="transcript"' "$OUT/merged.gtf" | wc -l | xargs echo "  transcripts:"
awk -F'\t' '$3=="exon"' "$OUT/merged.gtf" | wc -l | xargs echo "  exons:"
grep -oP 'gene_id "\K[^"]+' "$OUT/merged.gtf" | sort -u | wc -l | xargs echo "  genes:"

echo
echo "=== vs BRAKER ==="
awk -F'\t' '$3=="exon"{s+=$5-$4+1} END{printf "  BRAKER exonic bp : %d\n", s}' "$GTF"
awk -F'\t' '$3=="exon"{s+=$5-$4+1} END{printf "  merged exonic bp : %d\n", s}' "$OUT/merged.gtf"
echo "  BRAKER genes     : $(awk -F'\t' '$3=="gene"' "$GTF" | wc -l)"

echo
echo "  transcripts carrying a BRAKER reference id:"
awk -F'\t' '$3=="transcript"' "$OUT/merged.gtf" | grep -c 'ref_gene_id' || true
echo "  transcripts with NO reference id (novel loci):"
awk -F'\t' '$3=="transcript"' "$OUT/merged.gtf" | grep -vc 'ref_gene_id' || true

# gffcompare gives a proper class-code breakdown if available
if command -v gffcompare &>/dev/null; then
    echo
    echo "=== gffcompare ==="
    gffcompare -r "$GTF" -o "$OUT/gffcmp" "$OUT/merged.gtf"
    cat "$OUT/gffcmp.stats" 2>/dev/null || true
fi

echo
echo "Next: sbatch scripts/10c_featurecounts_merged.sh"
