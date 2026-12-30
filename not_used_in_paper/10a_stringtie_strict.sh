#!/bin/bash
#SBATCH --job-name=stringtie
#SBATCH --array=0-41%10
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=6:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/st_strict_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/st_strict_%A_%a.err
#SBATCH --mail-type=END,FAIL
#
# Reference-guided transcript assembly, per sample.
#
# WHY: only 17.1% of alignments are assigned by featureCounts against
# braker.gtf, while 27.9% fall within gene bodies and 99.5% are on annotated
# contigs. Two structural gaps in the BRAKER annotation explain it:
#   1. NO UTRs - `exon` and `CDS` give IDENTICAL counts (631,452), so BRAKER
#      annotated coding sequence only. 5'/3' UTRs are 30-50% of a typical
#      mRNA and are where many protocols concentrate reads.
#   2. MISSING GENES - e.g. HOST_S_2_HRSCAF_21:109,793,000 carries 30 Mbp of
#      coverage with no annotated gene within 13 kb.
#
# StringTie discovers transcribed regions empirically from your own BAMs,
# guided by (-G) the existing annotation, so known genes keep their IDs and
# new structure is added around them.
#
# -e is deliberately NOT used: that restricts output to the reference
# transcripts and would defeat the entire purpose.
#
#   cd $ROOT && sbatch scripts/10a_stringtie.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/06_dedup/host
OUT=$ANALYSIS/10_stringtie_strict
GTF=$COMB/host.HOSTpref.gtf
mkdir -p "$OUT"
cd "$WORK"

SAMPLE=$(this_sample)
BAM=$IN/${SAMPLE}.host.dedup.bam
[ -s "$BAM" ] || { echo "ERROR: missing $BAM" >&2; exit 1; }
[ -s "$GTF" ] || { echo "ERROR: missing $GTF" >&2; exit 1; }

if [ -s "$OUT/${SAMPLE}.gtf" ]; then
    echo "  already done - skipping"; exit 0
fi

module purge
module load StringTie/3.0.3-GCC-14.3.0

echo "[$(date +%T)] ${SAMPLE}"

# --rf : reverse-stranded (dUTP), matching STRANDEDNESS=2 at featureCounts.
#        If the strandedness check ever says otherwise, change this too.
# -c 2 -f 0.05 : modest minimum coverage / isoform fraction. Loose enough to
#        pick up the unannotated loci, strict enough to avoid assembling noise.
# -g 50 : merge bookended fragments within 50 bp, which stitches UTR pieces
#        onto their gene instead of leaving them as separate loci.
stringtie "$BAM" \
    -G "$GTF" \
    -o "$OUT/${SAMPLE}.gtf" \
    -A "$OUT/${SAMPLE}.gene_abund.tab" \
    -p "${SLURM_CPUS_PER_TASK:-8}" \
    --rf \
    -c 10 \
    -f 0.15 \
    -g 25 \
    -j 3 \
    -l "${SAMPLE}"

echo "  transcripts: $(awk -F'\t' '$3=="transcript"' "$OUT/${SAMPLE}.gtf" | wc -l)"
echo "  novel (no ref_gene_id): $(awk -F'\t' '$3=="transcript"' "$OUT/${SAMPLE}.gtf" | grep -vc 'ref_gene_id' || true)"
echo "[$(date +%T)] done"
