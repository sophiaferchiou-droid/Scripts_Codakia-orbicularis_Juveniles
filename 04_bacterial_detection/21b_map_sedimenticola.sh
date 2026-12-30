#!/bin/bash
#SBATCH --job-name=sed_map
#SBATCH --array=0-17%9
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/sed_map_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/sed_map_%A_%a.err
#SBATCH --mail-type=END,FAIL
#
# Map reads against the Sedimenticola thiotaurini genome.
#
# WHICH SAMPLES: the 9 Sedimenticola-treated samples AND the 9 Untreated
# controls. The controls are not optional. Mapping against a single bacterial
# genome with no host in the index attracts host reads from conserved genes,
# so an absolute count means nothing on its own - only the difference from
# Untreated does. (Earlier competitive mapping gave 0.0001-0.0015% in this
# arm against an Untreated floor of 0.0002-0.0005%.)
#
# INPUT: rRNA-filtered reads (03_rrna_filtered). Those still contain all
# non-host, non-symbiont material, so nothing Sedimenticola-derived has been
# removed - the rRNA reference held only host and Endolucinida sequences.
#
# FILTERS: end-to-end --sensitive (not --local): a partial 40 bp match to a
# conserved gene should not count. MAPQ >= 20 keeps only confidently placed
# pairs.
#
# COVERAGE BREADTH is computed as well as read count, and matters more than
# the count. A real organism gives reads spread across the genome; host
# cross-mapping piles onto a few conserved loci. 2,000 reads over 1% of the
# genome is an artefact; 2,000 reads over 40% is a real organism.
#
#   cd $ROOT && sbatch scripts/21b_map_sedimenticola.sh
set -euo pipefail
PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IDX=$REFS/Sedimenticola/bt2/sed
IN=$ANALYSIS/03_rrna_filtered
OUT=$ANALYSIS/21_sedimenticola
mkdir -p "$OUT"
cd "$WORK"

# sample list: Sedimenticola arm + Untreated controls, from the sheet
mapfile -t SAMPLES < <(awk -F'\t' 'NR>1 && ($5=="Sedimenticola" || $5=="Untreated") {print $1}' "$SAMPLE_SHEET")
N=${#SAMPLES[@]}
TASK="${SLURM_ARRAY_TASK_ID:-0}"
[ "$TASK" -lt "$N" ] || { echo "task $TASK >= $N samples"; exit 0; }
S="${SAMPLES[$TASK]}"
COND=$(awk -F'\t' -v s="$S" '$1==s{print $5"_"$6}' "$SAMPLE_SHEET")
echo "[$(date +%T)] $S ($COND)   task $TASK of $N"

[ -s "${IDX}.1.bt2" ] || [ -s "${IDX}.1.bt2l" ] || { echo "ERROR: index missing - run 21a" >&2; exit 1; }
R1=$IN/${S}_R1.mRNA.fastq.gz; R2=$IN/${S}_R2.mRNA.fastq.gz
for f in "$R1" "$R2"; do [ -s "$f" ] || { echo "ERROR: missing $f" >&2; exit 1; }; done
[ -s "$OUT/${S}.sed_summary.tsv" ] && { echo "  already done"; exit 0; }

module purge
module load $MOD_BOWTIE2
module load $MOD_SAMTOOLS
NCPU="${SLURM_CPUS_PER_TASK:-8}"

bowtie2 -x "$IDX" -1 "$R1" -2 "$R2" \
    --end-to-end --sensitive --no-unal -p "$NCPU" \
    2> "$OUT/${S}.bt2.log" \
  | samtools sort -@ "$NCPU" -o "$OUT/${S}.sed.bam"
samtools index "$OUT/${S}.sed.bam"

TOTAL=$(grep -oP '^\d+(?= reads; of these)' "$OUT/${S}.bt2.log")
MAPPED=$(samtools view -c -F 0x904 -q 20 "$OUT/${S}.sed.bam")
GSIZE=$(awk '{s+=$2} END{print s}' "$REFS/Sedimenticola/Sedimenticola_Genome.fasta.fai")
COVBP=$(samtools depth -Q 20 "$OUT/${S}.sed.bam" | awk '$3>0{n++} END{print n+0}')
BREADTH=$(awk -v c="$COVBP" -v g="$GSIZE" 'BEGIN{printf "%.3f", 100*c/g}')
PCT=$(awk -v m="$MAPPED" -v t="$TOTAL" 'BEGIN{printf "%.5f", 100*m/(2*t)}')

printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$S" "$COND" "$TOTAL" "$MAPPED" "$PCT" "$BREADTH" \
    > "$OUT/${S}.sed_summary.tsv"

echo
echo "input pairs      : $TOTAL"
echo "mapped (MAPQ>=20): $MAPPED reads  (${PCT}% of reads)"
echo "coverage breadth : ${BREADTH}% of ${GSIZE} bp"
echo "[$(date +%T)] done"
