#!/bin/bash
# ===========================================================================
# Per-sample, deduplicated read counts against the Sedimenticola thiotaurini
# genome.
#
# Why this exists: sedimenticola_focused_mapping.tsv holds one value per arm
# and time point, and those values are NOT deduplicated, whereas the symbiont
# counts in merged_audit.csv are (dedup_primary). Plotting one against the
# other overstates S. thiotaurini by its duplicate rate, which in this
# experiment runs 12-65% for the symbiont. This script produces counts that
# match the symbiont's processing: per sample, MAPQ >= 20, duplicates removed.
#
# It discovers the BAMs rather than assuming a layout, and prints what it
# found before counting anything. If the discovery looks wrong, set BAMDIR and
# PATTERN by hand rather than letting it guess.
#
#   bash 27_sed_dedup_counts.sh
#   bash 27_sed_dedup_counts.sh /path/to/bams '*.bam'
# ===========================================================================
set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

OUT=$ROOT/analysis/21_sedimenticola
TSV=$OUT/sedimenticola_per_sample.tsv
MAPQ=20

BAMDIR=${1:-}
PATTERN=${2:-'*.bam'}

module purge
module load SAMtools/1.21-GCC-13.3.0 2>/dev/null || module load SAMtools || true
command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH" >&2; exit 1; }

# --- find the Sedimenticola-arm BAMs ---------------------------------------
if [[ -z "$BAMDIR" ]]; then
  echo "Looking for BAMs mapped against the Sedimenticola genome..."
  for d in "$OUT" "$ROOT/analysis/06_dedup" "$ROOT/analysis/05_bam_split"; do
    [[ -d "$d" ]] || continue
    n=$(find "$d" -maxdepth 2 -name '*.bam' | wc -l)
    echo "  $d : $n bam file(s)"
    [[ $n -gt 0 && -z "$BAMDIR" ]] && BAMDIR=$d
  done
fi
[[ -n "$BAMDIR" ]] || { echo "ERROR: no BAM directory found; pass one as the first argument" >&2; exit 1; }

mapfile -t BAMS < <(find "$BAMDIR" -maxdepth 2 -name "$PATTERN" | sort)
[[ ${#BAMS[@]} -gt 0 ]] || { echo "ERROR: no files matching $PATTERN in $BAMDIR" >&2; exit 1; }

echo
echo "Using $BAMDIR  (${#BAMS[@]} files)"
printf '  %s\n' "$(basename "${BAMS[0]}")" "$(basename "${BAMS[-1]}")"
echo
echo "Check these are the SEDIMENTICOLA-arm libraries mapped against the"
echo "S. thiotaurini genome, and that they are the deduplicated BAMs."
echo "The nine libraries wanted are S1T1 S2T1 S3T1 S1T2 S2T2 S3T2 S1T3 S2T3 S3T3,"
echo "plus the untreated arm if you want its baseline per sample too."
echo

# --- count -----------------------------------------------------------------
# -F 0x400 drops reads flagged as duplicates. On a BAM that has already had
# duplicates physically removed this flag changes nothing, so the command is
# correct either way; what it must not be run on is a BAM where duplicates
# were never marked at all, which would silently return raw counts.
mkdir -p "$(dirname "$TSV")"
printf 'sample\tmapped_reads_dedup_q20\ttotal_mapped\tdup_flagged\n' > "$TSV"
for b in "${BAMS[@]}"; do
  s=$(basename "$b"); s=${s%%.*}
  [[ -f "$b.bai" || -f "${b%.bam}.bai" ]] || samtools index "$b" 2>/dev/null || true
  dedup=$(samtools view -c -q "$MAPQ" -F 0x400 "$b")
  total=$(samtools view -c -q "$MAPQ" "$b")
  flagged=$(samtools view -c -f 0x400 "$b")
  printf '%s\t%s\t%s\t%s\n' "$s" "$dedup" "$total" "$flagged" >> "$TSV"
  printf '  %-10s dedup %8s   all %8s   duplicate-flagged %8s\n' \
         "$s" "$dedup" "$total" "$flagged"
done

echo
echo "wrote $TSV"
echo
if awk -F'\t' 'NR>1 && $4>0 {f=1} END {exit !f}' "$TSV"; then
  echo "Duplicates were flagged in these BAMs, so the dedup column is real."
else
  echo "WARNING: no reads carry the duplicate flag in any file."
  echo "Either duplicates were physically removed already (fine), or they were"
  echo "never marked (not fine - the dedup column would then be raw counts)."
  echo "Check how these BAMs were produced before using the numbers."
fi
echo
echo "Then copy it next to the other audit tables:"
echo "  cp $TSV <fig1>/data/audit/sedimenticola_per_sample.tsv"
echo "07_figS_common_axis.R picks it up automatically and switches both"
echo "organisms to deduplicated counts with replicate points."
