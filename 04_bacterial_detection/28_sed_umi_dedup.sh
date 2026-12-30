#!/bin/bash
#SBATCH --job-name=sed_umi_dedup
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=analysis/logs/sed_umi_dedup.out
# ===========================================================================
# Deduplicate the Sedimenticola-arm BAMs with umi_tools and recount.
#
# 27_sed_dedup_counts.sh showed that no read in analysis/21_sedimenticola
# carries the duplicate flag: the focused mapping was done without a
# deduplication step, so those counts are raw. The symbiont counts in
# merged_audit.csv are deduplicated (dedup_primary), so the two organisms
# cannot both be reported as deduplicated until this is run.
#
# umi_tools is used rather than samtools markdup because that is how the
# symbiont was deduplicated: the UMI sits in the read name, injected in
# analysis/01_umi_injected, and collapsing by alignment position alone would
# give a different and non-comparable answer.
#
#   sbatch scripts/28_sed_umi_dedup.sh
# ===========================================================================
set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

IN=$ROOT/analysis/21_sedimenticola
OUT=$ROOT/analysis/21_sedimenticola/dedup
TSV=$IN/sedimenticola_per_sample.tsv
MAPQ=20
mkdir -p "$OUT" "$ROOT/analysis/logs"
cd "$ROOT"

module purge
module load UMI-tools/1.1.5-foss-2023b 2>/dev/null || module load UMI-tools || true
module load SAMtools/1.21-GCC-13.3.0  2>/dev/null || module load SAMtools  || true
command -v umi_tools >/dev/null || { echo "ERROR: umi_tools not on PATH. Try 'module spider umi'" >&2; exit 1; }
command -v samtools  >/dev/null || { echo "ERROR: samtools not on PATH"  >&2; exit 1; }

# The UMI separator must match what was used when the symbiont BAMs were
# deduplicated; _ is umi_tools' default and what umi_tools extract writes.
SEP=${UMI_SEP:-_}

printf 'sample\tmapped_reads_dedup_q20\ttotal_mapped\tdup_removed\tdup_rate_pct\n' > "$TSV"

shopt -s nullglob
BAMS=("$IN"/*.sed.bam)
[[ ${#BAMS[@]} -gt 0 ]] || { echo "ERROR: no *.sed.bam in $IN" >&2; exit 1; }
echo "deduplicating ${#BAMS[@]} libraries (UMI separator '$SEP')"

for b in "${BAMS[@]}"; do
  s=$(basename "$b" .sed.bam)
  q=$OUT/$s.q20.bam
  d=$OUT/$s.dedup.bam

  # Filter first, so the MAPQ threshold is applied identically to the counts
  # and to what umi_tools sees.
  samtools view -b -q "$MAPQ" "$b" > "$q"
  samtools index "$q"
  total=$(samtools view -c "$q")

  if [[ $total -eq 0 ]]; then
    # umi_tools exits non-zero on an empty BAM; a library with no reads is a
    # real result here (several untreated samples have none), not an error.
    printf '%s\t0\t0\t0\t0.0\n' "$s" >> "$TSV"
    printf '  %-8s empty\n' "$s"
    continue
  fi

  umi_tools dedup -I "$q" -S "$d" --umi-separator="$SEP" \
      --log="$OUT/$s.umitools.log" >/dev/null 2>&1 || {
    echo "  $s: umi_tools failed - see $OUT/$s.umitools.log" >&2
    printf '%s\tNA\t%s\tNA\tNA\n' "$s" "$total" >> "$TSV"
    continue
  }
  dedup=$(samtools view -c "$d")
  removed=$(( total - dedup ))
  rate=$(awk -v a="$removed" -v b="$total" 'BEGIN{printf "%.1f", b?100*a/b:0}')
  printf '%s\t%s\t%s\t%s\t%s\n' "$s" "$dedup" "$total" "$removed" "$rate" >> "$TSV"
  printf '  %-8s dedup %7s   raw %7s   removed %7s (%s%%)\n' \
         "$s" "$dedup" "$total" "$removed" "$rate"
done

echo
echo "wrote $TSV"
echo
awk -F'\t' 'NR>1 && $4 != "NA" {d+=$4; t+=$3}
  END {printf "overall duplicate rate: %.1f%% (%d of %d reads)\n", t?100*d/t:0, d, t}' "$TSV"
echo
echo "For comparison, the symbiont duplicate rates in merged_audit.csv run"
echo "12-65%. A Sedimenticola rate in that range means the libraries behaved"
echo "the same way; a rate near zero means these BAMs hold too few reads for"
echo "duplicates to arise, which is itself worth stating rather than hiding."
echo
echo "Then: cp $TSV <fig1>/data/audit/  and rerun 07_figS_common_axis.R."
echo "It will see dup_removed > 0, keep DEDUP_ENDO = TRUE, and report both"
echo "organisms as deduplicated."
