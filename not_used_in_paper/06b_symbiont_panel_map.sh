#!/bin/bash
#SBATCH --job-name=panel_map
#SBATCH --array=0-42%8
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=6:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/panel_map_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/panel_map_%A_%a.err
#SBATCH --mail-type=END,FAIL
#
# Map candidate reads against the competitive symbiont panel, so each read
# picks its best-matching genome among 32+ candidates instead of being forced
# onto Endolucinida.
#
# INPUT is NOT the full read set. We take only reads that could plausibly be
# symbiont from the existing STAR BAM:
#   - reads unmapped to the host+Endolucinida reference (the ~30% mystery)
#   - reads that mapped to ENDOLUC_* contigs
# Host-mapped reads are excluded, so this runs on a few percent of the data
# and cannot be confounded by the host genome.
#
# CAVEAT: without the host in the index, conserved host reads can be pulled
# onto bacterial genomes. That inflates ALL panel members roughly equally, so
# compare genomes against each other and samples against Untreated - do not
# read the absolute numbers as symbiont abundance.
#
#   cd $ROOT && bash scripts/submit.sh rnaseq/06b_symbiont_panel_map.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

PANEL=$REFS/panel
IN=$ANALYSIS/04_star_competitive
OUT=$ANALYSIS/06_panel
mkdir -p "$OUT"
cd "$WORK"

SAMPLE=$(this_sample)
echo "[$(date +%T)] ${SAMPLE}"

[ -s "${PANEL}/panel.1.bt2" ] || [ -s "${PANEL}/panel.1.bt2l" ] || {
    echo "ERROR: panel index missing - run 06a first." >&2; exit 1; }

BAM=$IN/${SAMPLE}_Aligned.sortedByCoord.out.bam
[ -s "$BAM" ] || { echo "ERROR: missing $BAM" >&2; exit 1; }

if [ -s "${OUT}/${SAMPLE}.panel_counts.tsv" ]; then
    echo "  already done - skipping"; exit 0
fi

module purge
module load $MOD_SAMTOOLS
module load $MOD_BOWTIE2

NCPU="${SLURM_CPUS_PER_TASK:-8}"

# --- 1. pull candidate reads out of the STAR BAM --------------------------
# -f 4 : unmapped.  Plus anything on an ENDOLUC_ contig.
echo "[$(date +%T)] extracting candidate reads"
samtools view -@ "$NCPU" -b -f 4 "$BAM" > "${OUT}/${SAMPLE}.unmapped.bam"
samtools view -@ "$NCPU" -b -L "$COMB/endoluc_contigs.bed" "$BAM" \
    > "${OUT}/${SAMPLE}.endoluc.bam"
samtools merge -@ "$NCPU" -f "${OUT}/${SAMPLE}.cand.bam" \
    "${OUT}/${SAMPLE}.unmapped.bam" "${OUT}/${SAMPLE}.endoluc.bam"
samtools sort -@ "$NCPU" -n -o "${OUT}/${SAMPLE}.cand.qsort.bam" "${OUT}/${SAMPLE}.cand.bam"

samtools fastq -@ "$NCPU" \
    -1 "${OUT}/${SAMPLE}_cand_R1.fq.gz" \
    -2 "${OUT}/${SAMPLE}_cand_R2.fq.gz" \
    -0 /dev/null -s /dev/null -n \
    "${OUT}/${SAMPLE}.cand.qsort.bam" 2> "${OUT}/${SAMPLE}.fastq.log"

NCAND=$(( $(zcat "${OUT}/${SAMPLE}_cand_R1.fq.gz" | wc -l) / 4 ))
echo "  candidate pairs: ${NCAND}"

rm -f "${OUT}/${SAMPLE}.unmapped.bam" "${OUT}/${SAMPLE}.endoluc.bam" \
      "${OUT}/${SAMPLE}.cand.bam" "${OUT}/${SAMPLE}.cand.qsort.bam"

# --- 2. competitive mapping against the panel ------------------------------
# --no-unal keeps the BAM small; end-to-end (not local) so partial/spurious
# hits are less likely to be counted.
echo "[$(date +%T)] bowtie2 vs panel"
bowtie2 -x "${PANEL}/panel" \
    -1 "${OUT}/${SAMPLE}_cand_R1.fq.gz" \
    -2 "${OUT}/${SAMPLE}_cand_R2.fq.gz" \
    --sensitive --no-unal -p "$NCPU" \
    2> "${OUT}/${SAMPLE}.panel_bt2.log" \
  | samtools sort -@ "$NCPU" -o "${OUT}/${SAMPLE}.panel.bam"
samtools index "${OUT}/${SAMPLE}.panel.bam"

# --- 3. count per panel member --------------------------------------------
# MAPQ >= 10 keeps only reads assigned confidently to ONE genome. This is the
# whole point of a competitive panel: a read that matches several genomes
# equally well gets MAPQ ~0-3 and is excluded, so counts reflect genomes that
# genuinely fit better than their alternatives.
echo "[$(date +%T)] counting"
samtools view -@ "$NCPU" -q 10 -F 0x900 "${OUT}/${SAMPLE}.panel.bam" \
  | awk -F'\t' '{split($3,a,"|"); c[a[1]]++} END{for(g in c) print g"\t"c[g]}' \
  | sort -k2,2nr > "${OUT}/${SAMPLE}.panel_counts.tsv"

# also record ambiguous (multi-genome) reads, for context
AMB=$(samtools view -@ "$NCPU" -F 0x900 "${OUT}/${SAMPLE}.panel.bam" \
      | awk -F'\t' '$5<10' | wc -l)

echo
echo "===== ${SAMPLE} ====="
echo "candidate pairs   : ${NCAND}"
echo "ambiguous (MAPQ<10): ${AMB}"
echo "top panel members:"
head -10 "${OUT}/${SAMPLE}.panel_counts.tsv" | sed 's/^/  /'
echo "[$(date +%T)] done"
