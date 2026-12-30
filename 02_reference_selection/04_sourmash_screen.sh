#!/bin/bash
#SBATCH --job-name=smash
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --array=0-42%12
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/logs/smash_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/logs/smash_%A_%a.err
#SBATCH --mail-type=END,FAIL
#
# Track B, step 4. Which symbiont(s) are actually in each sample?
#
# k-mer containment (sourmash gather) rather than alignment: it solves a
# minimum-set-cover over k-mers, so near-identical references are handled
# correctly by construction - a k-mer shared by 80 genomes is unique to none
# of them. An aligner would scatter those reads or discard them.
#
# Reads come from analysis/02_fastp (adapter-trimmed, pre-rRNA-filter), so the
# rRNA fraction is still present and contributes to the host/symbiont picture.
#
# ARRAY: 0-42 = 43 samples. Or: bash scripts/submit.sh refsel/04_sourmash_screen.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/env.sh" screen

module load seqtk/1.5-GCC-14.3.0
require_tool sourmash seqtk

DB="${SCREEN}/db/symbionts_ANI99.sbt.zip"
OUT="${SCREEN}/gather"
SUB="${SCREEN}/subsampled"
SHEET="${META}/samples.tsv"
mkdir -p "${OUT}" "${SUB}"

[ -s "${DB}" ]    || { echo "ERROR: ${DB} missing - run 04a first." >&2; exit 1; }
[ -s "${SHEET}" ] || { echo "ERROR: ${SHEET} missing." >&2; exit 1; }

# --- this task's sample ----------------------------------------------------
TASK="${SLURM_ARRAY_TASK_ID:-0}"
SAMPLE=$(awk -F'\t' -v n=$((TASK+2)) 'NR==n{print $1}' "${SHEET}")
[ -n "${SAMPLE}" ] || { echo "ERROR: no sample at row ${TASK}" >&2; exit 1; }
echo "[$(date +%T)] task ${TASK}: ${SAMPLE}"

R1="${FASTP}/${SAMPLE}_R1.clean.fastq.gz"
R2="${FASTP}/${SAMPLE}_R2.clean.fastq.gz"
for f in "$R1" "$R2"; do
    [ -s "$f" ] || { echo "ERROR: missing $f" >&2; exit 1; }
done

# --- idempotence -----------------------------------------------------------
if [ -s "${OUT}/${SAMPLE}_gather.csv" ]; then
    echo "  already complete - skipping"
    exit 0
fi

# --- subsample: 1M pairs detects a dominant symbiont easily ----------------
N=1000000
if [ ! -s "${SUB}/${SAMPLE}_sub_R1.fq.gz" ]; then
    echo "[$(date +%T)] subsampling ${N} pairs"
    seqtk sample -s100 "$R1" ${N} | gzip -1 > "${SUB}/${SAMPLE}_sub_R1.fq.gz"
    seqtk sample -s100 "$R2" ${N} | gzip -1 > "${SUB}/${SAMPLE}_sub_R2.fq.gz"
fi

# --- sketch (abund tracks k-mer multiplicity) ------------------------------
SIG="${OUT}/${SAMPLE}.sig.zip"
if [ ! -s "${SIG}" ]; then
    echo "[$(date +%T)] sketching"
    sourmash sketch dna -p k=31,scaled=1000,abund \
        --name "${SAMPLE}" -o "${SIG}" \
        "${SUB}/${SAMPLE}_sub_R1.fq.gz" "${SUB}/${SAMPLE}_sub_R2.fq.gz"
fi

# --- gather ----------------------------------------------------------------
echo "[$(date +%T)] gather"
sourmash gather "${SIG}" "${DB}" \
    -k 31 --threshold-bp 50000 \
    -o "${OUT}/${SAMPLE}_gather.csv" \
    2>&1 | tee "${OUT}/${SAMPLE}_gather.log"

[ -s "${OUT}/${SAMPLE}_gather.csv" ] || \
    echo "  NOTE: no matches above threshold for ${SAMPLE}"

echo "[$(date +%T)] done ${SAMPLE}"
