#!/bin/bash
#SBATCH --job-name=skani
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=05:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/logs/skani_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/logs/skani_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#
# All-vs-all ANI across the 355 symbiont genomes (Track B, step 1).
#
# WHY: many of these MAGs are >99% ANI to each other. Mapping reads against
# the full set would scatter every conserved-gene read across dozens of
# genomes. Dereplication is a correctness requirement, not an optimisation.
#
# skani over fastANI/dRep: built for MAG-scale comparison, ~10x faster, and
# needs no CheckM run first.
#
#   cd $ROOT && sbatch scripts/02_skani_ani.sh
#
# NOTES ON PAST FAILURES IN THIS PIPELINE, all fixed here:
#  - $0 under sbatch points at the SLURM spool copy, not scripts/, so config
#    is sourced via an absolute PIPELINE_ROOT.
#  - #SBATCH log paths are absolute; relative ones resolve against the
#    submission directory.
#  - No `cmd | head`/`sed q`/`awk exit` pipelines: with `set -o pipefail` the
#    upstream SIGPIPE kills the script silently.
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/env.sh"

module load skani/0.3.2-GCCcore-14.3.0
module load SeqKit/2.13.0

mkdir -p "${DEREP}"
cd "${ROOT}"

NCPU="${SLURM_CPUS_PER_TASK:-16}"

# --- preflight -------------------------------------------------------------
shopt -s nullglob
GENOMES=( "${SAFE}"/*.fna )
shopt -u nullglob
NGEN=${#GENOMES[@]}

[ "$NGEN" -gt 1 ] || {
    echo "ERROR: found ${NGEN} genomes in ${SAFE}" >&2
    echo "  Run scripts/01_sanitize_references.sh first." >&2
    exit 1
}

# Every entry is a symlink into references/symbionts/ - a broken one would
# make skani fail deep into the run rather than now.
BROKEN=0
for g in "${GENOMES[@]}"; do
    [ -r "$g" ] || { echo "  unreadable: $g"; BROKEN=$((BROKEN+1)); }
done
[ "$BROKEN" -eq 0 ] || { echo "ERROR: ${BROKEN} unreadable genome links" >&2; exit 1; }

echo "=========================================================="
echo " skani ANI   $(date)"
echo "=========================================================="
echo "genomes : ${NGEN}"
echo "threads : ${NCPU}"
echo "output  : ${DEREP}"
echo

# A file list avoids a 355-argument command line and is what we reuse below.
LIST="${DEREP}/genome_list.txt"
printf '%s\n' "${GENOMES[@]}" > "${LIST}"

# --- 1. assembly stats (needed to pick cluster representatives) ------------
if [ -s "${DEREP}/genome_stats.tsv" ]; then
    echo "[$(date +%T)] genome_stats.tsv exists - skipping"
else
    echo "[$(date +%T)] seqkit stats"
    seqkit stats -a -T --infile-list "${LIST}" > "${DEREP}/genome_stats.tsv"
fi
echo "  rows: $(wc -l < "${DEREP}/genome_stats.tsv")"

# --- 2. all-vs-all ANI -----------------------------------------------------
# --slow : better accuracy in the 95-99.9% band, which is exactly where these
#          MAGs sit. Drop it if wall time gets tight (~3x faster, precision
#          cost matters only at the 99% threshold).
# -s 90  : report down to 90% ANI so between-species structure is visible.
if [ -s "${DEREP}/ani_matrix.tsv" ]; then
    echo "[$(date +%T)] ani_matrix.tsv exists - skipping"
else
    echo "[$(date +%T)] skani triangle (${NGEN} x ${NGEN})"
    skani triangle \
        -t "${NCPU}" \
        --slow \
        -s 90 \
        --full-matrix \
        -l "${LIST}" \
        -o "${DEREP}/ani_matrix.tsv"
fi

if [ -s "${DEREP}/ani_pairs.tsv" ]; then
    echo "[$(date +%T)] ani_pairs.tsv exists - skipping"
else
    echo "[$(date +%T)] skani dist (sparse pairwise)"
    skani dist \
        -t "${NCPU}" \
        --slow \
        -s 90 \
        --ql "${LIST}" \
        --rl "${LIST}" \
        -o "${DEREP}/ani_pairs.tsv"
fi

# --- 3. report -------------------------------------------------------------
echo
echo "[$(date +%T)] done"
echo "  ani_matrix.tsv : $(wc -l < "${DEREP}/ani_matrix.tsv") lines"
echo "  ani_pairs.tsv  : $(wc -l < "${DEREP}/ani_pairs.tsv") lines"
echo

# Quick sense of the clustering structure before the proper clustering step.
echo "== ANI distribution of off-diagonal pairs =="
awk -F'\t' 'NR>1 && $1!=$2 {
    a=$3+0
    if (a>=99.9) b["99.9-100"]++
    else if (a>=99) b["99.0-99.9"]++
    else if (a>=97) b["97.0-99.0"]++
    else if (a>=95) b["95.0-97.0"]++
    else b["<95"]++
    n++
} END {
    for (k in b) printf "  %-12s %8d  (%5.1f%%)\n", k, b[k], 100*b[k]/n
    printf "  total pairs reported: %d\n", n
}' "${DEREP}/ani_pairs.tsv"

echo
echo "Next:"
echo "  source ${PIPELINE_ROOT}/scripts/env.sh derep"
echo "  python ${PIPELINE_ROOT}/scripts/03_cluster_representatives.py \\"
echo "      --ani ${DEREP}/ani_pairs.tsv --stats ${DEREP}/genome_stats.tsv \\"
echo "      --map ${META}/symbiont_genome_map.tsv --outdir ${DEREP}"
