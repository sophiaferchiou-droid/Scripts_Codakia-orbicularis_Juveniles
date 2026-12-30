#!/bin/bash
#SBATCH --job-name=smashdb
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=8:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/logs/smashdb_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/logs/smashdb_%j.err
#SBATCH --mail-type=END,FAIL
#
# Track B, step 4a. Build the sourmash reference database ONCE from the 95%
# ANI cluster representatives plus the host genome.
#
# The host goes in deliberately: it gives a per-sample host / symbiont /
# unexplained breakdown for free, which is the key QC number for dual RNA-seq.
#
#   cd $ROOT && sbatch scripts/refsel/04a_build_signatures.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/env.sh" screen
require_tool sourmash

REPS="${DEREP}/representatives_ANI99p0.txt"
DBDIR="${SCREEN}/db"
SIGDIR="${DBDIR}/sigs"
HOST_FASTA="${REFS}/genome.fa"
mkdir -p "${SIGDIR}"

[ -s "${REPS}" ] || {
    echo "ERROR: ${REPS} missing - run 03_cluster_representatives.py first." >&2
    exit 1; }

NREP=$(wc -l < "${REPS}")
echo "[$(date +%T)] sketching ${NREP} representative genomes"

n=0
while read -r g; do
    n=$((n+1))
    [ -s "${SIGDIR}/${g}.sig.zip" ] && continue
    [ -f "${SAFE}/${g}.fna" ] || { echo "  WARN: ${g}.fna missing, skipped"; continue; }
    sourmash sketch dna -p k=31,scaled=1000 \
        --name "${g}" -o "${SIGDIR}/${g}.sig.zip" "${SAFE}/${g}.fna" > /dev/null
    if [ $((n % 25)) -eq 0 ]; then echo "  [$(date +%T)] ${n}/${NREP}"; fi
done < "${REPS}"
echo "  [$(date +%T)] ${n}/${NREP} done"

# Host: 1.81 Gb, coarser scaled keeps the sketch manageable
if [ ! -s "${SIGDIR}/HOST_Codakia.sig.zip" ]; then
    echo "[$(date +%T)] sketching host genome (slowest step)"
    sourmash sketch dna -p k=31,scaled=1000 \
        --name "HOST_Codakia" -o "${SIGDIR}/HOST_Codakia.sig.zip" "${HOST_FASTA}"
fi

# The annotated Endolucinida reference, as a named comparison point
if [ -s "${REFS}/Endolucinida_genomic.fna" ] && \
   [ ! -s "${SIGDIR}/REF_Endolucinida.sig.zip" ]; then
    sourmash sketch dna -p k=31,scaled=1000 \
        --name "REF_Endolucinida" -o "${SIGDIR}/REF_Endolucinida.sig.zip" \
        "${REFS}/Endolucinida_genomic.fna"
fi

echo "[$(date +%T)] indexing"
rm -f "${DBDIR}/symbionts_ANI99.sbt.zip"
sourmash index -k 31 "${DBDIR}/symbionts_ANI99.sbt.zip" "${SIGDIR}"/*.sig.zip

echo "[$(date +%T)] done"
ls -lh "${DBDIR}/symbionts_ANI99.sbt.zip"
