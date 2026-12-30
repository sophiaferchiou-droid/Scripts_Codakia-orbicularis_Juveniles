#!/bin/bash
#SBATCH --job-name=panel_idx
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/panel_idx_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/panel_idx_%j.err
#
# Build a COMPETITIVE PANEL of candidate symbiont genomes, so reads choose
# between them instead of being forced onto Endolucinida.
#
# WHY THE 95% REPRESENTATIVES: 355 genomes are far too redundant to compete
# meaningfully - within a cluster they are >99% identical and every read
# multi-maps. The 31 species-level representatives are >5% divergent from each
# other, which is enough for a read to prefer one.
#
# Each genome's contigs are prefixed with its safe_id so read counts can be
# attributed back. Any extra genomes you drop into references/panel_extra/
# (e.g. Sedimenticola) are included automatically.
#
#   cd $ROOT && sbatch scripts/rnaseq/06a_build_symbiont_panel.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

SAFE=$REFS/symbionts_safe
PANEL=$REFS/panel
EXTRA=$REFS/panel_extra
REPS=$WORK/02_derep/representatives_ANI95p0.txt
mkdir -p "$PANEL" "$EXTRA"

module purge
module load $MOD_BOWTIE2
module load $MOD_SAMTOOLS

[ -s "$REPS" ] || { echo "ERROR: $REPS missing (Track B step 3)." >&2; exit 1; }

echo "=========================================================="
echo " symbiont panel build   $(date)"
echo "=========================================================="

# --- 1. concatenate representatives, prefixing contigs ---------------------
: > "$PANEL/panel.fa"
: > "$PANEL/panel_members.tsv"
printf "panel_id\tsource\tcontigs\tbp\n" > "$PANEL/panel_members.tsv"

n=0
while read -r g; do
    f="$SAFE/${g}.fna"
    [ -s "$f" ] || { echo "  WARN: ${g}.fna missing"; continue; }
    sed "s/^>/>${g}|/" "$f" >> "$PANEL/panel.fa"
    c=$(grep -c '^>' "$f")
    b=$(grep -v '^>' "$f" | tr -d '\n' | wc -c)
    printf "%s\t%s\t%s\t%s\n" "$g" "$(basename "$f")" "$c" "$b" >> "$PANEL/panel_members.tsv"
    n=$((n+1))
done < "$REPS"
echo "  representatives added: ${n}"

# --- 2. any extra genomes the user supplied --------------------------------
# Drop e.g. a Sedimenticola genome here as <name>.fna and it joins the panel.
shopt -s nullglob
for f in "$EXTRA"/*.fna "$EXTRA"/*.fa; do
    g=$(basename "$f" | sed 's/\.\(fna\|fa\)$//' | tr -cd 'A-Za-z0-9_-')
    sed "s/^>/>EXTRA_${g}|/" "$f" >> "$PANEL/panel.fa"
    c=$(grep -c '^>' "$f")
    b=$(grep -v '^>' "$f" | tr -d '\n' | wc -c)
    printf "EXTRA_%s\t%s\t%s\t%s\n" "$g" "$(basename "$f")" "$c" "$b" >> "$PANEL/panel_members.tsv"
    echo "  extra genome: ${g}"
done
shopt -u nullglob

# --- 3. the reference currently in use, for direct comparison --------------
sed "s/^>/>REF_Endolucinida|/" "$ENDOLUC_FASTA" >> "$PANEL/panel.fa"
printf "REF_Endolucinida\t%s\t%s\t%s\n" "$(basename "$ENDOLUC_FASTA")" \
    "$(grep -c '^>' "$ENDOLUC_FASTA")" \
    "$(grep -v '^>' "$ENDOLUC_FASTA" | tr -d '\n' | wc -c)" >> "$PANEL/panel_members.tsv"

echo
echo "  panel members : $(( $(wc -l < "$PANEL/panel_members.tsv") - 1 ))"
echo "  panel contigs : $(grep -c '^>' "$PANEL/panel.fa")"
echo "  panel bp      : $(grep -v '^>' "$PANEL/panel.fa" | tr -d '\n' | wc -c)"

dups=$(grep '^>' "$PANEL/panel.fa" | sort | uniq -d)
[ -n "$dups" ] && { echo "ERROR: duplicate contig names" >&2; echo "$dups" | head >&2; exit 1; }

# --- 4. index --------------------------------------------------------------
echo
echo "[$(date +%T)] bowtie2-build"
bowtie2-build --threads "${SLURM_CPUS_PER_TASK:-8}" \
    "$PANEL/panel.fa" "$PANEL/panel" > "$PANEL/bowtie2_build.log" 2>&1
samtools faidx "$PANEL/panel.fa"

echo "[$(date +%T)] done"
ls -lh "$PANEL"/panel*.bt2* | head
echo
echo "Next: bash scripts/submit.sh rnaseq/06b_symbiont_panel_map.sh"
