#!/usr/bin/env bash
# One-time reorganisation of $ROOT/scripts into two clear tracks.
#
# SAFE TO RUN WHILE JOBS ARE QUEUED? No. SLURM reads a script at submission
# time, so already-running jobs are unaffected - but anything you submit
# afterwards must use the new paths. Run this between submissions.
#
#   bash organize.sh          # dry run, shows what would move
#   bash organize.sh --apply  # actually move
set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

S="$ROOT/scripts"
APPLY=0
[ "${1:-}" = "--apply" ] && APPLY=1

move() {
    local src="$S/$1" dst="$S/$2"
    [ -e "$src" ] || { echo "  skip (absent): $1"; return; }
    if [ "$APPLY" -eq 1 ]; then
        mkdir -p "$(dirname "$dst")"
        mv "$src" "$dst"
        echo "  moved: $1 -> $2"
    else
        echo "  would move: $1 -> $2"
    fi
}

echo "== Track A: RNA-seq pipeline -> scripts/rnaseq/ =="
for f in 00_prepare.sh 01_umi_inject.sh inject_umi.py 02_fastp.sh \
         03a_build_rrna_ref.sh 03_rrna_filter.sh 03b_rrna_report.sh \
         04a_build_combined_ref.sh 04_star_comp.sh 05_bam_split.sh \
         06_dedup.sh 07_featurecounts.sh 09_deseq2.sh deseq2_analysis.R; do
    move "$f" "rnaseq/$f"
done

echo
echo "== Track B: reference selection -> scripts/refsel/ =="
for f in 01_sanitize_references.sh 02_skani_ani.sh \
         03_cluster_representatives.py 04a_build_signatures.sh \
         04_sourmash_screen.sh 05_summarize_screen.py; do
    move "$f" "refsel/$f"
done

echo
echo "== shared, staying at scripts/ =="
for f in config.sh env.sh submit.sh 00_setup_envs.sh; do
    [ -e "$S/$f" ] && echo "  $f"
done

if [ "$APPLY" -eq 0 ]; then
    echo
    echo "Dry run. Re-run with --apply to move."
else
    echo
    echo "Done. All scripts source \$PIPELINE_ROOT/scripts/{config,env}.sh by"
    echo "absolute path, so nothing breaks. Submit with the new prefix:"
    echo "  sbatch scripts/rnaseq/04_star_comp.sh"
    echo "  sbatch scripts/refsel/02_skani_ani.sh"
fi
