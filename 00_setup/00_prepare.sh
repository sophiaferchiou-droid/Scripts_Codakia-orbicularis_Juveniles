#!/usr/bin/env bash
# Create sample-named symlinks to the raw FASTQs, including the separate UMI
# read, and verify every sample resolves. Run on the login node before anything
# else.   bash scripts/00_prepare.sh
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/config.sh"

RAW=$WORK/00_raw/demultiplexed
LINKS=$ANALYSIS/00_fastq
mkdir -p "$LINKS"

echo "Samples in sheet: $N_SAMPLES"
missing=0

while IFS=$'\t' read -r sample run rest; do
    [ "$sample" = "sample_id" ] && continue
    d="$RAW/$run"
    [ -d "$d" ] || { echo "MISSING DIR: $run ($sample)"; missing=$((missing+1)); continue; }

    for tag in R1 R2; do
        shopt -s nullglob
        f=( "$d/${run}"_S*_"${tag}"_001.fastq.gz )
        shopt -u nullglob
        if [ ${#f[@]} -eq 0 ]; then
            echo "MISSING: $sample $tag"; missing=$((missing+1)); continue
        fi
        ln -sfn "${f[0]}" "$LINKS/${sample}_${tag}.fastq.gz"
    done

    # The UMI read lives in its own file: <run>_UMI_S*_I1_001.fastq.gz
    # (In the Loripes run the UMI arrived differently - this is the main
    #  input-shape difference between the two projects.)
    shopt -s nullglob
    u=( "$d/${run}"_UMI_S*_I1_001.fastq.gz )
    shopt -u nullglob
    if [ ${#u[@]} -eq 0 ]; then
        echo "MISSING: $sample UMI"; missing=$((missing+1))
    else
        ln -sfn "${u[0]}" "$LINKS/${sample}_UMI.fastq.gz"
    fi
done < "$SAMPLE_SHEET"

echo
echo "links created : $(ls -1 "$LINKS" | wc -l)   (expect $((N_SAMPLES*3)))"
echo "problems      : $missing"
echo
echo "== broken links =="
find "$LINKS" -xtype l -print || echo "none"

# ---------------------------------------------------------------------------
# UMI length check - drives UMI_LEN in config.sh and the fastp settings
# ---------------------------------------------------------------------------
echo
echo "== UMI read length (first sample) =="
first=${SAMPLES[0]}
zcat "$LINKS/${first}_UMI.fastq.gz" | head -8
echo
len=$(zcat "$LINKS/${first}_UMI.fastq.gz" | sed -n '2p' | tr -d '\n' | wc -c)
echo "observed UMI length: $len   (config.sh has UMI_LEN=$UMI_LEN)"
[ "$len" -ne "$UMI_LEN" ] && echo "  -> MISMATCH: update UMI_LEN in config.sh"

echo
echo "== R1/R2 read length =="
zcat "$LINKS/${first}_R1.fastq.gz" | sed -n '2p' | wc -c
zcat "$LINKS/${first}_R2.fastq.gz" | sed -n '2p' | wc -c
