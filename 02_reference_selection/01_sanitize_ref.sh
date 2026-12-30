#!/usr/bin/env bash
# Build a clean, script-safe view of the symbiont genome collection, and
# report the state of all references.
#
# WHY: several .fna filenames contain single quotes, double quotes, parentheses
# and spaces, e.g.
#   MAG_..._sp_(ex_Myrtea_sp_'scaly_one'_KF741663)_isolate_3502F_Th1_....fna
# Those break `for f in *.fna`, skani file lists and snakemake wildcards in
# ways that fail quietly. We make safe symlinks + a mapping table and never
# touch the originals.
#
# Run on the LOGIN NODE (symlinks + a header scan). ~1 minute.
#   bash scripts/01_sanitize_references.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/env.sh"   # no conda env needed - pure shell

SYM="${REFS}/symbionts"
mkdir -p "${SAFE}"

# ---------------------------------------------------------------------------
# 1. Safe symlinks + mapping table
#    Species parsing is deliberately more careful than a bare
#    'Thiodiazotropha_[a-z]+' match, which lumps every unnamed lineage into a
#    single meaningless "sp" bucket. Named species are captured properly;
#    unnamed ones keep their distinguishing token (CTENA5, INDO1, ex_Lucinoma
#    ...) so the report stays informative. NOTE: these labels are for display
#    only - all clustering downstream is purely sequence-based.
# ---------------------------------------------------------------------------
MAP="${META}/symbiont_genome_map.tsv"
printf "safe_id\tspecies\tlineage\tisolate\toriginal_filename\n" > "${MAP}"

i=0
while IFS= read -r -d '' f; do
    i=$((i+1))
    id=$(printf "sym_%04d" "$i")
    base=$(basename "$f")

    # named species epithet, excluding the generic "sp"
    sp=$(printf '%s' "$base" \
         | grep -oP 'Thiodiazotropha_(?!sp)[a-z]+' | head -1 || true)

    if [ -n "$sp" ]; then
        lineage="${sp}"
    else
        sp="Thiodiazotropha_sp"
        # unnamed: keep whatever distinguishes it
        lineage=$(printf '%s' "$base" | grep -oP '(?<=\(ex_)[A-Za-z_]+' | head -1 || true)
        if [ -n "$lineage" ]; then
            lineage="ex_${lineage}"
        else
            lineage=$(printf '%s' "$base" \
                | grep -oP '(?<=isolate_)(CTENA[0-9]|INDO[0-9]|AUST[0-9]|LCAP[0-9]|Spart)' \
                | head -1 || true)
            [ -z "$lineage" ] && lineage="sp_unassigned"
        fi
    fi

    iso=$(printf '%s' "$base" | grep -oP '(?<=isolate_)[A-Za-z0-9_]+' | head -1 || true)
    [ -z "$iso" ] && iso="NA"

    ln -sfn "$f" "${SAFE}/${id}.fna"
    printf "%s\t%s\t%s\t%s\t%s\n" "$id" "$sp" "$lineage" "$iso" "$base" >> "${MAP}"
done < <(find "${SYM}" -maxdepth 1 -name '*.fna' -print0 | sort -z)

echo "Linked ${i} symbiont genomes -> ${SAFE}"
echo "Mapping table: ${MAP}"
echo

echo "== genomes per named species =="
cut -f2 "${MAP}" | tail -n +2 | sort | uniq -c | sort -rn
echo
echo "== unnamed lineages broken out =="
awk -F'\t' 'NR>1 && $2=="Thiodiazotropha_sp" {print $3}' "${MAP}" \
    | sort | uniq -c | sort -rn | head -20
echo

# ---------------------------------------------------------------------------
# 2. Contig-header collision check
# ---------------------------------------------------------------------------
echo "== duplicate contig names across genomes =="
for f in "${SAFE}"/*.fna; do
    id=$(basename "$f" .fna)
    grep '^>' "$f" | sed 's/^>//' | cut -d' ' -f1 | sed "s|^|${id}\t|"
done > "${META}/all_contig_headers.tsv"

total=$(wc -l < "${META}/all_contig_headers.tsv")
uniq_n=$(cut -f2 "${META}/all_contig_headers.tsv" | sort -u | wc -l)
echo "  contigs total : ${total}"
echo "  unique names  : ${uniq_n}"
if [ "$total" -ne "$uniq_n" ]; then
    echo "  -> COLLISIONS. A concatenated reference must use per-genome prefixes."
    cut -f2 "${META}/all_contig_headers.tsv" | sort | uniq -d | head -5 | sed 's/^/     e.g. /'
else
    echo "  -> no collisions; concatenation is safe."
fi
echo

# ---------------------------------------------------------------------------
# 3. Host + symbiont reference status
# ---------------------------------------------------------------------------
echo "== FASTA references =="
for f in "${REFS}/Codakia_genomic.fna" "${REFS}/Endolucinida_genomic.fna"; do
    [ -f "$f" ] || { echo "  MISSING: $(basename "$f")"; continue; }
    n=$(grep -c '^>' "$f")
    bp=$(grep -v '^>' "$f" | tr -d '\n' | wc -c)
    printf "  %-28s %6d contigs  %13d bp\n" "$(basename "$f")" "$n" "$bp"
done
echo

echo "== annotations =="
shopt -s nullglob
ann=("${REFS}"/*.gff "${REFS}"/*.gff3 "${REFS}"/*.gtf)
if [ ${#ann[@]} -eq 0 ]; then
    echo "  none found"
else
    for a in "${ann[@]}"; do
        nf=$(grep -vc '^#' "$a")
        ncds=$(grep -v '^#' "$a" | awk -F'\t' '$3=="CDS"' | wc -l)
        printf "  %-28s %7d features  %5d CDS\n" "$(basename "$a")" "$nf" "$ncds"
    done
fi
shopt -u nullglob
echo
echo "  NOTE: host (Codakia) annotation is still outstanding - it blocks host"
echo "        read counting, but nothing in scripts 02-05."
