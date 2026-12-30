#!/bin/bash
#SBATCH --job-name=build_ref
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --time=04:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/build_ref_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/build_ref_%j.err
#SBATCH --mail-type=END,FAIL
#
# Build the competitive reference + STAR index for N organisms.
#
# CURRENT SET (from config.sh):
#   host     genome.fa            1,190 contigs, 1.777 Gb, braker.gtf
#   endoluc  Endolucinida         55 contigs, 4.55 Mb, PGAP GFF (4,135 CDS)
#   sym0172  Sym_0172_clean       683 contigs, 3.82 Mb, 3,720 CDS
#
# sym_0172 has contig JBFNIT010000126.1 REMOVED. That 10.9 kb contig recruited
# 1,000-3,000 reads in every sample INCLUDING Untreated, spread across its
# whole length rather than its single CDS - repetitive/mobile-element
# sequence that attracts ambient bacterial reads regardless of treatment.
# Leaving it in would inject pure background into the count matrix and distort
# library-size normalisation for that organism.
#
# Only the HOST annotation enters the splice-junction database; bacterial
# genes have no introns. Symbiont GFFs are used at featureCounts.
#
#   cd $ROOT && sbatch scripts/04a_build_combined_ref.sh
#
# PITFALLS ALREADY FIXED HERE (each cost a failed run earlier):
#   - config sourced via absolute PIPELINE_ROOT: under sbatch, $0 is the SLURM
#     spool copy, so dirname $0 does not find scripts/.
#   - #SBATCH log paths absolute: relative ones resolve against the submission
#     directory.
#   - No `cmd | head` / `sed 2q` / `awk ... exit`: with `set -o pipefail` the
#     upstream SIGPIPE kills the script silently.
#   - combined.fa is rebuilt from scratch every run; a skip-if-exists guard
#     once silently reused a stale file built from the wrong assembly.
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

mkdir -p "$COMB"
cd "$WORK"

module purge
module load $MOD_STAR
module load $MOD_SAMTOOLS

echo "=========================================================="
echo " combined reference build   $(date)"
echo " organisms: ${ORGANISMS[*]}"
echo "=========================================================="
echo

# ---------------------------------------------------------------------------
# 0. preflight - everything must exist before we spend hours on the index
# ---------------------------------------------------------------------------
echo "--- 0. inputs ---"
for org in "${ORGANISMS[@]}"; do
    f="${ORG_FASTA[$org]:-}"; g="${ORG_GFF[$org]:-}"
    [ -n "$f" ] || { echo "ERROR: ORG_FASTA[$org] unset in config.sh" >&2; exit 1; }
    [ -n "$g" ] || { echo "ERROR: ORG_GFF[$org] unset in config.sh" >&2; exit 1; }
    [ -s "$f" ] || { echo "ERROR: FASTA missing for ${org}: $f" >&2; exit 1; }
    [ -s "$g" ] || { echo "ERROR: annotation missing for ${org}: $g" >&2; exit 1; }
    [ -n "${ORG_PREFIX[$org]:-}" ] || { echo "ERROR: ORG_PREFIX[$org] unset" >&2; exit 1; }
    printf "  %-9s %-26s %-26s prefix=%s\n" \
        "$org" "$(basename "$f")" "$(basename "$g")" "${ORG_PREFIX[$org]}"
done

# prefixes must be unique, or the BAM split cannot separate organisms
PFX=$(for o in "${ORGANISMS[@]}"; do echo "${ORG_PREFIX[$o]}"; done | sort)
DUPP=$(echo "$PFX" | uniq -d)
[ -z "$DUPP" ] || { echo "ERROR: duplicate ORG_PREFIX values: $DUPP" >&2; exit 1; }

# ---------------------------------------------------------------------------
# 1. per organism: verify annotation matches assembly, then prefix both
# ---------------------------------------------------------------------------
echo
echo "--- 1. prefixing ---"
: > "$COMB/combined.fa"

for org in "${ORGANISMS[@]}"; do
    P=${ORG_PREFIX[$org]}
    f="${ORG_FASTA[$org]}"
    g="${ORG_GFF[$org]}"
    echo "  [${org}]"

    # An annotation built against a DIFFERENT assembly maps features onto the
    # wrong sequence and produces counts that look fine but are meaningless.
    # This is the check that catches it.
    samtools faidx "$f"
    cut -f1 "${f}.fai" | sort -u > "$COMB/.fa_${org}"
    grep -v '^#' "$g" | cut -f1 | sort -u > "$COMB/.gff_${org}"
    NFA=$(wc -l < "$COMB/.fa_${org}")
    NGF=$(wc -l < "$COMB/.gff_${org}")
    ORPHAN=$(comm -13 "$COMB/.fa_${org}" "$COMB/.gff_${org}" | wc -l)
    echo "    contigs ${NFA}   annot seqids ${NGF}   orphans ${ORPHAN}"
    if [ "$ORPHAN" -ne 0 ]; then
        echo "    ERROR: ${ORPHAN} annotation seqids absent from the FASTA:" >&2
        comm -13 "$COMB/.fa_${org}" "$COMB/.gff_${org}" | head -5 >&2
        exit 1
    fi

    sed "s/^>/>${P}_/" "$f" >> "$COMB/combined.fa"

    # prefix column 1 of the annotation to match; keep comments and tabs
    if [ "$org" = "host" ]; then
        OUTA="$COMB/host.${P}pref.gtf"
        awk -v p="${P}_" 'BEGIN{FS=OFS="\t"} /^#/{print;next} NF>=9{$1=p $1; print}' "$g" > "$OUTA"
        NEX=$(awk -F'\t' '$3=="exon"' "$OUTA" | grep -c 'gene_id')
        echo "    exons with gene_id: ${NEX}"
        [ "$NEX" -gt 0 ] || { echo "    ERROR: no exon carries gene_id" >&2; exit 1; }
    else
        OUTA="$COMB/${org}.${P}pref.gff"
        awk -v p="${P}_" 'BEGIN{FS=OFS="\t"} /^#/{print;next} NF>=9{$1=p $1; print}' "$g" > "$OUTA"
        NCDS=$(awk -F'\t' '$3=="CDS"' "$OUTA" | wc -l)
        NLT=$(awk -F'\t' '$3=="CDS"' "$OUTA" | grep -c 'locus_tag')
        echo "    CDS ${NCDS}   with locus_tag ${NLT}"
        [ "$NCDS" -gt 0 ] || { echo "    ERROR: no CDS features" >&2; exit 1; }
        if [ "$NLT" -lt "$NCDS" ]; then
            echo "    WARNING: $((NCDS-NLT)) CDS lack locus_tag; featureCounts"
            echo "             (ORG_ATTR=${ORG_ATTR[$org]}) will skip those."
        fi
    fi
    echo "    -> $(basename "$OUTA")"
done

# ---------------------------------------------------------------------------
# 2. concatenated reference
# ---------------------------------------------------------------------------
echo
echo "--- 2. combined reference ---"
samtools faidx "$COMB/combined.fa"
NCONTIG=$(wc -l < "$COMB/combined.fa.fai")
GLEN=$(awk '{s+=$2} END{print s}' "$COMB/combined.fa.fai")
echo "  contigs: ${NCONTIG}"
echo "  total bp: ${GLEN}"

dups=$(cut -f1 "$COMB/combined.fa.fai" | sort | uniq -d)
if [ -n "$dups" ]; then
    echo "ERROR: duplicate contig names after prefixing:" >&2
    echo "$dups" | head -5 >&2
    exit 1
fi

# per-organism share of the reference - useful when reading cross-mapping
# later: a symbiont at 0.2% of the sequence space still collects a small
# constant share of ambiguous reads.
echo "  composition:"
for org in "${ORGANISMS[@]}"; do
    P=${ORG_PREFIX[$org]}
    b=$(awk -v p="^${P}_" '$1 ~ p {s+=$2} END{print s+0}' "$COMB/combined.fa.fai")
    awk -v o="$org" -v b="$b" -v g="$GLEN" \
        'BEGIN{printf "    %-9s %12d bp  (%6.3f%%)\n", o, b, 100*b/g}'
done

# ---------------------------------------------------------------------------
# 3. per-organism BED for the split step
# ---------------------------------------------------------------------------
echo
echo "--- 3. BED files ---"
for org in "${ORGANISMS[@]}"; do
    P=${ORG_PREFIX[$org]}
    BED="$COMB/${org}_contigs.bed"
    awk -v p="^${P}_" 'BEGIN{OFS="\t"} $1 ~ p {print $1,0,$2}' "$COMB/combined.fa.fai" > "$BED"
    echo "  ${org}: $(wc -l < "$BED") contigs -> $(basename "$BED")"
    [ -s "$BED" ] || { echo "ERROR: empty BED for ${org}" >&2; exit 1; }
done

# ---------------------------------------------------------------------------
# 4. STAR parameters, derived rather than guessed
# ---------------------------------------------------------------------------
echo
echo "--- 4. STAR parameters ---"
FQ=$(ls "$ANALYSIS"/03_rrna_filtered/*_R1.mRNA.fastq.gz 2>/dev/null | head -1 || true)
[ -n "${FQ:-}" ] || FQ=$(ls "$ANALYSIS"/02_fastp/*_R1.clean.fastq.gz | head -1)
# no `exit` in the awk: an early exit closes the pipe and pipefail kills us
RLEN=${RLEN_OVERRIDE:-$(zcat "$FQ" | awk 'NR==2{print length($0)}')}
OVERHANG=$(( RLEN - 1 ))
SAIDX=$(awk -v g="$GLEN" 'BEGIN{v=int(log(g)/log(2)/2-1); print (v>14)?14:v}')
CHRBIN=$(awk -v g="$GLEN" -v n="$NCONTIG" 'BEGIN{v=int(log(g/n)/log(2)); print (v>18)?18:v}')
echo "  read length (from $(basename "$FQ")): ${RLEN}"
echo "  sjdbOverhang=${OVERHANG}  genomeSAindexNbases=${SAIDX}  genomeChrBinNbits=${CHRBIN}"

# ---------------------------------------------------------------------------
# 5. STAR index
# ---------------------------------------------------------------------------
echo
echo "--- 5. genomeGenerate  $(date +%T) ---"
HP=${ORG_PREFIX[host]}
rm -rf "$REFS/star_index_combined"
mkdir -p "$REFS/star_index_combined"

STAR --runMode genomeGenerate \
     --runThreadN "${SLURM_CPUS_PER_TASK:-16}" \
     --genomeDir "$REFS/star_index_combined" \
     --genomeFastaFiles "$COMB/combined.fa" \
     --sjdbGTFfile "$COMB/host.${HP}pref.gtf" \
     --sjdbGTFfeatureExon exon \
     --sjdbGTFtagExonParentTranscript transcript_id \
     --sjdbGTFtagExonParentGene gene_id \
     --sjdbOverhang "$OVERHANG" \
     --genomeSAindexNbases "$SAIDX" \
     --genomeChrBinNbits "$CHRBIN" \
     --limitSjdbInsertNsj 2000000 \
     --outFileNamePrefix "$COMB/star_gg_" \
     --limitGenomeGenerateRAM 170000000000

# ---------------------------------------------------------------------------
# 6. verify
# ---------------------------------------------------------------------------
echo
echo "--- 6. verification ---"
for f in SA SAindex Genome chrName.txt sjdbList.out.tab; do
    [ -s "$REFS/star_index_combined/$f" ] || { echo "ERROR: missing $f" >&2; exit 1; }
done
echo "  index size: $(du -sh "$REFS/star_index_combined" | cut -f1)"
echo "  contigs in index: $(wc -l < "$REFS/star_index_combined/chrName.txt")"
echo "  splice junctions: $(wc -l < "$REFS/star_index_combined/sjdbList.out.tab")"

echo
echo "--- done $(date) ---"
echo "Next:"
echo "  rm -f ${ANALYSIS}/04_star_competitive/*"
echo "  sbatch --export=ALL,STRICTNESS=strict scripts/04_star_comp.sh"
