#!/usr/bin/env bash
# ============================================================================
# Central configuration - sourced by every pipeline script.
#
# The Loripes pipeline hard-coded "host luna lotti" in five places. Here the
# organism set lives in ONE variable, because for Codakia we do not yet know
# which symbionts are present - that is what the sourmash screen decides. When
# it reports back, edit ORGANISMS and SYM_* below and the whole pipeline
# follows.
# ============================================================================

WORK="${WORK:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

ANALYSIS=$WORK/analysis
REFS=$WORK/references
COMB=$REFS/competitive          # combined reference build dir
META=$WORK/metadata
LOGS=$ANALYSIS/logs

# ---------------------------------------------------------------------------
# Samples: 46 (Loripes had 23). Array directives must say 0-45.
# sample_metadata.tsv is derived from samples.tsv - see 00_prepare.sh
# ---------------------------------------------------------------------------
SAMPLE_SHEET=$META/samples.tsv
readarray -t SAMPLES < <(awk -F'\t' 'NR>1 {print $1}' "$SAMPLE_SHEET")
N_SAMPLES=${#SAMPLES[@]}

# ---------------------------------------------------------------------------
# Organisms in the competitive reference.
# PLACEHOLDER until the screen reports. Contig-name prefixes must match those
# used by 04_build_combined_ref.sh.
# ---------------------------------------------------------------------------
# ===========================================================================
# REPLACE the organism block in config.sh with this.
#
# Generalised to N symbionts. Adding another means: append to ORGANISMS, add
# its prefix/annot/feature/attr entries, and set its FASTA+GFF below. Nothing
# else in the pipeline needs editing - 04a, 05, 06, 07 all loop over
# ORGANISMS.
# ===========================================================================

ORGANISMS=(host endoluc)

declare -A ORG_PREFIX=(
    [host]=HOST
    [endoluc]=ENDOLUC
    [sym0172]=SYM0172
)

# Bacteria: GFF / CDS / locus_tag.   Host: GTF / exon / gene_id.
declare -A ORG_ANNOT=(
    [host]="$COMB/host.HOSTpref.gtf"
    [endoluc]="$COMB/endoluc.ENDOLUCpref.gff"
    [sym0172]="$COMB/sym0172.SYM0172pref.gff"
)
declare -A ORG_ANNOT_FMT=( [host]=GTF     [endoluc]=GFF       [sym0172]=GFF )
declare -A ORG_FEATURE=(   [host]=exon    [endoluc]=CDS       [sym0172]=CDS )
declare -A ORG_ATTR=(      [host]=gene_id [endoluc]=locus_tag [sym0172]=locus_tag )

# --- source FASTA + annotation per organism --------------------------------
# 04a reads these via the ORG_FASTA / ORG_GFF maps below.
HOST_FASTA=$REFS/genome.fa
HOST_GTF=$REFS/braker.gtf
ENDOLUC_FASTA=$REFS/Endolucinida_genomic.fna
ENDOLUC_GFF=$REFS/Endolucina.gff
SYM0172_FASTA=$REFS/Sym_0172_clean.fna
SYM0172_GFF=$REFS/Sym_0172_clean.gff

declare -A ORG_FASTA=(
    [host]="$HOST_FASTA"
    [endoluc]="$ENDOLUC_FASTA"
    [sym0172]="$SYM0172_FASTA"
)
declare -A ORG_GFF=(
    [host]="$HOST_GTF"
    [endoluc]="$ENDOLUC_GFF"
    [sym0172]="$SYM0172_GFF"
)

SAFE=$REFS/symbionts_safe
DEREP_DIR=$WORK/02_derep

# ---------------------------------------------------------------------------
# Library chemistry
# ---------------------------------------------------------------------------
# Strandedness for featureCounts: 2 = reverse (dUTP protocols incl. Watchmaker).
# CONFIRM for this kit before trusting counts - 08 has a check.
STRANDEDNESS=2
UMI_LEN=12                                   # verified by 01, which warns on mismatch

# ---------------------------------------------------------------------------
# Modules (same versions as the Loripes run, for reproducibility)
# ---------------------------------------------------------------------------
MOD_PYTHON="Python/3.13.5-GCCcore-14.3.0"
MOD_FASTP="fastp/1.3.3"
MOD_BOWTIE2="Bowtie2/2.5.5-GCC-14.3.0"
MOD_STAR="STAR/2.7.11b-GCC-13.3.0"
MOD_SAMTOOLS="SAMtools/1.21-GCC-13.3.0"
MOD_UMITOOLS="UMI-tools/1.1.6-foss-2023a"
MOD_SAMTOOLS_OLD="SAMtools/1.18-GCC-12.3.0"   # pairs with the UMI-tools toolchain
MOD_SUBREAD="Subread/2.1.1-GCC-13.2.0"
MOD_R="R/4.5.2-gfbf-2025b"
MOD_SEQKIT="SeqKit/2.8.2"

mkdir -p "$LOGS"

# helper: resolve this array task's sample
this_sample() {
    local i=${SLURM_ARRAY_TASK_ID:-0}
    [ "$i" -lt "$N_SAMPLES" ] || { echo "ERROR: task $i >= $N_SAMPLES samples" >&2; exit 1; }
    echo "${SAMPLES[$i]}"
}
