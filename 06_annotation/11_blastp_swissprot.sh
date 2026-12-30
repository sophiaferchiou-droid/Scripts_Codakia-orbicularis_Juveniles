#!/bin/bash
#SBATCH --job-name=blastp_sprot
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=analysis/logs/blastp_sprot.out
#SBATCH --mail-type=BEGIN,END,FAIL

# Search all BRAKER-predicted proteins against UniProt/SwissProt with DIAMOND
# blastp, and collapse the result to one best hit per gene. This complements
# the InterProScan domain annotation: InterPro says which domains a protein
# carries, SwissProt says which characterised protein it most resembles.
# The two are kept as separate columns; they are not merged by e-value, which
# would be meaningless across a domain HMM and a sequence alignment.
#
# Before the first run, build the database on the LOGIN node (compute nodes
# have no outbound network):
#
#   cd /lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/references
#   mkdir -p swissprot && cd swissprot
#   wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
#   gunzip -c uniprot_sprot.fasta.gz > uniprot_sprot.fasta
#   module load <diamond module>   # see MOD_DIAMOND below
#   diamond makedb --in uniprot_sprot.fasta -d sprot
#   grep -c '^>' uniprot_sprot.fasta     # note this number for the methods

set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

DB=$ROOT/references/swissprot/sprot.dmnd
OUT=$ROOT/analysis/11_blastp_swissprot
LOGS=$ROOT/analysis/logs
mkdir -p "$OUT" "$LOGS"
cd "$ROOT"

# ---------------------------------------------------------------------------
# Newest 2.1.x on the GCC-13.3.0 toolchain, matching SAMtools/1.21-GCC-13.3.0
# used elsewhere in this project. LISC also carries 2.2.x on GCC-14.3.0; those
# work equally well here but mix toolchains if loaded beside the modules above.
MOD_DIAMOND="DIAMOND/2.1.11-GCC-13.3.0"

module purge
module load "$MOD_DIAMOND"
diamond --version

# ---------------------------------------------------------------------------
# Locate the predicted proteome. BRAKER writes braker.aa; older runs may have
# augustus.hints.aa. Set PROT explicitly if neither is found.
# This is the HOST proteome. Do not point it at references/Endolucina_protein.faa,
# which is the symbiont and is annotated separately.
PROT=$ROOT/references/braker.aa
[[ -s "$PROT" ]] || { echo "ERROR: $PROT missing or empty." >&2; exit 1; }
[[ -s "$DB" ]] || { echo "ERROR: $DB missing - build it on the login node (see header)." >&2; exit 1; }

echo "proteins : $PROT  ($(grep -c '^>' "$PROT") sequences)"
echo "database : $DB"

# ---------------------------------------------------------------------------
# Top 5 hits per protein, not 1: when the top hits disagree the name is not
# trustworthy, and that is worth being able to see.
diamond blastp \
  --query "$PROT" \
  --db "$DB" \
  --out "$OUT/blastp_sprot.tsv" \
  --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle \
  --evalue 1e-5 \
  --max-target-seqs 5 \
  --very-sensitive \
  --threads "${SLURM_CPUS_PER_TASK:-16}" \
  2>&1 | tee "$LOGS/blastp_sprot_console.log"

# ---------------------------------------------------------------------------
# BRAKER names proteins by transcript (g4737.t1), while the DESeq2 tables key
# on gene (g4737). Collapse to one best hit per GENE, not per transcript, or
# the join downstream produces several rows per gene. Stripping .tN is a no-op
# if the headers are already gene-level.
awk -F'\t' 'BEGIN{OFS="\t"} { g=$1; sub(/\.t[0-9]+$/, "", g); print g, $0 }' \
  "$OUT/blastp_sprot.tsv" \
  | sort -k1,1 -k13,13gr -k12,12g \
  | awk -F'\t' '!seen[$1]++' \
  > "$OUT/blastp_sprot.best.tsv"

{
  printf 'gene_id\tprotein_id\tsprot_acc\tsprot_gene\tsprot_desc\tpident\tevalue\tbitscore\n'
  awk -F'\t' 'BEGIN{OFS="\t"}
    {
      acc = $3
      split(acc, a, "|"); if (length(a) >= 2) acc = a[2]

      title = $14
      gene = "NA"
      if (match(title, /GN=[^ ]+/)) gene = substr(title, RSTART+3, RLENGTH-3)

      # description = text between the first space and the first OS=/GN=/PE= tag
      desc = title
      sub(/^[^ ]+ /, "", desc)
      sub(/ (OS|OX|GN|PE|SV)=.*$/, "", desc)
      if (desc == "") desc = "NA"

      print $1, $2, acc, gene, desc, $4, $12, $13
    }' "$OUT/blastp_sprot.best.tsv"
} > "$OUT/sprot_best_hit.tsv"

NP=$(grep -c '^>' "$PROT")
NG=$(grep '^>' "$PROT" | sed 's/^>//; s/[[:space:]].*//; s/\.t[0-9]*$//' | sort -u | wc -l)
NH=$(( $(wc -l < "$OUT/sprot_best_hit.tsv") - 1 ))
echo
echo "proteins searched      : $NP"
echo "genes represented      : $NG"
echo "genes with a hit       : $NH"
echo "genes without a hit    : $(( NG - NH ))"
echo "best-hit table         : $OUT/sprot_best_hit.tsv"
echo
echo "Next: join sprot_best_hit.tsv to the InterProScan table on gene_id,"
echo "keeping both annotations as separate columns. Use the SwissProt gene"
echo "name for figure labels only; keep InterPro for gene-set membership."

# ---------------------------------------------------------------------------
# BLAST+ alternative, if no DIAMOND module is available. Slower (hours rather
# than minutes for this proteome) so raise --time accordingly.
#
#   module load BLAST+/2.16.0-gompi-2023b
#   makeblastdb -in uniprot_sprot.fasta -dbtype prot -out sprot   # login node
#   blastp -query "$PROT" -db $ROOT/references/swissprot/sprot \
#          -out "$OUT/blastp_sprot.tsv" -evalue 1e-5 -max_target_seqs 5 \
#          -num_threads "${SLURM_CPUS_PER_TASK:-16}" \
#          -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle'
#
# The collapse step above works unchanged on BLAST+ output.
