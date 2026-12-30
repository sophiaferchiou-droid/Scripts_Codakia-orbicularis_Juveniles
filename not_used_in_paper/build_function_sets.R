# ============================================================================
# build_function_sets.R  —  Codakia host
#
# Domain-anchored functional gene sets, adapted from the Loripes
# build_function_sets.R. The point is the same: stop relying on a single
# best-hit description, which is vertebrate-anchored where it comes from
# PANTHER and misses the lineage-specific invertebrate expansions (TLR, C1q,
# FReP, CTL, AMPs) that matter in a bivalve.
#
# THREE THINGS CARRIED OVER FROM THE LORIPES VERSION, each fixing a real
# weakness in the first Codakia immune panel:
#
#   1. EVIDENCE TIERS. A gene joins a set via
#        domain    - an InterPro accession from a domain-level database
#                    (Pfam, SMART, PROSITE, CDD, SUPERFAMILY, Gene3D, NCBIfam)
#        family    - PANTHER/FunFam only; family-level, less precise
#        keyword   - description text only, no InterPro accession
#      The tier is recorded per gene, so you can report "n genes, of which X
#      domain-supported" instead of an undifferentiated count.
#
#   2. INFORMATIVE FILTER. Descriptions like "consensus disorder prediction"
#      or an empty field are not evidence of anything and must not let a gene
#      join a set.
#
#   3. RESTRICT TO EXPRESSED. Sets are built over the genes that actually
#      appear in the DE tables (~10,700 after DESeq2 prefiltering), not all
#      18,835. Without this, set sizes and every enrichment background are
#      inflated by genes that could never have been called DE.
#
# Outputs -> analysis/17_function_sets/
#   codakia_sets_long.csv   gene_id, set, tier, evidence_desc
#   codakia_set_sizes.csv   set, n_total, n_domain, n_family, n_keyword
#   codakia_sets.rds        named list of character vectors
#
#   module purge && module load R/4.5.2-gfbf-2025b
#   Rscript scripts/build_function_sets.R
# ============================================================================

W    <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
IN   <- file.path(W, "analysis/09_deseq2_main")
OUT  <- file.path(W, "analysis/17_function_sets")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

MIN_SET <- 5      # smaller than this is untestable
MAX_SET <- 400    # larger than this is flagged: too broad to interpret
RESTRICT_TO_EXPRESSED <- TRUE

DOMAIN_DB <- c("Pfam","SMART","ProSiteProfiles","ProSitePatterns","CDD",
               "SUPERFAMILY","Gene3D","NCBIfam","PIRSF","Hamap","SFLD")
FAMILY_DB <- c("PANTHER","FunFam","PRINTS")
UNINFORMATIVE <- "consensus disorder|mobidb|^Coils$|^-$|^$|uncharacteri|hypothetical|domain of unknown|DUF[0-9]+$"

# --- gene sets -------------------------------------------------------------
# Keep families SEPARATE rather than pooling into "immunity": ankyrin repeats
# occur in hundreds of unrelated proteins, and a Death domain may be apoptotic
# rather than immune. Each set is a candidate list to be checked, not a
# pathway claim.
SETS <- list(
  TLR_TIR           = "Toll/interleukin|TIR domain|Toll-like receptor",
  LRR               = "Leucine-rich repeat",
  NFkB_Rel_IkB      = "Rel homology|NF-kappa|I-kappa|Dorsal|Ankyrin repeat.*NF",
  TRAF              = "TNF receptor-associated factor",
  MyD88_IRAK        = "MyD88|Interleukin-1 receptor-associated kinase|\\bPelle\\b",
  C_type_lectin     = "C-type lectin|Lectin C-type",
  Galectin          = "Galectin|Galactoside-binding",
  Fibrinogen_FREP   = "Fibrinogen",
  C1q               = "C1q",
  PGRP_GNBP         = "Peptidoglycan recognition|Glucan-binding|Beta-1,3-glucan|Gram-negative binding",
  Scavenger_SRCR    = "Scavenger receptor cysteine-rich|SRCR",
  TEP_complement    = "Thioester|Alpha-2-macroglobulin|Complement",
  Lysozyme          = "Lysozyme",
  AMP               = "Defensin|Antimicrobial|Mytilin|Bactericidal|Permeability-increasing",
  Cathepsin_papain  = "Papain|Peptidase C1A|Cathepsin",
  ROS_defence       = "Haem peroxidase|Superoxide dismutase|Dual oxidase|Peroxiredoxin|NADPH oxidase|Catalase|Thioredoxin",
  Caspase_apoptosis = "Caspase|Inhibitor of apoptosis|BIR repeat|Apoptot",
  E3_ubiquitin      = "E3 ubiquitin|RING finger|RBR|Ubiquitin-protein ligase|U-box|HECT",
  E2_conjugating    = "Ubiquitin-conjugating",
  DUB_OTU           = "ovarian tumour|ovarian tumor|OTU domain|Ubiquitin carboxyl-terminal|Deubiquit|Josephin",
  Proteasome        = "Proteasome",
  Autophagy         = "Autophagy|ATG[0-9]",
  Phagocytosis      = "Phagocyt|Engulfment|Rac |WASP|Arp2/3",
  HSP_chaperone     = "Heat shock protein|Chaperonin|DnaJ|Hsp[0-9]",
  bZIP_AP1          = "Basic-leucine zipper|AP-1 |Jun |Fos ",
  Ets_TF            = "Ets domain|Ets-domain",
  Small_GTPase      = "Small GTPase|Rab subfamily|Rho subfamily|Ras-type",
  Sulfur_metabolism = "Sulfite|Sulfate|Thiosulfate|Rhodanese|Sulfur|Cysteine synthase|APS reductase",
  Hypoxia_HIF       = "Hypoxia|prolyl hydroxylase|HIF",
  Lysosome_vesicle  = "Lysosom|Vacuolar|V-type ATPase|Clathrin|SNARE",
  Aminoacyl_tRNA    = "tRNA ligase|tRNA synthetase|aminoacyl"
)

# --- load ------------------------------------------------------------------
g2i <- read.delim(file.path(W, "metadata/gene2interpro.tsv"), stringsAsFactors = FALSE)
cat(sprintf("domain table: %d rows, %d genes\n", nrow(g2i), length(unique(g2i$gene_id))))

universe <- NULL
if (RESTRICT_TO_EXPRESSED) {
  f <- file.path(IN, "host_normalized_counts.csv")
  if (!file.exists(f)) stop("expressed universe not found: ", f)
  universe <- rownames(read.csv(f, row.names = 1, nrows = -1))
  cat(sprintf("expressed universe (DESeq2-tested): %d genes\n", length(universe)))
  g2i <- g2i[g2i$gene_id %in% universe, ]
  cat(sprintf("  domain rows within universe: %d (%d genes)\n",
              nrow(g2i), length(unique(g2i$gene_id))))
}

# text to match against, and the tier that match would earn
g2i$txt <- paste(g2i$interpro_desc, g2i$description)
g2i$informative <- !grepl(UNINFORMATIVE, g2i$txt, ignore.case = TRUE) &
                   nchar(trimws(g2i$txt)) > 3
g2i$tier <- ifelse(g2i$db %in% DOMAIN_DB & g2i$interpro != "-" & !is.na(g2i$interpro),
                   "domain",
            ifelse(g2i$db %in% FAMILY_DB, "family", "keyword"))
cat(sprintf("  informative rows: %d (%.1f%%)\n",
            sum(g2i$informative), 100*mean(g2i$informative)))

# --- build -----------------------------------------------------------------
rank_tier <- c(domain = 1, family = 2, keyword = 3)
long <- do.call(rbind, lapply(names(SETS), function(nm) {
  hit <- g2i$informative & grepl(SETS[[nm]], g2i$txt, ignore.case = TRUE)
  if (!any(hit)) return(NULL)
  d <- g2i[hit, c("gene_id","tier","interpro_desc","db")]
  # keep the strongest evidence per gene
  d <- d[order(rank_tier[d$tier]), ]
  d <- d[!duplicated(d$gene_id), ]
  data.frame(set = nm, gene_id = d$gene_id, tier = d$tier,
             evidence_db = d$db, evidence_desc = d$interpro_desc,
             stringsAsFactors = FALSE)
}))

sizes <- as.data.frame(do.call(rbind, lapply(split(long, long$set), function(d)
  c(n_total = nrow(d), n_domain = sum(d$tier=="domain"),
    n_family = sum(d$tier=="family"), n_keyword = sum(d$tier=="keyword")))))
sizes$set <- rownames(sizes)
sizes$pct_domain <- round(100*sizes$n_domain/sizes$n_total, 1)
sizes$status <- ifelse(sizes$n_total < MIN_SET, "DROP (too small)",
                ifelse(sizes$n_total > MAX_SET, "FLAG (too broad)", "ok"))
sizes <- sizes[order(-sizes$n_total), c("set","n_total","n_domain","n_family",
                                        "n_keyword","pct_domain","status")]

write.csv(long,  file.path(OUT, "codakia_sets_long.csv"), row.names = FALSE)
write.csv(sizes, file.path(OUT, "codakia_set_sizes.csv"), row.names = FALSE)

keep <- sizes$set[sizes$n_total >= MIN_SET]
setlist <- split(long$gene_id, long$set)[keep]
saveRDS(setlist, file.path(OUT, "codakia_sets.rds"))

cat("\n== set sizes (evidence-tiered) ==\n")
print(sizes, row.names = FALSE)
cat(sprintf("\nkept %d sets (>= %d genes) -> %s\n", length(setlist), MIN_SET, OUT))
cat("\nRead pct_domain before trusting a set: a set resting mostly on 'family'\n")
cat("(PANTHER) evidence is an orthology guess, not a domain call.\n")
