# Make variant annotations (indels)
# Objective: Annotate indel singletons by gene feature and by frameshift status,
#            then compute mutational loads
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 11/02/2026

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("/home/ramstein/sieve/WP0/DATA")

# Input
annot_file <- "indels.annot.filtered.rds"
X.M2_file  <- "genotypes/indels.M2_genotypes.rds"

transcript_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.protein_primaryTranscriptOnly.fa.gz"
gff_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.gene.gff3.gz"

KEY <- c("chromosome", "position", "REF", "ALT")

FEATURES <- c("CDS"="CDS",
              "five_prime_UTR"="UTR_5",
              "three_prime_UTR"="UTR_3")

PRIORITY <- c("CDS", "UTR_5", "UTR_3")

NEW_COLS <- c("transcript", "gene", "nearest_transcript", "distance_to_nearest",
              "feature", "CDS_bases_removed", "ins_in_CDS",
              "n_REF_changed", "n_ALT_changed") # added columns (for sanity checks)

# Parameters
n_perm <- 100

min_variants <- 20 # Minimum number of variants in any category

# Output
vep_file <- "indels.vep.rds"

output_dir <- "burden_tests/"
dir.create(output_dir, showWarnings=FALSE)
load_file <- paste0(output_dir, "indels.B.rds")

#-------------------------------------------------
# Functions
#-------------------------------------------------
library(tidyverse)
library(MASS)
library(Matrix)

library(data.table)
library(foreach)

library(stringr)

library(GenomicRanges)
library(rtracklayer)

#-------------------------------------------------
# Information about singletons
#-------------------------------------------------
# Genotypic data
X <- readRDS(X.M2_file)

# Indel annotation
SNP_annot <- readRDS(annot_file)

stopifnot(identical(SNP_annot$snp.id, colnames(X)),
          !anyDuplicated(SNP_annot[, KEY]),
          is.numeric(SNP_annot$position),
          !any(NEW_COLS %in% names(SNP_annot)))

indel_length <- nchar(SNP_annot$ALT) - nchar(SNP_annot$REF)

if ("indel_length" %in% names(SNP_annot)) {
  stopifnot(identical(as.numeric(SNP_annot$indel_length), as.numeric(indel_length)))
} else {
  SNP_annot$indel_length <- indel_length
}
stopifnot(all(SNP_annot$indel_length != 0))

#-------------------------------------------------
# Gene annotations
#-------------------------------------------------
# Primary transcripts
primary_transcripts <- readLines(transcript_file, warn=FALSE) %>%
  grep("^>", ., value=TRUE) %>%
  str_match("(?:^|\\s)transcript=(\\S+)") %>%
  .[, 2]

stopifnot(length(primary_transcripts) > 0,
          !anyNA(primary_transcripts),
          !anyDuplicated(primary_transcripts))

# Transcript regions
gff <- rtracklayer::import(gff_file)

cat("GFF feature types:\n")
print(table(as.character(gff$type)))

mRNA <- gff[gff$type == "mRNA" & gff$Name %in% primary_transcripts]

stopifnot(length(mRNA) > 0, all(lengths(mRNA$Parent) == 1))

mRNA$transcript <- as.character(mRNA$Name)
mRNA$gene <- sub("[.]v1[.]2$", "", as.character(unlist(mRNA$Parent)))

cat("primary transcripts in FASTA:", length(primary_transcripts),
    " matched in GFF:", length(mRNA), "\n")

# Coding and untranslated regions
tx_name <- setNames(mRNA$transcript, as.character(mRNA$ID))
stopifnot(!anyDuplicated(names(tx_name)), !anyDuplicated(tx_name))

children <- gff[as.character(gff$type) %in% names(FEATURES)]
stopifnot(all(lengths(children$Parent) == 1))

children$transcript <- unname(tx_name[as.character(unlist(children$Parent))])
children <- children[!is.na(children$transcript)]
children$feature <- unname(FEATURES[as.character(children$type)])

cat("GFF feature types for primary transcripts:\n")
print(table(children$feature))

CDS <- children[children$feature == "CDS"]
stopifnot(length(CDS) > 0, any(children$feature == "UTR_5"))

# Checking mRNA ranges
first_base <- tapply(start(children), children$transcript, min)
last_base  <- tapply(end(children),   children$transcript, max)

mRNA_start <- setNames(start(mRNA), mRNA$transcript)
mRNA_end   <- setNames(end(mRNA),   mRNA$transcript)

tx <- names(mRNA_start)

cat("transcripts whose CDS and UTRs span the whole mRNA:",
    sum(first_base[tx] == mRNA_start[tx] & last_base[tx] == mRNA_end[tx]),
    "of", length(tx), "\n")

stopifnot(all(tx %in% names(first_base)),
          all(first_base[tx] == mRNA_start[tx]),
          all(last_base[tx] == mRNA_end[tx]))

#-------------------------------------------------
# Variant ranges
#-------------------------------------------------
REF_n <- nchar(SNP_annot$REF)
ALT_n <- nchar(SNP_annot$ALT)

# Checking same leading base in REF and ALT (padding base from normalization)
pad <- substr(SNP_annot$REF, 1, 1) == substr(SNP_annot$ALT, 1, 1)
cat("records with a padding base:", sum(pad), "of", nrow(SNP_annot), "\n")

n_REF_changes <- REF_n - as.integer(pad) # REF bases removed
n_ALT_changes <- ALT_n - as.integer(pad) # ALT bases put in their place

is_ins <- n_REF_changes == 0L

# Indel ranges: anchor position, region spanned by REF
anchor_positions <- GRanges(SNP_annot$chromosome,
                            IRanges(start=SNP_annot$position, width=1L))

REF_ranges <- GRanges(SNP_annot$chromosome,
                        IRanges(start=SNP_annot$position,
                                end=SNP_annot$position + REF_n - 1L))

variant_key <- SNP_annot[, KEY]

cat("sequences in the GFF:", paste(seqlevelsInUse(mRNA), collapse=" "), "\n")
stopifnot(length(intersect(unique(SNP_annot$chromosome),
                           seqlevelsInUse(mRNA))) > 0)

#-------------------------------------------------
# Transcript membership and distance to the nearest gene
#-------------------------------------------------
mRNA_hits <- findOverlaps(anchor_positions, mRNA)

mRNA_annot <- cbind(
  variant_key[queryHits(mRNA_hits), , drop=FALSE],
  transcript=mRNA$transcript[subjectHits(mRNA_hits)],
  gene=mRNA$gene[subjectHits(mRNA_hits)]
)

# Distance to nearest gene
dist_hits <- distanceToNearest(anchor_positions, mRNA)

dist_annot <- cbind(
  variant_key[queryHits(dist_hits), , drop=FALSE],
  nearest_transcript=mRNA$transcript[subjectHits(dist_hits)],
  distance_to_nearest=mcols(dist_hits)$distance
)

#-------------------------------------------------
# Feature at the anchor position
#-------------------------------------------------
feature_hits <- findOverlaps(anchor_positions, children)

feature_annot <- cbind(
  variant_key[queryHits(feature_hits), , drop=FALSE],
  transcript=children$transcript[subjectHits(feature_hits)],
  feature=children$feature[subjectHits(feature_hits)]
) %>%
  dplyr::mutate(.rank=match(feature, PRIORITY)) %>%
  dplyr::arrange(chromosome, position, REF, ALT, transcript, .rank) %>%
  dplyr::distinct(chromosome, position, REF, ALT, transcript, .keep_all=TRUE) %>%
  dplyr::select(-.rank)

cat("variant-by-transcript rows inside a primary transcript:", nrow(mRNA_annot),
    " with a CDS or UTR label:", nrow(feature_annot), "\n")
stopifnot(nrow(mRNA_annot) > 0, nrow(feature_annot) > 0)

#-------------------------------------------------
# Coding length change
#-------------------------------------------------
# Coding bases removed, per transcript
CDS_hits <- findOverlaps(REF_ranges, CDS)
CDS_positions <- queryHits(CDS_hits)
CDS_ranges <- subjectHits(CDS_hits)

anchor_in_CDS <- SNP_annot$position[CDS_positions] >= start(CDS)[CDS_ranges] &
                 SNP_annot$position[CDS_positions] <= end(CDS)[CDS_ranges]

overlap <- pmin(end(REF_ranges)[CDS_positions], end(CDS)[CDS_ranges]) -
           pmax(start(REF_ranges)[CDS_positions], start(CDS)[CDS_ranges]) + 1L

annot_CDS <- cbind(
  variant_key[CDS_positions, , drop=FALSE],
  transcript=CDS$transcript[CDS_ranges],
  CDS_n=overlap - as.integer(pad[CDS_positions] & anchor_in_CDS)
) %>%
  dplyr::group_by(dplyr::across(dplyr::all_of(c(KEY, "transcript")))) %>%
  dplyr::summarise(CDS_bases_removed=sum(CDS_n), .groups="drop") %>%
  as.data.frame()

# Insertions in CDS
annot_ins <- NULL

if (any(is_ins)) {

  ins_ranges <- GRanges(SNP_annot$chromosome[is_ins],
                    IRanges(start=SNP_annot$position[is_ins], width=2L))

  ins_hits <- findOverlaps(ins_ranges, CDS, type="within")

  if (length(ins_hits) > 0) {
    annot_ins <- cbind(
      variant_key[which(is_ins)[queryHits(ins_hits)], , drop=FALSE],
      transcript=CDS$transcript[subjectHits(ins_hits)]
    ) %>%
      dplyr::distinct() %>%
      dplyr::mutate(ins_in_CDS=TRUE)
  }

}

#-------------------------------------------------
# Merging annotations
#-------------------------------------------------
drop_cols <- intersect(c("generation", "AD", "DP", "GQ", "GT", "case"),
                       names(SNP_annot))

annot <- SNP_annot %>%
  dplyr::select(-dplyr::all_of(drop_cols)) %>%
  dplyr::mutate(n_REF_changed=.GlobalEnv$n_REF_changes,
                n_ALT_changed=.GlobalEnv$n_ALT_changes) %>%
  dplyr::left_join(mRNA_annot, by=KEY) %>%
  dplyr::left_join(dist_annot, by=KEY)

vep <- annot %>%
  dplyr::left_join(feature_annot, by=c(KEY, "transcript")) %>%
  dplyr::left_join(annot_CDS, by=c(KEY, "transcript"))

if (!is.null(annot_ins)) {
  vep <- dplyr::left_join(vep, annot_ins, by=c(KEY, "transcript"))
} else {
  vep$ins_in_CDS <- NA
}

# Net change in coding length for this transcript
vep <- vep %>%
  dplyr::mutate(
    CDS_bases_removed=dplyr::coalesce(CDS_bases_removed, 0L),
    ins_in_CDS=!is.na(ins_in_CDS),
    coding_change=dplyr::case_when(
      n_REF_changed == 0L & ins_in_CDS ~ as.integer(n_ALT_changed),
      n_REF_changed >  0L & CDS_bases_removed > 0L
                                      ~ as.integer(n_ALT_changed - CDS_bases_removed),
      TRUE                            ~ 0L
    ),
    frameshift=coding_change != 0L & (coding_change %% 3L) != 0L
  )

vep$feature[is.na(vep$transcript)] <- "intergenic"
vep$feature[(!is.na(vep$transcript)) & is.na(vep$feature)] <- "intron"

saveRDS(vep, vep_file)

# Subsets of VEP data
vep_list <- list(
  "CDS"=dplyr::filter(vep, feature == "CDS", coding_change != 0L),
  "UTR"=dplyr::filter(vep, feature %in% c("UTR_5", "UTR_3")),
  "intron"=dplyr::filter(vep, feature == "intron"),
  "intergenic"=dplyr::filter(vep, feature == "intergenic")
)

stopifnot(nrow(vep_list[["CDS"]]) > 0)

# Checking annotations
cat("\nvariant-by-transcript rows:", nrow(vep),
    "  distinct indels:", dplyr::n_distinct(vep$snp.id), "\n\n")

print(table(feature=vep$feature, frameshift=vep$frameshift))

coding <- vep$coding_change != 0L

cat("\ncoding indels:", sum(coding), " of which frameshifting:",
    sum(vep$frameshift), "\n")

cat("\ncoding length change modulo 3:\n")
print(table(mod3=vep$coding_change[coding] %% 3L,
            frameshift=vep$frameshift[coding]))

cat("\ncoding length change, small changes:\n")
print(table(vep$coding_change[coding & abs(vep$coding_change) <= 6L]))

#-------------------------------------------------
# Mutational loads
#-------------------------------------------------
load_of <- function(cols) {
  Xs <- X[, cols, drop=FALSE]
  data.frame(id=rownames(X),
             homs=rowSums(Xs == 2),
             hets=rowSums(Xs == 1))
}

B <- list()

# Total load
B[["total"]] <- data.frame(
  id=rownames(X),
  homs=rowSums(X == 2),
  hets=rowSums(X == 1)
)

for (variant_class in names(vep_list)) {

  print(variant_class)

  # Variant information
  per_variant <- vep_list[[variant_class]] %>%
    dplyr::group_by(snp.id) %>%
    dplyr::summarise(frameshift=any(frameshift), .groups="drop") %>%
    dplyr::filter(snp.id %in% colnames(X))

  ids <- per_variant$snp.id
  flag <- per_variant$frameshift

  cat("  indels:", length(ids),
      " frameshift:", sum(flag),
      " in frame:", sum(!flag), "\n")

  if (length(ids) == 0) next

  B[[variant_class]] <- list()

  # Whole variant class, no split
  B[[variant_class]][["any"]] <- list("0"=load_of(ids))

  if (min(sum(flag), sum(!flag)) < min_variants) {
    cat("  (no split: fewer than", min_variants, "indels on one side)\n")
    next
  }

  B[[variant_class]][["frameshift"]] <- list()
  B[[variant_class]][["inframe"]] <- list()

  for (k in 0:n_perm) {

    if (k %% 50 == 0) cat("  permutation", k, "\n")

    f <- flag

    if (k > 0) {
      set.seed(k)
      f <- sample(f)
    }

    B[[variant_class]][["frameshift"]][[as.character(k)]] <- load_of(ids[f])

    B[[variant_class]][["inframe"]][[as.character(k)]] <- load_of(ids[!f])

  }

  saveRDS(B, load_file)

}

saveRDS(B, load_file)

cat("\nwrote", vep_file, "and", load_file, "\n")
