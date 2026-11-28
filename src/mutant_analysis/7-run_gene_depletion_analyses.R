# Pathway depletion tests
# Objective: Detect underrepresented pathways in M2 mutant data
# Created by: Camous Moslemi and Guillaume Ramstein

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
if (Sys.info()["user"] == "au686885") {
  setwd("C:/Users/au686885/OneDrive - Aarhus Universitet/Projects/SIEVE/Analyses/WP0/DATA/")
} else {
  setwd("/home/ramstein/sieve/WP0/DATA/")
}

# Genotypic data
GDS_file <- "genotypes/snps.combined.gds"
singleton_file <- "genotypes/snps.combined.info.M2_singletons.rds"

# Variant annotations
snpInfo_file <- "annot.filtered.rds"
annot_file <- "vep.rds"

# Depletion data
load_file <- "depletion_tests/indels.arm_loads.rds"
depletion_file <- "depletion_tests/D.rds"

# Quality control of samples
QC_file <- "QC.rds"

# GO annotations
GO_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.annotation_info.txt"
slim_file <- "gene_annotations/goslim_plant.obo"

excluded_go_ids <- c("GO:0003674", "GO:0008150", "GO:0009987", "GO:0005575")

# Transcript information
gff_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.gene.gff3.gz"

transcript_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.protein_primaryTranscriptOnly.fa.gz"
liftover_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.reference_locus.txt"
pathway_file <- "gene_annotations/brachypodiumcyc_pathways.20230103"

# Test parameters
min_genes <- 10
min_variants <- 20

ONTOLOGIES <- c("PMN", "BP", "MF", "CC")

# Variant annotations
sift_files <- c("Bd1"="SIFT_DB/Bd1.gz",
                "Bd2"="SIFT_DB/Bd2.gz",
                "Bd3"="SIFT_DB/Bd3.gz",
                "Bd4"="SIFT_DB/Bd4.gz",
                "Bd5"="SIFT_DB/Bd5.gz")

# Output
output_dir <- "pathway_analyses/"
dir.create(output_dir, showWarnings=FALSE)

missense_annot_file <- paste0(output_dir, "missense_annotations.rds")
count_file <- paste0(output_dir, "gene_mutation_counts.rds")

cyc_file <- paste0(output_dir, "cyc.tsv")

slim_info_file <- "gene_annotations/slim_info.tsv"
slim_annotation_file <- "gene_annotations/GO_slim_annotations.tsv"

D_file <- "gene_annotations/variant_depletion_information.tsv"

PDA_file <- paste0(output_dir, "PDA_results.csv")
PPA_file <- paste0(output_dir, "PPA_results.csv")
PPA_ESM_file <- paste0(output_dir, "PPA_ESM_results.csv")

#--------------------------------------------------------
# Functions
#--------------------------------------------------------
library(tidyverse)
library(foreach)
library(data.table)

library(GOSemSim)
library(GO.db)
library(AnnotationDbi)

library(rtracklayer)

# Parsing OBO for IDs
get_slim_ids <- function(file) {

  lines <- readLines(file)

  ids <- grep("^id: GO:", lines, value = TRUE)

  gsub("id: ", "", ids)

}

fit_nb <- function(form, data, init=NULL) {

  out <- try(suppressWarnings(
    if (is.null(init)) {
      MASS::glm.nb(form, data=data)
    } else {
      MASS::glm.nb(form, data=data, init.theta=init)
    }
  ), silent=TRUE)

  if (inherits(out, "try-error")) return(NULL)
  if (!is.null(out$converged) && !isTRUE(out$converged)) return(NULL)
  if (!is.null(out$th.warn)) return(NULL)

  return(out)

}

HOM_REF <- c("0/0", "0|0")
HET     <- c("0/1", "0|1", "1/0", "1|0")
HOM_ALT <- c("1/1", "1|1")

#--------------------------------------------------------
# Input
#--------------------------------------------------------
# QC data
QC <- readRDS(QC_file)

selected_samples <- QC$line[QC$selected]

# Basic SNP information
snp_info <- readRDS(snpInfo_file) %>%
  dplyr::filter(id %in% .GlobalEnv$selected_samples)

# Primary transcripts
primary_transcripts <- readLines(transcript_file, warn=FALSE) %>%
  grep("^>", ., value=TRUE) %>%
  str_match("(?:^|\\s)transcript=(\\S+)") %>%
  .[, 2]

stopifnot(length(primary_transcripts) > 0,
          !anyNA(primary_transcripts),
          !anyDuplicated(primary_transcripts))

tx_info <- rtracklayer::import(gff_file) %>%
  as.data.frame() %>%
  dplyr::filter(type == "mRNA") %>%
  dplyr::rename(gene=Parent) %>%
  dplyr::mutate(gene=sub("[.]v1[.]2$", "", gene))

# SIFT_DB
sift_DB <- foreach(fn=names(sift_files), .combine=rbind) %do% {

  sift_file <- sift_files[fn]

  fread(sift_file) %>%
    dplyr::mutate(chromosome=.env$fn) %>%
    dplyr::rename(position=`#Position`,
                  REF=Ref_allele,
                  ALT=New_allele,
                  transcript=Transcript_id,
                  gene=Gene_id) %>%
    dplyr::filter(!is.na(Ref_amino_acid),
                  Ref_amino_acid != "*" & New_amino_acid != "*", # No STOP mutations
                  ! (Position_of_amino_acid_substitution == 1 & (Ref_amino_acid != New_amino_acid)), # No START mutations
                  (REF == "G" & ALT == "A") | (REF == "C" & ALT == "T") # Only GC transitions
                  ) %>%
    dplyr::mutate(transcript=sub("[.]v1[.]2$", "", transcript),
                  gene=sub("[.]v1[.]2$", "", gene),
                  SYNONYMOUS=(Ref_amino_acid == New_amino_acid)) %>%
    dplyr::filter(transcript %in% .GlobalEnv$primary_transcripts)

}

gc()

selected_transcripts <- intersect(primary_transcripts, unique(sift_DB$transcript))

# Variant annotations
annot_full <- readRDS(annot_file) %>%
  dplyr::mutate(treatment=substr(id, 1, 1)) %>%
  dplyr::filter(id %in% .GlobalEnv$selected_samples,
                snp_name %in% .GlobalEnv$snp_info$snp_name,
                !is.na(transcript),
                treatment == "M") %>%
  merge(snp_info, all.x=TRUE) %>%
  data.table()

annot <- dplyr::filter(sift_DB, !SYNONYMOUS) %>%
  merge(annot_full,
        by=c("chromosome", "position", "REF", "ALT", "transcript"))

annot.S <- dplyr::filter(sift_DB, SYNONYMOUS) %>%
  merge(annot_full,
        by=c("chromosome", "position", "REF", "ALT", "transcript"))

stopifnot(nrow(annot) > 0,
          !any(annot$SYNONYMOUS),
          all(annot$GT %in% c(HET, HOM_ALT)),
          "gene" %in% names(annot))

stopifnot(nrow(annot.S) > 0,
          all(annot.S$SYNONYMOUS),
          all(annot.S$GT %in% c(HET, HOM_ALT)),
          "gene" %in% names(annot.S))

# Count of mutations at M2
get_count <- function(x, ID) {
  out <- as.integer(table(x)[ID])
  out[is.na(out)] <- 0
  return(out)
}

count_DF <- data.frame(
  gene=tx_info[match(selected_transcripts, tx_info$Name), "gene"],
  transcript=selected_transcripts,
  max_NS=get_count(sift_DB$transcript[! sift_DB$SYNONYMOUS], selected_transcripts),
  hom_NS=get_count(annot$transcript[annot$GT %in% .GlobalEnv$HOM_ALT], selected_transcripts),
  het_NS=get_count(annot$transcript[annot$GT %in% .GlobalEnv$HET], selected_transcripts),
  max_S=get_count(sift_DB$transcript[sift_DB$SYNONYMOUS], selected_transcripts),
  hom_S=get_count(annot.S$transcript[annot.S$GT %in% .GlobalEnv$HOM_ALT], selected_transcripts),
  het_S=get_count(annot.S$transcript[annot.S$GT %in% .GlobalEnv$HET], selected_transcripts)) %>%
  dplyr::filter(max_NS >0,
                max_S > 0) %>%
  dplyr::mutate(hom.density_NS=hom_NS/max_NS,
                het.density_NS=het_NS/max_NS,
                hom.density_S=hom_S/max_S,
                het.density_S=het_S/max_S)

stopifnot(!anyNA(count_DF$gene), !anyDuplicated(count_DF$gene))

# Depletion from M2 to M5
load_DF <- readRDS(load_file) %>%
  dplyr::rename(load_indels=load)

D_raw <- readRDS(depletion_file)

missing_lines <- setdiff(unique(D_raw$id), unique(load_DF$id))
cat("lines in D with no indel load at all:", length(missing_lines),
    "of", length(unique(D_raw$id)), "\n")
stopifnot(length(missing_lines) == 0)

D <- D_raw %>%
  merge(load_DF,
        by=c("id", "arm"),
        all.x=TRUE) %>%
  dplyr::mutate(load_indels=replace_na(load_indels, 0)) %>%
  merge(annot) %>%
  dplyr::filter(!is.na(ALT_fixed))

cat("D rows:", nrow(D_raw), " joined to missense annotations:", nrow(D),
    " on:", paste(intersect(names(D_raw), names(annot)), collapse=", "), "\n")
stopifnot(nrow(D) > 0, "gene" %in% names(D))
stopifnot(sd(D$load_indels) > 0)

D$esm_c <- D$esm - mean(D$esm, na.rm=TRUE)

# Pathway information
gene_map <- read.table(liftover_file,
                       sep="\t",
                       quote="",
                       comment.char="",
                       header=FALSE,
                       stringsAsFactors=FALSE) %>%
  dplyr::rename(transcript=V1,
                Gene.name=V2)
stopifnot(ncol(gene_map) >= 2)

gene_map$gene <- tx_info[match(gene_map$transcript, tx_info$Name), "gene"]
gene_map <- dplyr::distinct(gene_map[, c("Gene.name", "gene")])
stopifnot(!anyNA(gene_map$gene))

cyc_raw <- read.table(pathway_file,
                      header=TRUE,
                      sep="\t",
                      quote="",
                      fill=TRUE,
                      stringsAsFactors=FALSE)

cyc <- merge(cyc_raw, gene_map, by="Gene.name")

cat("pathway rows:", nrow(cyc_raw), " mapped to Bd21-3 genes:", nrow(cyc), "\n")
stopifnot(nrow(cyc) > 0)

# GO classes
GO_DF <- fread(GO_file) %>% as.data.frame()
stopifnot(all(c("locusName", "transcriptName", "GO") %in% names(GO_DF)))

cat("annotation rows:", nrow(GO_DF),
    " on primary transcripts:", sum(GO_DF$transcriptName %in% selected_transcripts), "\n")

GO_DF <- dplyr::filter(GO_DF, transcriptName %in% .GlobalEnv$selected_transcripts)
stopifnot(nrow(GO_DF) > 0)

# GO slim IDs
slim_ids <- setdiff(get_slim_ids(slim_file), excluded_go_ids)
valid <- intersect(slim_ids, AnnotationDbi::keys(GO.db, keytype="GOID"))
cat("slim terms:", length(slim_ids), " present in GO.db:", length(valid), "\n")
slim_ids <- valid

slim_info <- AnnotationDbi::select(GO.db,
                                   keys=slim_ids,
                                   columns = c("ONTOLOGY", "TERM"),
                                   keytype="GOID")

# Mapping GO classes to GO slim IDs
ancestors_list <- list(
  "BP"=as.list(GOBPANCESTOR),
  "MF"=as.list(GOMFANCESTOR),
  "CC"=as.list(GOCCANCESTOR)
)

GO_slim <- foreach(go_type=names(ancestors_list), .combine=rbind) %do% {

  print(go_type)

  # List of ancestors for given GO type
  ancestors <- ancestors_list[[go_type]]

  # Get slim matches for given GO type
  apply(GO_DF, 1, function(go_entry) {

    go_ids <- strsplit(go_entry["GO"], " ")[[1]]

    # Only in selected ontology
    go_ids <- intersect(go_ids, names(ancestors))

    if (length(go_ids) == 0) return(NULL)

    hits <- c(sapply(ancestors[go_ids], intersect, slim_ids),
              intersect(go_ids, slim_ids)) %>%
      unlist() %>%
      unique()

    if (length(hits) == 0) return(NULL)

    data.frame(gene=go_entry["locusName"],
               transcript=go_entry["transcriptName"],
               ontology=go_type,
               GO=hits,
               row.names=NULL)

  })

}

GO_slim <- GO_slim[! sapply(GO_slim, is.null)] %>%
  list_rbind()

stopifnot(nrow(GO_slim) > 0)

GO_slim$term <- slim_info$TERM[match(GO_slim$GO, slim_info$GOID)]

stopifnot(!anyNA(GO_slim$term))

# Output
saveRDS(annot, missense_annot_file)
saveRDS(count_DF, count_file)

fwrite(cyc, cyc_file, sep="\t")

fwrite(slim_info, slim_info_file, sep="\t")
fwrite(GO_slim, slim_annotation_file, sep="\t")

fwrite(D, D_file, sep="\t")

#--------------------------------------------------------
# Gene depletion analyses
#--------------------------------------------------------
# Gene classes
cyc_input <- cbind(ontology="PMN", cyc[, c("gene", "Pathway.name")]) %>%
  dplyr::rename(gene_class=Pathway.name)

GO_input <- dplyr::mutate(GO_slim, gene_class=paste0(term, " (", GO, ")")) %>%
  dplyr::filter(! GO %in% .GlobalEnv$excluded_go_ids) %>%
  dplyr::select(ontology, gene, gene_class)

gene_info <- rbind(cyc_input, GO_input) %>%
  dplyr::distinct() %>%
  dplyr::filter(gene %in% .GlobalEnv$count_DF$gene)

print(table(gene_info$ontology))
stopifnot(setequal(unique(gene_info$ontology), ONTOLOGIES))

# Counts and mutable sites, by genotype
gene_totals <- data.frame(
  gene=count_DF$gene,
  hom_NS=count_DF$hom_NS,
  het_NS=count_DF$het_NS,
  hom_S=count_DF$hom_S,
  het_S=count_DF$het_S,
  max_NS=count_DF$max_NS,
  max_S=count_DF$max_S
)

n_genes_total <- nrow(gene_totals)

count_long <- data.frame(
  gene=rep(gene_totals$gene, 4L),
  state=rep(c("hom", "het", "hom", "het"), each=n_genes_total),
  NS=rep(c(1L, 1L, 0L, 0L), each=n_genes_total),
  count=c(gene_totals$hom_NS, gene_totals$het_NS,
          gene_totals$hom_S,  gene_totals$het_S),
  sites=c(gene_totals$max_NS, gene_totals$max_NS,
          gene_totals$max_S,  gene_totals$max_S)
)

stopifnot(!any(count_long$sites == 0 & count_long$count > 0))

count_long <- count_long[count_long$sites > 0, ]
count_long$state <- factor(count_long$state, levels=c("het", "hom"))

cat("gene-level rows per model fit:", nrow(count_long), "\n")

# Reference dispersion
nb_ref <- try(MASS::glm.nb(count ~ offset(log(sites)) + state*NS,
                           data=count_long), silent=TRUE)

if (inherits(nb_ref, "try-error")) {
  warning("the reference glm.nb did not converge")
  theta_ref <- NULL
} else {
  theta_ref <- nb_ref$theta
  cat("reference dispersion theta:", signif(theta_ref, 4), "\n")
}

# Selecting classes
class_count <- dplyr::filter(gene_info, gene %in% unique(.GlobalEnv$annot$gene)) %>%
  pull(gene_class) %>%
  table()

class_totals <- dplyr::left_join(gene_info,
                                 gene_totals,
                                 by="gene") %>%
  dplyr::group_by(gene_class) %>%
  dplyr::summarise(hom_NS=sum(hom_NS),
                   het_NS=sum(het_NS),
                   hom_S=sum(hom_S),
                   het_S=sum(het_S),
                   .groups="drop") %>%
  as.data.frame()

is_selected <- class_totals$hom_NS >= min_variants &
  class_totals$het_NS >= min_variants &
  class_totals$hom_S  >= min_variants &
  class_totals$het_S  >= min_variants

included.PDA <- intersect(names(class_count)[class_count > min_genes],
                          class_totals$gene_class[is_selected])

cat("gene classes:", nrow(class_totals),
    " passing min_genes:", sum(class_count > min_genes), "\n")
cat("  passing min_variants on hom_NS:", sum(class_totals$hom_NS >= min_variants),
    " het_NS:", sum(class_totals$het_NS >= min_variants),
    " hom_S:", sum(class_totals$hom_S >= min_variants),
    " het_S:", sum(class_totals$het_S >= min_variants),
    " all four:", sum(is_selected), "\n")
cat("  tested:", length(included.PDA), "\n")

# Analyses
cat("\nfitting", length(included.PDA),
    "gene classes with free-theta negative binomial models\n")

PDA <- foreach(ontology=unique(gene_info$ontology), .combine=rbind) %do% {

  gene_classes <- gene_info$gene_class[gene_info$ontology == ontology] %>%
    unique() %>%
    intersect(included.PDA)

  if (length(gene_classes) == 0) return(NULL)

  cat("\n", ontology, ":", length(gene_classes), "classes\n")

  out <- foreach(gene_class=gene_classes, .combine=rbind) %do% {

    # Data on gene class
    info_class <- gene_info[gene_info$ontology == ontology &
                              gene_info$gene_class == gene_class, ]

    DF <- count_long %>%
      dplyr::mutate(in_class=as.integer(gene %in% .env$info_class$gene),
                    NS_in_hom=NS * in_class * (state == "hom"),
                    NS_in_het=NS * in_class * (state == "het"))

    # Observed ratios
    cells <- DF %>%
      dplyr::group_by(state, NS, in_class) %>%
      dplyr::summarise(count=sum(count), sites=sum(sites), .groups="drop") %>%
      dplyr::mutate(NS_in_hom=NS * in_class * (state == "hom"),
                    NS_in_het=NS * in_class * (state == "het")) %>%
      as.data.frame()

    stopifnot(nrow(cells) == 8)

    rate <- cells$count / cells$sites

    cell_rate <- function(st, ns, ic) {
      rate[cells$state == st & cells$NS == ns & cells$in_class == ic]
    }

    cell_count <- function(st, ns) {
      cells$count[cells$state == st & cells$NS == ns & cells$in_class == 1]
    }

    # Model fits
    fit <- fit_nb(count ~ offset(log(sites)) + state*NS + state*in_class +
                    NS_in_hom + NS_in_het,
                  DF,
                  theta_ref)

    fit_null <- fit_nb(count ~ offset(log(sites)) + state*NS + state*in_class,
                       DF, 
                       theta_ref)

    converged <- !is.null(fit) && !is.null(fit_null)

    if (converged) {

      res <- coef(summary(fit))

      p_LRT <- pchisq(fit$twologlik - fit_null$twologlik, df=2, lower.tail=FALSE)

      coef_hom <- res["NS_in_hom", "Estimate"]
      se_hom   <- res["NS_in_hom", "Std. Error"]
      coef_het <- res["NS_in_het", "Estimate"]
      se_het   <- res["NS_in_het", "Std. Error"]
      theta    <- fit$theta

    } else {

      cat("    (did not converge)\n")

      p_LRT <- NA
      coef_hom <- NA
      se_hom <- NA
      coef_het <- NA 
      se_het <- NA
      theta <- NA

    }

    # Output
    res <- data.frame(
      ontology=ontology,
      gene_class=gene_class,
      n_genes=dplyr::n_distinct(info_class$gene),
      hom_NS=cell_count("hom", 1),
      het_NS=cell_count("het", 1),
      hom_S=cell_count("hom", 0),
      het_S=cell_count("het", 0),
      dNdS_hom_in=cell_rate("hom", 1, 1) / cell_rate("hom", 0, 1),
      dNdS_hom_out=cell_rate("hom", 1, 0) / cell_rate("hom", 0, 0),
      dNdS_het_in=cell_rate("het", 1, 1) / cell_rate("het", 0, 1),
      dNdS_het_out=cell_rate("het", 1, 0) / cell_rate("het", 0, 0),
      coef_hom=coef_hom,
      se_hom=se_hom,
      coef_het=coef_het,
      se_het=se_het,
      theta=theta,
      converged=converged,
      p_LRT=p_LRT
    )

    return(res)

  }

  out$FDR <- p.adjust(out$p_LRT, "fdr", n=sum(!is.na(out$p_LRT)))

  return(out)

}

cat("FDR < 0.05:", sum(PDA$FDR < 0.05, na.rm=TRUE),
    " of which depleted in homozygotes:",
    sum(PDA$FDR < 0.05 & PDA$coef_hom < 0, na.rm=TRUE), "\n")

write.csv(PDA, PDA_file, row.names=FALSE)

#--------------------------------------------------------
# Gene Purging Analyses
#--------------------------------------------------------
# Classes testable for purging
class_purging <- merge(gene_info, D[, c("gene", "ALT_fixed")], by="gene") %>%
  dplyr::group_by(ontology, gene_class) %>%
  dplyr::summarise(n_variants=dplyr::n(),
                   n_fixed=sum(ALT_fixed),
                   n_lost=sum(! ALT_fixed),
                   .groups="drop") %>%
  as.data.frame()

included.PPA <- class_purging$gene_class[
  class_purging$n_variants >= min_variants &
    class_purging$n_fixed > 0 &
    class_purging$n_lost > 0
]

cat("classes with variants in D:", nrow(class_purging),
    " testable:", length(included.PPA), "\n")

# Analyses
PPA <- foreach(ontology=unique(gene_info$ontology), .combine=rbind) %do% {

  gene_classes <- gene_info$gene_class[gene_info$ontology == ontology] %>%
    unique() %>%
    intersect(included.PPA)

  if (length(gene_classes) == 0) return(NULL)

  out <- foreach(gene_class=gene_classes, .combine=rbind) %do% {

    # Data on gene class
    info_class <- gene_info[gene_info$ontology == ontology &
                              gene_info$gene_class == gene_class, ]

    DF <- D %>%
      dplyr::mutate(in_class=as.integer(gene %in% .env$info_class$gene))

    n_variants <- sum(DF$in_class)
    n_fixed <- sum(DF$ALT_fixed[DF$in_class == 1])
    n_lost <- sum(! DF$ALT_fixed[DF$in_class == 1])

    # Model fits
    fit <- glm(ALT_fixed ~ load + load_indels + in_class,
               family=binomial(link="logit"), data=DF)
    coefs <- coef(summary(fit))

    fit_null <- glm(ALT_fixed ~ load + load_indels,
                    family=binomial(link="logit"), data=DF)
    LRT <- anova(fit_null, fit, test="Chisq")

    res <- data.frame(
      ontology=ontology,
      gene_class=gene_class,
      n_genes=dplyr::n_distinct(info_class$gene),
      n_variants=n_variants,
      n_fixed=n_fixed,
      n_lost=n_lost,
      p_fixed=n_fixed / n_variants,
      p_fixed_out=mean(DF$ALT_fixed[DF$in_class == 0]),
      coef=coefs["in_class", "Estimate"],
      se=coefs["in_class", "Std. Error"],
      p_LRT=LRT[2, 5]
    )

    return(res)

  }

  out$FDR <- p.adjust(out$p_LRT, "fdr", n=sum(!is.na(out$p_LRT)))

  return(out)

}

cat("\nclasses tested:", nrow(PPA),
    " FDR < 0.05:", sum(PPA$FDR < 0.05, na.rm=TRUE),
    " of which purged:", sum(PPA$FDR < 0.05 & PPA$coef < 0, na.rm=TRUE), "\n")

#--------------------------------------------------------
# Gene Purging Analyses with ESM scores
#--------------------------------------------------------
# Classes testable with ESM scores
class_esm <- merge(gene_info, D[is.finite(D$esm), c("gene", "ALT_fixed")], by="gene") %>%
  dplyr::group_by(ontology, gene_class) %>%
  dplyr::summarise(n_variants=dplyr::n(),
                   n_fixed=sum(ALT_fixed),
                   n_lost=sum(! ALT_fixed),
                   .groups="drop") %>%
  as.data.frame()

included.PPA_ESM <- class_esm$gene_class[class_esm$n_variants >= min_variants &
                                       class_esm$n_fixed > 0 &
                                       class_esm$n_lost > 0]

cat("classes with scored variants:", nrow(class_esm),
    " testable:", length(included.PPA_ESM), "\n")

# Analyses
PPA_ESM <- foreach(ontology=unique(gene_info$ontology), .combine=rbind) %do% {

  gene_classes <- gene_info$gene_class[gene_info$ontology == ontology] %>%
    unique() %>%
    intersect(included.PPA_ESM)

  if (length(gene_classes) == 0) return(NULL)

  out <- foreach(gene_class=gene_classes, .combine=rbind) %do% {

    # Data on gene class
    info_class <- gene_info[gene_info$ontology == ontology &
                              gene_info$gene_class == gene_class, ]

    DF <- D %>%
      dplyr::mutate(in_class=as.integer(gene %in% .env$info_class$gene))

    # Model fits
    fit <- glm(ALT_fixed ~ load + load_indels + in_class*esm_c,
               family=binomial(link="logit"), data=DF)
    coefs <- coef(summary(fit))

    fit_null <- glm(ALT_fixed ~ load + load_indels + in_class + esm_c,
                    family=binomial(link="logit"), data=DF)
    LRT <- anova(fit_null, fit, test="Chisq")

    # The rows glm kept, so the counts match the fit
    used <- fit$model

    res <- data.frame(
      ontology=ontology,
      gene_class=gene_class,
      n_genes=dplyr::n_distinct(info_class$gene),
      n_variants=sum(used$in_class),
      n_fixed=sum(used$ALT_fixed[used$in_class == 1]),
      coef=coefs["in_class:esm_c", "Estimate"],
      se=coefs["in_class:esm_c", "Std. Error"],
      p_LRT=LRT[2, 5]
    )

    return(res)

  }

  out$FDR <- p.adjust(out$p_LRT, "fdr", n=sum(!is.na(out$p_LRT)))

  return(out)

}

cat("\nclasses tested:", nrow(PPA_ESM),
    " FDR < 0.05:", sum(PPA_ESM$FDR < 0.05, na.rm=TRUE), "\n")

# Output
write.csv(PPA, PPA_file, row.names=FALSE)
write.csv(PPA_ESM, PPA_ESM_file, row.names=FALSE)
