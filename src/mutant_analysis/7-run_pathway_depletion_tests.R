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

depletion_file <- "depletion_tests/D.rds"

# Quality control of samples
QC_file <- "QC.rds"

# Transcript information
gff_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.gene.gff3.gz"

transcript_file <- "BdistachyonBd21_3_537_v1.2.protein_primaryTranscriptOnly.tsv"
liftover_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.reference_locus.txt"
pathway_file <- "gene_annotations/brachypodiumcyc_pathways.20230103"

min_pathway_genes <- 10
min_pathway_variants <- 20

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
cyc_file <- paste0(output_dir, "cyc.rds")

PDA_file <- paste0(output_dir, "PDA_results.csv")
PPA_file <- paste0(output_dir, "PPA_results.csv")

#--------------------------------------------------------
# Functions
#--------------------------------------------------------
library(tidyverse)
library(foreach)
library(data.table)

library(rtracklayer)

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
primary_transcripts <- read.table(transcript_file,
                                  header=TRUE,
                                  sep='\t',
                                  fill=TRUE,
                                  stringsAsFactors=FALSE)$transcript

tx_info <- rtracklayer::import(gff_file) %>%
  as.data.frame() %>%
  dplyr::filter(type == "mRNA") %>%
  dplyr::rename(gene=Parent) %>%
  dplyr::mutate(gene=sub("[.]v1[.]2$", "", gene))

# SIFT_DB
sift_DB <- foreach(fn=names(sift_files), .combine=rbind) %do% {
  
  sift_file <- sift_files[fn]
  
  fread(sift_file) %>%
    dplyr::mutate(chromosome=.GlobalEnv$fn) %>%
    dplyr::rename(position=`#Position`,
                  REF=Ref_allele,
                  ALT=New_allele,
                  transcript=Transcript_id,
                  gene=Gene_id) %>%
    dplyr::filter((REF == "G" & ALT == "A") | (REF == "C" & ALT == "T"),
                  !is.na(Ref_amino_acid),
                  Ref_amino_acid != New_amino_acid,
                  Ref_amino_acid != "*" & New_amino_acid != "*") %>%
    dplyr::mutate(transcript=sub("[.]v1[.]2$", "", transcript),
                  gene=sub("[.]v1[.]2$", "", gene)) %>%
    dplyr::filter(transcript %in% .GlobalEnv$primary_transcripts)
  
}

gc()

# Variant annotations
annot <- readRDS(annot_file) %>%
  dplyr::mutate(treatment=substr(id, 1, 1)) %>%
  dplyr::filter(snp_name %in% .GlobalEnv$snp_info$snp_name,
                !is.na(transcript),
                treatment == "M") %>%
  merge(snp_info, all.x=TRUE) %>%
  data.table() %>%
  merge(sift_DB,
        by=c("chromosome", "position", "REF", "ALT", "transcript"))

# Count of mutations at M2
get_count <- function(x, ID) {
  out <- as.integer(table(x)[ID])
  out[is.na(out)] <- 0
  return(out)
}

count_DF <- data.frame(
  gene=tx_info[match(primary_transcripts, tx_info$Name), "gene"],
  transcript=primary_transcripts,
  max=get_count(sift_DB$transcript, primary_transcripts),
  hom=get_count(annot[annot$GT %in% c("1/1", "1|1"), "transcript"], primary_transcripts),
  het=get_count(annot[! annot$GT %in% c("1/1", "1|1"), "transcript"], primary_transcripts),
  total=get_count(annot[, "transcript"], primary_transcripts)) %>%
  dplyr::filter(max > 0) %>%
  dplyr::mutate(hom_rate=hom/max,
                het_rate=het/max)

stopifnot(all(count_DF$total == count_DF$hom + count_DF$het))

# Depletion from M2 to M5
D <- readRDS(depletion_file) %>%
  merge(annot)

# Pathway information
gene_map <- read.table(liftover_file) %>%
  dplyr::rename(transcript=V1,
                Gene.name=V2)
gene_map$gene <- tx_info[match(gene_map$transcript, tx_info$Name), "gene"]
gene_map <- gene_map[, c("Gene.name", "gene")]

cyc <- read.table(pathway_file,
                  header=TRUE,
                  sep="\t",
                  quote="",
                  fill=TRUE,
                  stringsAsFactors=FALSE) %>%
  merge(gene_map, by="Gene.name")

# Output
saveRDS(annot, missense_annot_file)
saveRDS(count_DF, count_file)
saveRDS(cyc, cyc_file)

#--------------------------------------------------------
# Data analysis
#--------------------------------------------------------
# Selecting pathways
pathway_count <- dplyr::filter(cyc, gene %in% unique(.GlobalEnv$annot$gene)) %>%
  pull(Pathway.name) %>%
  table()

pathways <- names(pathway_count)[pathway_count > min_pathway_genes]

# Pathway Depletion Analyses
PDA <- foreach(pathway=pathways, .combine=rbind) %do% {
  
  # Data at pathway
  cyc_pw <- cyc[cyc$Pathway.name == pathway, ]
  
  DF <- count_DF %>%
    dplyr::mutate(in_pathway=as.integer(gene %in% .GlobalEnv$cyc_pw$gene))
  
  # Model fits
  fit <- glm(in_pathway ~ hom_rate + het_rate, family=binomial(link="logit"), data=DF)
  res <- coef(summary(fit))
  
  fit_null <- glm(in_pathway ~ 1, family=binomial(link="logit"), data=DF)
  LRT <- anova(fit_null, fit, test="Chisq")
  
  data.frame(
    pathway=pathway,
    coef_hom=res["hom_rate", "Estimate"],
    coef_het=res["het_rate", "Estimate"],
    se_hom=res["hom_rate", "Std. Error"],
    se_het=res["het_rate", "Std. Error"],
    p_LRT=LRT[2, 5]
  )
  
}

PDA$FDR <- p.adjust(PDA$p_LRT, "fdr")

# Pathway Purging Analyses
PPA <- foreach(pathway=pathways, .combine=rbind) %do% {
  
  # Data at pathway
  cyc_pw <- cyc[cyc$Pathway.name == pathway, ]
  
  DF <- D %>%
    dplyr::mutate(in_pathway=as.integer(gene %in% .GlobalEnv$cyc_pw$gene))
  
  # Model fits
  if (sum(DF$in_pathway) >= min_pathway_variants) {
    
    fit <- glm(ALT_fixed ~ load + in_pathway, family=binomial(link="logit"), data=DF)
    res <- coef(summary(fit))
    
    fit_null <- glm(ALT_fixed ~ load, family=binomial(link="logit"), data=DF)
    LRT <- anova(fit_null, fit, test="Chisq")
    
    out <- data.frame(
      pathway=pathway,
      coef=res["in_pathway", "Estimate"],
      se=res["in_pathway", "Std. Error"],
      p_LRT=LRT[2, 5]
    )
    
  } else {
    
    out <- data.frame(
      pathway=pathway,
      coef=NA,
      se=NA,
      p_LRT=NA
    )
    
  }
  
}

PPA$FDR <- p.adjust(PPA$p_LRT, "fdr")

# Output
write.csv(PDA, PDA_file, row.names=FALSE)
write.csv(PPA, PPA_file, row.names=FALSE)
