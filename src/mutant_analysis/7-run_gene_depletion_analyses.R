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

# GO annotations
GO_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.annotation_info.txt"
slim_file <- "gene_annotations/goslim_plant.obo"

excluded_go_ids <- c("GO:0003674", "GO:0008150", "GO:0009987", "GO:0005575") 

# Transcript information
gff_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.gene.gff3.gz"

transcript_file <- "BdistachyonBd21_3_537_v1.2.protein_primaryTranscriptOnly.tsv"
liftover_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.reference_locus.txt"
pathway_file <- "gene_annotations/brachypodiumcyc_pathways.20230103"

# Test parameters
min_genes <- 10
min_variants <- 20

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
  
  # grep lines starting with "id: GO:" inside [Term] blocks
  ids <- grep("^id: GO:", lines, value = TRUE)
  
  # Clean up string to keep only "GO:XXXXXXX"
  gsub("id: ", "", ids)
  
}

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

# GO classes
GO_DF <- fread(GO_file) %>%
  as.data.frame()

# GO slim IDs
slim_ids <- get_slim_ids(slim_file)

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
    
    if (length(go_ids) > 0) {
      
      hits <- c(sapply(ancestors[go_ids], intersect, slim_ids),
                intersect(go_ids, slim_ids)) %>%
        unlist() %>%
        unique()
      
    }
    
    if (length(go_ids) > 0) {
      
      out <- data.frame(
        gene=go_entry["locusName"],
        transcript=go_entry["transcriptName"],
        ontology=go_type,
        GO=hits,
        row.names=NULL
      )
      
      return(out)
      
    }
    
  })
  
}

GO_slim <- GO_slim[! sapply(GO_slim, is.null)] %>%
  list_rbind()

GO_slim$term <- slim_info$TERM[match(GO_slim$GO, slim_info$GOID)]

# Output
saveRDS(annot, missense_annot_file)
saveRDS(count_DF, count_file)

fwrite(cyc, cyc_file, sep="\t")

fwrite(slim_info, slim_info_file, sep="\t")
fwrite(GO_slim, slim_annotation_file, sep="\t")

fwrite(D, D_file, sep="\t")

#--------------------------------------------------------
# Data analysis
#--------------------------------------------------------
cyc_input <- cbind(ontology="PMN", cyc[, c("gene", "Pathway.name")]) %>%
  dplyr::rename(gene_class=Pathway.name)

GO_input <- dplyr::mutate(GO_slim, gene_class=paste0(term, " (", GO, ")")) %>%
  dplyr::filter(! GO %in% .GlobalEnv$excluded_go_ids) %>%
  dplyr::select(ontology, gene, gene_class)

gene_info <-  rbind(cyc_input, GO_input)

# Selecting classes
class_count <- dplyr::filter(gene_info, gene %in% unique(.GlobalEnv$annot$gene)) %>%
  pull(gene_class) %>%
  table()

included_classes <- names(class_count)[class_count > min_genes]

# Gene Depletion Analyses
PDA <- foreach(ontology=unique(gene_info$ontology), .combine=rbind) %do% {
  
  gene_classes <- gene_info$gene_class[gene_info$ontology == ontology] %>%
    unique() %>%
    intersect(included_classes)
  
  out <- foreach(gene_class=gene_classes, .combine=rbind) %do% {
    
    # Data on gene class
    info_class <- gene_info[gene_info$gene_class == gene_class, ]
    
    DF <- count_DF %>%
      dplyr::mutate(in_class=as.integer(gene %in% .GlobalEnv$info_class$gene))
    
    # Model fits
    fit <- glm(in_class ~ hom_rate + het_rate, family=binomial(link="logit"), data=DF)
    res <- coef(summary(fit))
    
    fit_null <- glm(in_class ~ 1, family=binomial(link="logit"), data=DF)
    LRT <- anova(fit_null, fit, test="Chisq")
    
    data.frame(
      ontology=ontology,
      gene_class=gene_class,
      coef_hom=res["hom_rate", "Estimate"],
      coef_het=res["het_rate", "Estimate"],
      se_hom=res["hom_rate", "Std. Error"],
      se_het=res["het_rate", "Std. Error"],
      p_LRT=LRT[2, 5]
    )
    
  }
  
  out$FDR <- p.adjust(out$p_LRT, "fdr")
  
  return(out)
  
}
 
# Gene Purging Analyses
PPA <- foreach(ontology=unique(gene_info$ontology), .combine=rbind) %do% {
  
  gene_classes <- gene_info$gene_class[gene_info$ontology == ontology] %>%
    unique() %>%
    intersect(included_classes)
  
  out <- foreach(gene_class=gene_classes, .combine=rbind) %do% {
    
    # Data on gene class
    info_class <- gene_info[gene_info$gene_class == gene_class, ]
    
    DF <- D %>%
      dplyr::mutate(in_class=as.integer(gene %in% .GlobalEnv$info_class$gene))
    
    # Model fits
    n_obs <- min(sum(DF$in_class), sum(! DF$in_class))
    
    if (n_obs >= min_variants) {
      
      fit <- glm(ALT_fixed ~ load + in_class, family=binomial(link="logit"), data=DF)
      res <- coef(summary(fit))
      
      fit_null <- glm(ALT_fixed ~ load, family=binomial(link="logit"), data=DF)
      LRT <- anova(fit_null, fit, test="Chisq")
      
      res <- data.frame(
        ontology=ontology,
        gene_class=gene_class,
        n_obs=n_obs,
        coef=res["in_class", "Estimate"],
        se=res["in_class", "Std. Error"],
        p_LRT=LRT[2, 5]
      )
      
    } else {
      
      res <- data.frame(
        ontology=ontology,
        gene_class=gene_class,
        n_obs=n_obs,
        coef=NA,
        se=NA,
        p_LRT=NA
      )
      
    }
    
    return(res)
    
  }
  
  out$FDR <- p.adjust(out$p_LRT, "fdr")
  
  return(out)
  
}

# Gene purging analyses with ESM scores
PPA_ESM <- foreach(ontology=unique(gene_info$ontology), .combine=rbind) %do% {
  
  gene_classes <- gene_info$gene_class[gene_info$ontology == ontology] %>%
    unique() %>%
    intersect(included_classes)
  
  out <- foreach(gene_class=gene_classes, .combine=rbind) %do% {
    
    # Data on gene class
    info_class <- gene_info[gene_info$gene_class == gene_class, ]
    
    DF <- D %>%
      dplyr::mutate(in_class=as.integer(gene %in% .GlobalEnv$info_class$gene))
    
    # Model fits
    n_obs <- min(sum(DF$in_class), sum(! DF$in_class))
    
    if (n_obs >= min_variants) {
      
      fit <- glm(ALT_fixed ~ load + in_class*esm, family=binomial(link="logit"), data=DF)
      res <- coef(summary(fit))
      
      fit_null <- glm(ALT_fixed ~ load + esm, family=binomial(link="logit"), data=DF)
      LRT <- anova(fit_null, fit, test="Chisq")
      
      res <- data.frame(
        ontology=ontology,
        gene_class=gene_class,
        n_obs=n_obs,
        effect=c("class", "esm", "class:esm"),
        coef=res[c("in_class", "esm", "in_class:esm"), "Estimate"],
        se=res[c("in_class", "esm", "in_class:esm"), "Std. Error"],
        p_LRT=LRT[2, 5]
      )
      
    } else {
      
      res <- data.frame(
        ontology=ontology,
        gene_class=gene_class,
        n_obs=n_obs,
        effect=NA,
        coef=NA,
        se=NA,
        p_LRT=NA
      )
      
    }
    
    return(res)
    
  }
  
  out$FDR <- p.adjust(out$p_LRT, "fdr")
  
  return(out)
  
}

# Output
write.csv(PDA, PDA_file, row.names=FALSE)
write.csv(PPA, PPA_file, row.names=FALSE)
write.csv(PPA_ESM, PPA_ESM_file, row.names=FALSE)
