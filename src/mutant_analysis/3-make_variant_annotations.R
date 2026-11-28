# Make variant annotations
# Objective: Annotate SNPs by gene feature and variant scores
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/18/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("/home/ramstein/sieve/WP0/DATA")

# Input
annot_file <- "annot.filtered.rds"
X.M2_file <- "genotypes/M2_genotypes.rds"

score_files <- c("sift"="scores/sift.scores.tsv",
                 "esm"="scores/esm.scores.tsv",
                 "plantcad"="scores/plantCAD_scores.tsv",
                 "a2z"="scores/a2z.scores.ref.alt.tsv",
                 "phytoexpr"="scores/PhytoExpr/bdi.newexppred.sequences.csv")

selected_scores <- list(
  "missense"=c("sift", "esm", "plantcad"),
  "noncoding"=c("a2z", "plantcad"),
  "proximal"=c("phytoexpr", "a2z", "plantcad")
)

transcript_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.protein_primaryTranscriptOnly.fa.gz"
gff_file <- "gene_annotations/BdistachyonBd21_3_537_v1.2.gene.gff3.gz"

# Parameters
n_perm <- 100

base_quantiles <- c(0.005, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1)

# Output
vep_file <- "vep.rds"

output_dir <- "burden_tests/"
dir.create(output_dir, showWarnings=FALSE)
load_file <- paste0(output_dir, "B.rds")

#-------------------------------------------------
# Functions
#-------------------------------------------------
library(tidyverse)
library(MASS)
library(Matrix)

library(data.table)
library(foreach)

library(SNPRelate)

library(stringr)

library(GenomicRanges)
library(GenomicFeatures)
library(rtracklayer)

#-------------------------------------------------
# Information about singletons
#-------------------------------------------------
# Genotypic data
X <- readRDS(X.M2_file)

# SNP annotation
SNP_annot <- readRDS(annot_file)

#-------------------------------------------------
# Gene annotations
#-------------------------------------------------
# Primary transcripts
primary_transcripts <- readLines(transcript_file, warn=FALSE) %>%
  grep("^>", ., value=TRUE) %>%
  str_match("(?:^|\\s)transcript=(\\S+)") %>%
  .[, 2]

# Transcript regions
gff <- rtracklayer::import(gff_file)
mRNA <- gff[gff$type == "mRNA" & gff$Name %in% primary_transcripts]

variant_gr <- GRanges(
  seqnames = SNP_annot$chromosome,
  ranges = IRanges(start=SNP_annot$position, end=SNP_annot$position)
)

mRNA_hits <- findOverlaps(variant_gr, mRNA)

mRNA_annot <- data.frame(
  chromosome=SNP_annot$chromosome[queryHits(mRNA_hits)],
  position=SNP_annot$position[queryHits(mRNA_hits)],
  transcript=mRNA$Name[subjectHits(mRNA_hits)]
)

# Distance to nearest gene
dist_hits <- distanceToNearest(variant_gr, mRNA)

dist_annot <- data.frame(
  chromosome=SNP_annot$chromosome[queryHits(dist_hits)],
  position=SNP_annot$position[queryHits(dist_hits)],
  nearest_transcript=mRNA$Name[subjectHits(dist_hits)],
  distance_to_nearest=as.data.frame(dist_hits)$distance
)

# Merging annotations
annot <- SNP_annot %>%
  dplyr::select(-c(generation, AD, DP, GQ, GT, case)) %>%
  dplyr::left_join(mRNA_annot, by=c("chromosome", "position")) %>%
  dplyr::left_join(dist_annot, by=c("chromosome", "position"))

#-------------------------------------------------
# VEP scores
#-------------------------------------------------
# SIFT
sift <- as.data.frame(fread(score_files["sift"])) %>%
  dplyr::mutate(TRANSCRIPT_ID=sub("[.]v1[.]2$", "", TRANSCRIPT_ID),
                mutation=paste0(REF_AMINO, AMINO_POS, ALT_AMINO)) %>%
  dplyr::filter(TRANSCRIPT_ID %in% .GlobalEnv$primary_transcripts) %>%
  dplyr::rename(chromosome=CHROM,
                position=POS,
                REF=REF_ALLELE,
                ALT=ALT_ALLELE,
                transcript=TRANSCRIPT_ID,
                feature=REGION,
                variant_type=VARIANT_TYPE,
                sift=SIFT_SCORE) %>%
  dplyr::select(chromosome,
                position,
                REF,
                ALT,
                transcript,
                feature,
                variant_type,
                mutation,
                sift)

# ESM
esm <- as.data.frame(fread(score_files["esm"])) %>%
  dplyr::rename(esm=score,
                REF=allele1,
                ALT=allele2)

# PlantCAD
plantcad <- as.data.frame(fread(score_files["plantcad"])) %>%
  dplyr::rename(chromosome=V1,
                position=V2,
                REF=V3,
                ALT=V4,
                plantcad=V5) %>%
  dplyr::filter(! grepl(",", ALT)) %>%
  dplyr::mutate(plantcad=as.numeric(plantcad))

# a2z
a2z <- as.data.frame(fread(score_files["a2z"])) %>%
  dplyr::mutate(a2z=log(alt.ocr/ref.ocr))

parts <- strsplit(a2z$variant, "[:/]")
stopifnot(all(lengths(parts) == 4))
a2z_info <- do.call(rbind, parts)

a2z$chromosome <- a2z_info[, 1]
a2z$position <- as.integer(a2z_info[, 2])
a2z$REF <-  a2z_info[, 3]
a2z$ALT <-  a2z_info[, 4]

a2z <- dplyr::select(a2z, -variant) %>%
  dplyr::filter(ALT != "*")

# PhytoExpr
phytoexpr.full <- fread(score_files["phytoexpr"]) %>%
  dplyr::filter(transcript %in% .GlobalEnv$primary_transcripts) %>%
  dplyr::mutate(score=(model1+model2+model3+model4+model5)/5) %>%
  dplyr::rename(position=pos,
                REF=ref,
                ALT=alt)

phytoexpr.ref <- dplyr::filter(phytoexpr.full, is.na(position)) %>%
  dplyr::select(transcript, score) %>%
  dplyr::rename(score.ref=score)

stopifnot(!any(duplicated(phytoexpr.ref$transcript)))

phytoexpr.alt <- dplyr::filter(phytoexpr.full, !is.na(position)) %>%
  dplyr::select(chromosome, position, REF, ALT, transcript, score) %>%
  dplyr::rename(score.alt=score)

phytoexpr <- merge(phytoexpr.ref, phytoexpr.alt, by="transcript") %>%
  dplyr::mutate(score=score.alt-score.ref) %>%
  dplyr::group_by(chromosome, position, REF, ALT) %>%
  dplyr::summarise(phytoexpr=mean(score), .groups="drop") %>%
  as.data.frame()

# Output
vep <- merge(annot, sift, all.x=TRUE) %>%
  merge(esm, all.x=TRUE) %>%
  merge(plantcad, all.x=TRUE) %>%
  merge(a2z, all.x=TRUE) %>%
  merge(phytoexpr, all.x=TRUE)

vep$feature[is.na(vep$transcript)] <- "intergenic"
vep$feature[(!is.na(vep$transcript)) & is.na(vep$feature)] <- "intron"

saveRDS(vep, vep_file)

#-------------------------------------------------
# Subsets of VEP data
#-------------------------------------------------
vep_list <- list()

vep_list[["missense"]] <- dplyr::filter(vep,
                                        variant_type == "NONSYNONYMOUS",
                                        is.finite(esm),
                                        is.finite(sift),
                                        is.finite(plantcad))

vep_list[["proximal"]] <- dplyr::filter(vep,
                                        feature != "CDS",
                                        is.finite(plantcad),
                                        is.finite(a2z),
                                        is.finite(phytoexpr))

vep_list[["noncoding"]] <- dplyr::filter(vep,
                                         feature != "CDS",
                                         is.finite(plantcad),
                                         is.finite(a2z))

#-------------------------------------------------
# Mutational loads
#-------------------------------------------------
B <- list()

# Total load
B[["total"]] <- data.frame(
  id=rownames(X),
  homs=rowSums(X == 2),
  hets=rowSums(X == 1)
)

# Quantiles
quantiles <- replicate(length(score_files), base_quantiles, simplify=FALSE) %>% 
  setNames(names(score_files))

# Load at prioritized variants
for (snp_type in names(vep_list)) {
  
  print(snp_type)
  
  annot_VEP <- merge(annot, vep_list[[snp_type]]) %>%
    dplyr::mutate(snp.id=as.character(snp.id))
  
  X_VEP <- X[, annot_VEP$snp.id]
  
  B[[snp_type]] <- list()
  
  for (effect in c("negative", "positive")) {
    
    print(effect)
    
    s <- ifelse(effect == "negative", 1, -1)
    
    B[[snp_type]][[effect]] <- list()
    
    for (metric in intersect(selected_scores[[snp_type]], colnames(annot_VEP))) {
      
      print(metric)
      
      score <- s * annot_VEP[, metric]
      
      B[[snp_type]][[effect]][[metric]] <- foreach(k=0:n_perm) %do% {
        
        if (k %% 50 == 0) print(k)
        
        # SNP weights
        w <- score
        
        if (k > 0) {
          
          set.seed(k)
          
          w[is.finite(w)] <- sample(w[is.finite(w)])
          
        }
        
        # Load at prioritized SNPs
        out <- foreach(qval=quantiles[[metric]]) %do% {
          
          threshold <- quantile(score, qval, na.rm=TRUE)
          
          X_prioritized <- X_VEP[, which(w <= threshold), drop=FALSE] 
          X_prioritized <- X_prioritized[ , unique(colnames(X_prioritized)), drop=FALSE]
          
          data.frame(
            id=rownames(X_VEP),
            homs=rowSums(X_prioritized == 2),
            hets=rowSums(X_prioritized == 1)
          )
          
        }
        
        names(out) <- as.character(quantiles[[metric]])
        
        return(out)
        
      }
      
      names(B[[snp_type]][[effect]][[metric]]) <- as.character(0:n_perm)
      
    }
    
    # Output
    saveRDS(B, load_file)
    
  }
  
}
