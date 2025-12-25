# Depletion tests
# Objective: Test the effect of prioritized variants
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/19/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
overwrite <- TRUE

setwd("C:/Users/au686885/OneDrive - Aarhus Universitet/Projects/SIEVE/Analyses/WP0/DATA/")

# Input
depletion_file <- "depletion_tests/D.rds"

annot_file <- "vep.rds"

vep_scores <- c("ESM"="esm",
                "SIFT"="sift",
                "PlantCAD"="plantcad",
                "PhytoExpr"="phytoexpr",
                "a2z"="a2z")
score_names <- setNames(names(vep_scores), vep_scores)

snp_types <- list(
  "ESM"=c("missense"),
  "SIFT"=c("missense"),
  "PlantCAD"=c("missense", "proximal", "noncoding"),
  "PhytoExpr"=c("proximal"),
  "a2z"=c("proximal", "noncoding")
)

type_names <- c(
  "missense"="Missense variants",
  "proximal"="Gene-proximal variants (excl. non-synonymous variants)",
  "noncoding"="Non-coding variants"
)

related_lines <- read.csv("Related_M2_lines.csv", header=FALSE)$V1

# Output
output_dir <- "depletion_tests/"
dir.create(output_dir, showWarnings=FALSE)

input_file <- paste0(output_dir, "model_inputs.rds")
fit_file <- paste0(output_dir, "model_fits.rds")
res_file <- paste0(output_dir, "test_results.csv")

#--------------------------------------------------------
# Functions
#--------------------------------------------------------
library(tidyverse)
library(MASS)
library(Matrix)

library(mgcv)

#--------------------------------------------------------
# Data
#--------------------------------------------------------
# Variant depletions
D <- readRDS(depletion_file)

# SNP annotation
annot_full <- readRDS(annot_file)

annot_list <- list()

annot_list[["all"]] <- merge(D, annot_full)

annot_list[["missense"]] <- dplyr::filter(annot_list[["all"]],
                                          variant_type == "NONSYNONYMOUS",
                                          is.finite(esm),
                                          is.finite(sift),
                                          is.finite(plantcad))

annot_list[["proximal"]] <- dplyr::filter(annot_list[["all"]],
                                           ! variant_type %in% c("NONSYNONYMOUS", "SYNONYMOUS", "START-LOST", "STOP-GAIN"),
                                           is.finite(plantcad),
                                           is.finite(a2z),
                                           is.finite(phytoexpr))

annot_list[["noncoding"]] <- dplyr::filter(annot_list[["all"]],
                                           ! variant_type %in% c("NONSYNONYMOUS", "SYNONYMOUS", "START-LOST", "STOP-GAIN"),
                                           is.finite(plantcad),
                                           is.finite(a2z))

saveRDS(annot_list, input_file)

#--------------------------------------------------------
# Depletion analysis
#--------------------------------------------------------
if (overwrite || !file.exists(fit_file)) {
  
  fit <- list()
  
  for (vep in names(vep_scores)) {
    
    print(vep)
    
    for (snp_type in snp_types[[vep]]) {
      
      print(snp_type)
      
      # Annotation data
      annot <- annot_list[[snp_type]]
      
      n_finite <- annot[, vep_scores[[vep]], drop=FALSE] %>%
        as.matrix() %>%
        is.finite() %>%
        rowSums()
      
      fit_DF <- annot[n_finite == length(vep_scores[[vep]]), ]
      
      f_null <- "ALT_fixed ~ load"
      
      # GLM
      fit[[vep]][[snp_type]][["glm"]] <- paste(f_null, "+", paste(vep_scores[[vep]], collapse=" + ")) %>%
        as.formula() %>%
        glm(family=binomial(), data=fit_DF)
      
      print(summary(fit[[vep]][[snp_type]][["glm"]]))
      
      # GAM
      gam_functions <- sapply(vep_scores[[vep]], 
                              function(vep_score) paste0(vep_score, " + s(", vep_score, ", bs='cs')")) %>%
        paste(collapse=" + ")
      
      fit[[vep]][[snp_type]][["null_gam"]] <- f_null %>%
        as.formula() %>%
        gam(family=binomial(), data=fit_DF)
      
      fit[[vep]][[snp_type]][["gam"]] <- paste(f_null, "+", gam_functions) %>%
        as.formula() %>%
        gam(family=binomial(), data=fit_DF)
      
      print(summary(fit[[vep]][[snp_type]][["gam"]]))
      
    }
    
  }
  
  saveRDS(fit, fit_file)
  
} else {
  
  fit <- readRDS(fit_file)
  
}
