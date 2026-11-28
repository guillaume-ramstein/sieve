# Depletion tests
# Objective: Test the effect of prioritized variants
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/19/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
if (Sys.info()["user"] == "au686885") {
  setwd("C:/Users/au686885/OneDrive - Aarhus Universitet/Projects/SIEVE/Analyses/WP0/DATA/")
} else {
  setwd("/home/ramstein/sieve/WP0/DATA/")
}

# Input
depletion_files <-c("snps"="depletion_tests/D.rds",
                    "indels"="depletion_tests/indels.D.rds")

load_files <- c("snps"="depletion_tests/arm_loads.rds",
                "indels"="depletion_tests/indels.arm_loads.rds")

annot_files <- c("snps"="vep.rds",
                 "indels"="indels.vep.rds")

# Scores
vep_scores <- c("ESM"="esm",
                "SIFT"="sift",
                "PlantCAD"="plantcad",
                "PhytoExpr"="phytoexpr",
                "a2z"="a2z",
                "Frameshift"="frameshift")

score_names <- setNames(names(vep_scores), vep_scores)

# Variant types
variant_types <- list(
  "snps"=list(
    "ESM"=c("missense"),
    "SIFT"=c("missense"),
    "PlantCAD"=c("missense", "proximal", "noncoding"),
    "PhytoExpr"=c("proximal"),
    "a2z"=c("proximal", "noncoding")
  ),
  "indels"=list(
    "Frameshift"=c("CDS")
  )
)

type_names <- c(
  "missense"="Missense variants",
  "proximal"="Gene-proximal variants (excl. non-synonymous variants)",
  "noncoding"="Non-coding variants",
  "CDS"="CDS"
)

# Output
output_dir <- "depletion_tests/"
dir.create(output_dir, showWarnings=FALSE)

input_files <- c("snps"=paste0(output_dir, "model_inputs.rds"),
                 "indels"=paste0(output_dir, "indels.model_inputs.rds"))
QC_files <- c("snps"=paste0(output_dir, "QC_fits.rds"),
              "indels"=paste0(output_dir, "indels.QC_fits.rds"))
fit_files <- c("snps"=paste0(output_dir, "model_fits.rds"),
               "indels"=paste0(output_dir, "indels.model_fits.rds"))

#--------------------------------------------------------
# Functions
#--------------------------------------------------------
library(tidyverse)
library(MASS)
library(Matrix)

library(mgcv)

make_centered_covariates <- function(DF) {
  
  DF %>%
    dplyr::mutate(DP.M2_c=DP.M2 - mean(DP.M2, na.rm=TRUE),
                  DP.M5_c=DP.M5 - mean(DP.M5, na.rm=TRUE))
  
}

#--------------------------------------------------------
# SNP analyses
#--------------------------------------------------------
# Variant depletion
load_DF <- readRDS(load_files["indels"]) %>%
  dplyr::rename(load_indels=load)

D <- readRDS(depletion_files["snps"]) %>%
  merge(load_DF,
        by=c("id", "arm"),
        all.x=TRUE) %>%
  dplyr::mutate(load_indels=replace_na(load_indels, 0))

# SNP annotation
annot_full <- readRDS(annot_files["snps"])

annot_list <- list()

annot_list[["all"]] <- merge(D, annot_full) %>%
  make_centered_covariates() 

# Subsets by variant types
annot_list[["missense"]] <- dplyr::filter(annot_list[["all"]],
                                          variant_type == "NONSYNONYMOUS",
                                          is.finite(esm),
                                          is.finite(sift),
                                          is.finite(plantcad)) %>%
  make_centered_covariates()

annot_list[["proximal"]] <- dplyr::filter(annot_list[["all"]],
                                          feature != "CDS",
                                          is.finite(plantcad),
                                          is.finite(a2z),
                                          is.finite(phytoexpr)) %>%
  make_centered_covariates()

annot_list[["noncoding"]] <- dplyr::filter(annot_list[["all"]],
                                           feature != "CDS",
                                           is.finite(plantcad),
                                           is.finite(a2z)) %>%
  make_centered_covariates()

saveRDS(annot_list, input_files["snps"])

# Quality checks
QC_check <- list()

for (snp_type in names(annot_list)) {
  
  print(snp_type)
  
  # Annotation data
  annot <- annot_list[[snp_type]]
  
  # GLM
  QC_check[[snp_type]] <- glm(ALT_fixed ~ load + load_indels + DP.M2_c + DP.M5_c, family=binomial(), data=annot)
  
  print(summary(QC_check[[snp_type]]))
  
}

saveRDS(QC_check, QC_files["snps"])

# SNP depletion analysis
included_vep <- names(vep_scores)[vep_scores %in% colnames(annot_list[["all"]])]

fit <- list()

for (vep in included_vep) {
  
  print(vep)
  
  for (snp_type in variant_types[["snps"]][[vep]]) {
    
    print(snp_type)
    
    # Annotation data
    annot <- annot_list[[snp_type]]
    
    n_finite <- annot[, vep_scores[[vep]], drop=FALSE] %>%
      as.matrix() %>%
      is.finite() %>%
      rowSums()
    
    fit_DF <- annot[n_finite == length(vep_scores[[vep]]), ]
    
    f_null <- "ALT_fixed ~ load + load_indels + DP.M2_c + DP.M5_c"
    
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
    
    print(anova(fit[[vep]][[snp_type]][["null_gam"]],
                fit[[vep]][[snp_type]][["gam"]],
                test="Chisq"))
    
  }
  
}

saveRDS(fit, fit_files["snps"])

#--------------------------------------------------------
# Indel analyses
#--------------------------------------------------------
# Variant depletion
load_DF <- readRDS(load_files["snps"])

D <- readRDS(depletion_files["indels"]) %>%
  dplyr::rename(load_indels=load) %>%
  merge(load_DF,
        by=c("id", "arm"),
        all.x=TRUE) %>%
  dplyr::mutate(load=replace_na(load, 0))

# SNP annotation
annot_full <- readRDS(annot_files["indels"])

annot_list <- list()

annot_list[["all"]] <- merge(D, annot_full)  %>%
  make_centered_covariates()

annot_list[["CDS"]] <- dplyr::filter(annot_list[["all"]],
                                     feature == "CDS")%>%
  make_centered_covariates()

annot_list[["proximal"]] <- dplyr::filter(annot_list[["all"]],
                                          feature != "CDS",
                                          distance_to_nearest <= 4000) %>%
  make_centered_covariates()

annot_list[["noncoding"]] <- dplyr::filter(annot_list[["all"]],
                                           feature != "CDS") %>%
  make_centered_covariates()

saveRDS(annot_list, input_files["indels"])

# Quality checks
QC_check <- list()

for (indel_type in names(annot_list)) {
  
  print(indel_type)
  
  # Annotation data
  annot <- annot_list[[indel_type]]
  
  # GLM
  QC_check[[indel_type]] <- glm(ALT_fixed ~ load + load_indels + DP.M2_c + DP.M5_c, family=binomial(), data=annot)
  
  print(summary(QC_check[[indel_type]]))
  
}

saveRDS(QC_check, QC_files["indels"])

# Indel depletion analysis
included_vep <- names(vep_scores)[vep_scores %in% colnames(annot_list[["all"]])]

fit <- list()

for (vep in included_vep) {
  
  print(vep)
  
  for (indel_type in variant_types[["indels"]][[vep]]) {
    
    print(indel_type)
    
    # Annotation data
    annot <- annot_list[[indel_type]]
    
    n_finite <- annot[, vep_scores[[vep]], drop=FALSE] %>%
      as.matrix() %>%
      is.finite() %>%
      rowSums()
    
    fit_DF <- annot[n_finite == length(vep_scores[[vep]]), ]
    
    # GLM
    f_null <- "ALT_fixed ~ load + load_indels + DP.M2_c + DP.M5_c"
    
    fit[[vep]][[indel_type]][["null_glm"]] <- f_null %>%
      as.formula() %>%
      glm(family=binomial(), data=fit_DF)
    
    fit[[vep]][[indel_type]][["glm"]] <- paste(f_null, "+", paste(vep_scores[[vep]], collapse=" + ")) %>%
      as.formula() %>%
      glm(family=binomial(), data=fit_DF)
    
    print(summary(fit[[vep]][[indel_type]][["glm"]]))
    
    print(anova(fit[[vep]][[indel_type]][["null_glm"]],
                fit[[vep]][[indel_type]][["glm"]],
                test="Chisq"))
    
  }
  
}

saveRDS(fit, fit_files["indels"])
