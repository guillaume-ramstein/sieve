# Burden tests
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
QC_file <- "QC.rds"

GDS_file <- "genotypes/snps.combined.gds"

load_file <- "burden_tests/B.rds"
indels_file <- "burden_tests/indels.B.rds"

missingness_ceiling <- 0.05

phenotype_file <- "phenotypes/phenotypes.rds"
traits <- c("heading", "height", "weight", "germinations")

annot_file <- "vep.rds"
vep_variables <- c("sift", "esm", "plantcad", "a2z", "phytoexpr")

# Regression analysis
include_GRM <- TRUE
n_perm <- 100

# Output
output_dir <- "burden_tests/"
dir.create(output_dir, showWarnings=FALSE)

GRM_file <- paste0(output_dir, "GRM.rds")
models_file <- paste0(output_dir, "model_fits.rds")
results_file <- paste0(output_dir, "regression_results.rds")

#--------------------------------------------------------
# Functions
#--------------------------------------------------------
library(tidyverse)
library(MASS)
library(Matrix)
library(foreach)
library(scales)
library(reshape2)

library(RcppEigen)
library(MM4LMM)

library(SNPRelate)

upper <- function(mat) {
  mat[upper.tri(mat, diag=FALSE)]
}

MMEst_summary <- function(fit) {
  
  b <- fit$Beta
  se <- sqrt(diag(fit$VarBeta))
  
  data.frame("Estimate"=b,
             "Std. Error"=se,
             "Pr(>|z|)"=pchisq((b/se)^2, df=1, lower.tail=FALSE),
             check.names=FALSE
  )
  
}

empirical_P <- function(obs, x, pseudo_count=0) {
  
  (min(sum(obs <= x), sum(obs >= x)) + pseudo_count) /
    (length(x) + pseudo_count)
  
}

#--------------------------------------------------------
# Data
#--------------------------------------------------------
# Phenotypes
phenotypes <- readRDS(phenotype_file)

for (germination_traits in c("germinations.M3", "germinations.M4")) {
  phenotypes[[germination_traits]]$germinations <- 100 * phenotypes[[germination_traits]]$germinations / 5
}

# Total load
QC <- readRDS(QC_file)
included_lines <- QC$line[QC$selected]

# B <- readRDS(load_file)
# 
# total_load <- B[["total"]] %>%
#   dplyr::mutate(treatment=substr(id, 1, 1)) %>%
#   dplyr::rename(homs_total=homs,
#                 hets_total=hets) %>%
#   dplyr::filter(id %in% .GlobalEnv$included_lines)

B <- readRDS(load_file)
B_indels <- readRDS(indels_file)

total_load <- merge(B[["total"]],
                    B_indels[["total"]],
                    by="id",
                    suffixes = c("_total.snps", "_total.indels")) %>%
  dplyr::mutate(treatment=substr(id, 1, 1)) %>%
  dplyr::filter(id %in% .GlobalEnv$included_lines)

# SNP annotation
annot <- readRDS(annot_file)

# Genotypic data
if (! file.exists(GRM_file)) {
  
  geno <- snpgdsOpen(GDS_file)
  
  GRM_list <- snpgdsGRM(geno,
                        method="EIGMIX",
                        missing.rate=missingness_ceiling,
                        sample.id=included_lines,
                        autosome.only=FALSE,
                        with.id=TRUE)
  
  G <- as.matrix(nearPD(GRM_list$grm)$mat)
  rownames(G) <- colnames(G) <- GRM_list$sample.id
  
  snpgdsClose(geno)
  
  saveRDS(G, GRM_file)
  
} else {
  
  G <- readRDS(GRM_file)
  
}

#--------------------------------------------------------
# Burden tests
#--------------------------------------------------------
results <- data.frame()
model_fits <- list()

for (trait in traits) {
  
  # Phenotypes
  DF.phenotype <- foreach(generation=c('M3','M4'), .combine=rbind) %do% {
    
    DF.table <- cbind(generation=generation,
                      phenotypes[[paste('table', generation, sep=".")]][, c("ID", "table")])
    
    merge(phenotypes[[paste(trait, generation, sep='.')]],
          DF.table,
          by="ID")
    
  } %>%
    na.omit() %>%
    dplyr::filter(ID %in% .GlobalEnv$included_lines)
  
  names(DF.phenotype)[2] <- 'phenotype'
  
  # Total load
  DF.phenotype <- merge(total_load,
                        DF.phenotype,
                        by.x ='id',
                        by.y='ID') %>%
    dplyr::mutate(id=factor(id, levels=rownames(G)))
  
  # Mutation load at prioritized variants
  cat(trait, "\n")
  print(Sys.time())
  
  # Variables
  X_list <- list()
  
  for (snp_type in setdiff(names(B), "total")) {
    for (effect in names(B[[snp_type]])) {
      for (vep in names(B[[snp_type]][[effect]])) {
        
        permutations <- intersect(as.character(0:n_perm),
                                  names(B[[snp_type]][[effect]][[vep]]))
        
        for (permutation in permutations) {
          for (quantile in names(B[[snp_type]][[effect]][[vep]][[permutation]])) {
            
            DF.quantile <- B[[snp_type]][[effect]][[vep]][[permutation]][[quantile]]
            
            list_name <- paste(snp_type, effect, vep, permutation, quantile, sep=":")
            
            X_list[[list_name]] <- DF.quantile[match(DF.phenotype$id, DF.quantile$id), c("homs", "hets")]
            
          }
        }
      }
    }
  }
  
  y <- DF.phenotype[, "phenotype"]
  
  Cofactor <- model.matrix(~ homs_total.snps + hets_total.snps +
                             homs_total.indels + hets_total.indels +
                             treatment +
                             generation + generation:table,
                           data=DF.phenotype)
  
  Z_list <- list(
    model.matrix(~ id - 1, data=DF.phenotype),
    diag(nrow(DF.phenotype))
  )
  
  if (include_GRM) {
    
    VarList <- list(G=G, E=diag(length(y)))
    
  } else {
    
    VarList <- list(E=diag(length(y)))
    
  }
  
  stopifnot(all(sub("^id", "", colnames(Z_list[[1]])) == rownames(G)))
  
  # Model fitting
  fit_null <- MMEst(Y=y,
                    Cofactor=Cofactor,
                    VarList=VarList,
                    ZList=Z_list,
                    CritVar=1e-5,
                    CritLogLik=1e-5,
                    MaxIter=500)
  
  fit <- MMEst(Y=y,
               X=X_list,
               Cofactor=Cofactor,
               VarList=VarList,
               ZList=Z_list,
               Init=fit_null$NullModel$Sigma2,
               CritVar=1e-5,
               CritLogLik=1e-5,
               MaxIter=500)
  
  model_fits[[trait]] <- fit_null
  
  # Statistical tests
  trait_results <- foreach(fit_name=names(fit), .combine=rbind) %do% {
    
    params <- strsplit(fit_name, ":")[[1]]
    snp_type <- params[1]
    effect <- params[2]
    vep <- params[3]
    permutation <- params[4]
    quantile <- params[5]
    
    DF <- merge(B[[snp_type]][[effect]][[vep]][[permutation]][[quantile]],
                DF.phenotype,
                by="id")
    
    N <- c(sum(DF$homs), sum(DF$hets))
    
    # Output
    out <- NULL
    
    if (all(N > 50)) {
      
      res <- MMEst_summary(fit[[fit_name]])[c("homs", "hets"), ]
      
      if (all(is.finite(res[, "Estimate"]))) {
        
        if (effect == "negative") {
          
          qval <- as.numeric(quantile)
          
        } else {
          
          qval <- 1 - as.numeric(quantile)
          
        }
        
        out <- data.frame(
          snp_type=snp_type,
          effect=effect,
          vep=vep,
          trait=trait,
          genotype=c("hom", "het"),
          permutation=permutation,
          quantile=qval,
          percentile=paste0(qval*100, "%"),
          coef=res[, "Estimate"],
          err=res[, "Std. Error"],
          p.value=res[, "Pr(>|z|)"],
          N=N
        )
        
      }
      
    }
    
    out
    
  }
  
  # Bind to results
  if(!is.null(trait_results)) {
    results <- rbind(results, trait_results) 
  }
  
  # Delete heavy objects
  rm(fit_null, fit, X_list)
  gc()
  
}

results <- dplyr::mutate(results,
                         permutation=factor(permutation,
                                            levels=rev(sort(unique(permutation)))),
                         genotype=factor(genotype, levels=c("hom", "het")))

rownames(results) <- NULL

# Output
saveRDS(model_fits, models_file)
saveRDS(results, results_file)
