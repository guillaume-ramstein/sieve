# Burden tests
# Objective: Test the effect of prioritized variants
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/19/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("/home/ramstein/sieve/WP0/DATA/genotypes/")

# Input
vcf_file <- "snps.combined.vcf.gz"
GDS_file <- "snps.combined.gds"

# Output
vcfR_file <- "snps.combined.vcfR.rds"
output_file <- "snps.combined.info.rds"

variant_file <- "snps.combined.info.M2_variants.rds"
singleton_file <- "snps.combined.info.M2_singletons.rds"
het_file <- "snps.combined.info.M2_heterozygotes.rds"

#--------------------------------------------------------
# Functions
#--------------------------------------------------------
library(tidyverse)
library(MASS)
library(Matrix)
library(foreach)
library(scales)
library(reshape2)
library(vcfR)
library(SNPRelate)

#--------------------------------------------------------
# Data
#--------------------------------------------------------
# vcfR data
if (! file.exists(output_file)) {
  
  # vcfR data
  if (! file.exists(vcfR_file)) {
    
    vcf <- read.vcfR(vcf_file)
    
    saveRDS(vcf, vcfR_file)
    
  } else {
    
    vcf <- readRDS(vcfR_file)
    
  }
  
  # SNP QC info
  out <- vcfR2tidy(vcf, 
                   single_frame=TRUE, 
                   info_fields="AC", 
                   format_fields=c("AD", "DP", "GQ", "GT"),
                   alleles=FALSE,
                   gt_column_prepend="")$dat %>%
    dplyr::select(-ID) %>%
    dplyr::mutate(id=sub("M5_", "", Indiv),
                  generation=ifelse(grepl("M5_", Indiv), "M5", "M2"),
                  snp_name=paste(CHROM, POS, sep="_")) %>%
    dplyr::rename(chromosome=CHROM,
                  position=POS) %>%
    dplyr::select(snp_name, chromosome, position,
                  REF, ALT, 
                  id, generation,
                  AD, DP, GQ, GT)
  
  saveRDS(out, output_file)
  
} else {
  
  out <- readRDS(output_file)
  
}

# GDS file
if (! file.exists(GDS_file)) {
  
  snpgdsVCF2GDS(vcf_file, GDS_file)
  
} 

#--------------------------------------------------------
# Subsets
#--------------------------------------------------------
out$case <- with(out, paste(chromosome, position, id, sep="_"))

# Allele frequency information
geno <- snpgdsOpen(GDS_file)

M2_samples <- snpgdsSummary(geno)$sample.id %>%
  str_subset("^M5_", negate=TRUE)

annot <- snpgdsSNPList(geno, sample.id=M2_samples) %>%
  dplyr::mutate(snp_name=paste(chromosome, position, sep="_"))

ALT_variants <- annot$snp_name[annot$afreq > 0.5]
REF_variants <- annot$snp_name[annot$afreq <= 0.5]

snpgdsClose(geno)

# Only variants at M2
ALT_cases <- with(out[out$snp_name %in% ALT_variants, ],
                  case[generation == "M2" & (! GT %in% c("0/0", "0|0"))]) %>%
  unique()

REF_cases <- with(out[out$snp_name %in% REF_variants, ],
                  case[generation == "M2" & (! GT %in% c("1/1", "1|1"))]) %>%
  unique()

out <- out[out$case %in% c(ALT_cases, REF_cases), ] %>%
  dplyr::arrange(chromosome, position, id)
gc()

saveRDS(out, variant_file)

# Singletons at M2
M2_counts <- table(out[out$generation == "M2", "snp_name"])
singletons <- names(M2_counts)[M2_counts == 1]

out <- out[out$snp_name %in% singletons, ]
gc()

saveRDS(out, singleton_file)

# Only heterozygotes at M2
het_cases <- with(out,
                  case[generation == "M2" & GT %in% c("0/1", "0|1", "1/0", "1|0")]) %>%
  unique()

out <- out[out$case %in% het_cases, ]
gc()

GT <- dcast(out, chromosome + position + id ~ generation, value.var="GT")
GQ <- dcast(out, chromosome + position + id ~ generation, value.var="GQ")

het <- merge(GT,
             GQ,
             by=c("chromosome", "position", "id"),
             suffixes=c(".GT", ".GQ"))

saveRDS(het, het_file)

