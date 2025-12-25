# Mutational loads
# Objective: Process GDS file and compute mutational loads
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/18/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("/home/ramstein/sieve/WP0/DATA")

# Input
VCF_file <- "genotypes/snps.combined.vcf.gz"
GDS_file <- "genotypes/snps.combined.gds"

QC_file <- "QC.rds"

snpInfo_file <- "annot.filtered.rds"
GQ_file <- "genotypes/snps.combined.info.M2_heterozygotes.rds"

annot_file <- "vep.rds"

centromere_locations <- c(
  "Bd1"=37550000,
  "Bd2"=29150000,
  "Bd3"=25200000,
  "Bd4"=20730000,
  "Bd5"=7440000
)

# Filtering data
GQ_threshold <- 20

# Output
output_dir <- "depletion_tests/"
dir.create(output_dir, showWarnings=FALSE)
depletion_file <- paste0(output_dir, "D.rds")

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

#-------------------------------------------------
# Data
#-------------------------------------------------
# SNP annotation at singletons
annot <- readRDS(annot_file)
snps <- unique(annot$snp.id)

# GDS file
if (! file.exists(GDS_file)) {
  
  snpgdsVCF2GDS(VCF_file, GDS_file)
  
}

geno <- snpgdsOpen(GDS_file)

# Subsets of samples
QC <- readRDS(QC_file)

M2_samples <- QC$line[QC$selected & is.finite(QC$m_M5)]
M5_samples <- paste0("M5_", M2_samples)
all_samples <- c(M2_samples, M5_samples)

# M2 genotypes
M2_list <- snpgdsGetGeno(geno,
                         sample.id=M2_samples,
                         snp.id=snps,
                         with.id=TRUE)

M2 <- 2 - M2_list$genotype
rownames(M2) <- M2_list$sample.id
colnames(M2) <- M2_list$snp.id

rm(M2_list)
gc()

# M5 genotypes
M5_list <- snpgdsGetGeno(geno,
                         sample.id=M5_samples,
                         snp.id=snps,
                         with.id=TRUE)

M5 <- 2 - M5_list$genotype
rownames(M5) <- sub("M5_", "", M5_list$sample.id)
colnames(M5) <- M5_list$snp.id

rm(M5_list)
gc()

# SNP information
stopifnot(all(rownames(M2) == rownames(M5)) & all(colnames(M2) == colnames(M5)))

snp_info <- snpgdsSNPList(geno) %>%
  dplyr::mutate(snp.id=as.character(snp.id))

snp_info <- snp_info[match(colnames(M2), snp_info$snp.id), ]

snpgdsClose(geno)

#-------------------------------------------------
# Data about fixation of heterozygotes
#-------------------------------------------------
# Purging information at heterozygous singletons
is_heterozygous <- M2 == 1
i <- row(M2)[is_heterozygous]
j <- col(M2)[is_heterozygous]

D <- data.frame(
  id=rownames(M2)[i],
  snp.id=colnames(M2)[j],
  chromosome=snp_info$chromosome[j],
  position=snp_info$position[j],
  allele=snp_info$allele[j],
  M2=M2[is_heterozygous],
  M5=M5[is_heterozygous]
) %>% 
  dplyr::mutate(snp_name=paste0(chromosome, "_", position),
                treatment=substr(id, 1, 1),
                GC_transition=allele %in% c("C/T", "G/A")) %>% 
  dplyr::filter(treatment != "C" & M5 != 1 & GC_transition) %>%
  dplyr::mutate(ALT_fixed=(M5 == 2))

# GQ at heterozygotes
snp_info <- readRDS(snpInfo_file)

GQ <- readRDS(GQ_file) %>% 
  dplyr::mutate(snp_name=paste0(chromosome, "_", position)) %>% 
  dplyr::filter(M2.GQ >= .GlobalEnv$GQ_threshold,
                M5.GQ >= .GlobalEnv$GQ_threshold,
                snp_name %in% .GlobalEnv$snp_info$snp_name)

D <- merge(D, GQ, by=c("chromosome", "position", "snp_name", "id"))

# Chromosome arm loads
D$arm <- NA
D$distance_to_centromere <- NA

for (chromosome in unique(D$chromosome)) {
  
  centromere_location <- centromere_locations[chromosome]
  in_chromosome <- D$chromosome == chromosome
  
  # Distance to centrome
  D[in_chromosome, "distance_to_centromere"] <- abs(D[in_chromosome, "position"] - centromere_location)
  
  # Chromosome arm
  below <- in_chromosome & D$position <= centromere_location
  above <- in_chromosome & D$position > centromere_location
  
  D[below, "arm"] <- paste0(chromosome, "a")
  D[above, "arm"] <- paste0(chromosome, "b")
  
}

load_DF <- with(D, table(arm, id)) %>%
  reshape2::melt(value.name="load") %>%
  dplyr::mutate_if(is.factor, as.character)

D <- merge(D, load_DF, by=c("arm", "id"))

# Output
saveRDS(D, depletion_file)
