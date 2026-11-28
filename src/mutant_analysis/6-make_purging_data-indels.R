# Mutational loads
# Objective: Process GDS file and compute mutational loads
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/18/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("/home/ramstein/sieve/WP0/DATA")

# Input
GDS_file <- "genotypes/indels.combined.gds"

QC_file <- "QC.rds"

snpInfo_file <- "indels.annot.filtered.rds"
GQ_file <- "genotypes/indels.combined.M2_heterozygotes.rds"

annot_file <- "indels.vep.rds"

# Filtering data
GQ_threshold <- 20
DP_threshold <- 6

# Output
output_dir <- "depletion_tests/"
dir.create(output_dir, showWarnings=FALSE)

load_file <- paste0(output_dir, "indels.arm_loads.rds")

depletion_file <- paste0(output_dir, "indels.D.rds")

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

centromere_locations <- c(
  "Bd1"=37550000,
  "Bd2"=29150000,
  "Bd3"=25200000,
  "Bd4"=20730000,
  "Bd5"=7440000
)

HOM <- c("0/0", "0|0", "1/1", "1|1")

#-------------------------------------------------
# Data
#-------------------------------------------------
# SNP annotation at singletons
annot <- readRDS(annot_file)
snps <- unique(annot$snp.id)

# Genotypic data
geno <- snpgdsOpen(GDS_file)

existing_samples <- snpgdsSummary(geno)$sample.id

# Subsets of samples
QC <- readRDS(QC_file)

selected_lines <- QC$line[QC$selected]
M2_exists <- selected_lines %in% existing_samples
M5_exists <- paste0("M5_", selected_lines) %in% existing_samples

M2_samples <- selected_lines[M2_exists & M5_exists]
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
snp_list <- snpgdsSNPList(geno) %>%
  dplyr::mutate(snp.id=as.character(snp.id))

snp_list <- snp_list[match(colnames(M2), snp_list$snp.id), ]

alleles <- strsplit(snp_list$allele, "/", fixed=TRUE)
stopifnot(all(lengths(alleles) == 2))
alleles <- do.call(rbind, alleles)

snp_list$REF <- alleles[, 1]
snp_list$ALT <- alleles[, 2]

snpgdsClose(geno)

stopifnot(identical(rownames(M2), rownames(M5)),
          identical(colnames(M2), colnames(M5)),
          identical(snp_list$snp.id, colnames(M2)))

#-------------------------------------------------
# Data about fixation of heterozygotes
#-------------------------------------------------
# Purging information at heterozygous singletons
is_heterozygous <- !is.na(M2) & M2 == 1
i <- row(M2)[is_heterozygous]
j <- col(M2)[is_heterozygous]

D <- data.frame(
  id=rownames(M2)[i],
  snp.id=colnames(M2)[j],
  chromosome=snp_list$chromosome[j],
  position=snp_list$position[j],
  allele=snp_list$allele[j],
  REF=snp_list$REF[j],
  ALT=snp_list$ALT[j],
  M2=M2[is_heterozygous],
  M5=M5[is_heterozygous]
) %>% 
  dplyr::mutate(variant_id=paste(chromosome, as.integer(position), REF, ALT, sep="_"),
                treatment=substr(id, 1, 1)) %>% 
  dplyr::filter(treatment != "C") %>%
  dplyr::mutate(ALT_fixed=dplyr::case_when(M5 == 2 ~ TRUE,
                                           M5 == 0 ~ FALSE,
                                           TRUE    ~ NA))

# Chromosome arm loads
D$arm <- NA
D$distance_to_centromere <- NA

stopifnot(all(unique(D$chromosome) %in% names(centromere_locations)))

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

# Genotypes at M5
filtered_snp_info <- readRDS(snpInfo_file)

GQ <- readRDS(GQ_file) %>% 
  dplyr::filter(GT.M5 %in% .GlobalEnv$HOM,
                GQ.M5 >= .GlobalEnv$GQ_threshold,
                DP.M5 >= .GlobalEnv$DP_threshold, 
                variant_id %in% .GlobalEnv$filtered_snp_info$variant_id)

D <- merge(D, GQ, by=c("chromosome", "position", "variant_id", "REF", "ALT", "id"))

stopifnot(!anyNA(D$ALT_fixed), all(D$M5 %in% c(0, 2)))

# Output
saveRDS(load_DF, load_file)

saveRDS(D, depletion_file)
