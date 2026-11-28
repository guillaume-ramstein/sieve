# Format genotypes (indels)
# Objective: Format VCF data into GDS and RDS files (indels)
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/19/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("/home/ramstein/sieve/WP0/DATA/genotypes/")

prefix <- "indels.combined"

# Input
vcf_file <- paste0(prefix, ".vcf.gz")

# Output
vcfR_file <- paste0(prefix, ".vcfR.rds")
output_file <- paste0(prefix, ".info.rds")

variant_file <- paste0(prefix, ".info.M2_variants.rds")
singleton_file <- paste0(prefix, ".info.M2_singletons.rds")
het_file <- paste0(prefix, ".M2_heterozygotes.rds")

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

n_ref_alleles <- function(GT) {
  dplyr::case_when(
    GT %in% c("0/0", "0|0")                     ~ 2L,
    GT %in% c("0/1", "0|1", "1/0", "1|0")       ~ 1L,
    GT %in% c("1/1", "1|1")                     ~ 0L,
    TRUE                                        ~ NA_integer_
  )
}

HOM_REF <- c("0/0", "0|0")
HET     <- c("0/1", "0|1", "1/0", "1|0")
HOM_ALT <- c("1/1", "1|1")

#--------------------------------------------------------
# Data
#--------------------------------------------------------
if (! file.exists(output_file)) {
  
  # vcfR data
  if (! file.exists(vcfR_file)) {
    
    vcf <- read.vcfR(vcf_file)
    
    saveRDS(vcf, vcfR_file)
    
  } else {
    
    vcf <- readRDS(vcfR_file)
    
  }
  
  # Indel QC info
  out <- vcfR2tidy(vcf,
                   single_frame=TRUE,
                   info_fields="AC",
                   format_fields=c("AD", "DP", "GQ", "GT"),
                   alleles=FALSE,
                   gt_column_prepend="")$dat %>%
    dplyr::select(-ID) %>%
    dplyr::mutate(id=sub("^M5_", "", Indiv),
                  generation=ifelse(grepl("^M5_", Indiv), "M5", "M2"),
                  variant_id=paste(CHROM, as.integer(POS), REF, ALT, sep="_"),
                  indel_length=nchar(ALT) - nchar(REF),
                  indel_class=dplyr::case_when(
                    indel_length == 0      ~ "none",
                    indel_length %% 3 != 0 ~ "non_multiple_of_3",
                    TRUE                   ~ "multiple_of_3")
                  ) %>%
    dplyr::rename(chromosome=CHROM,
                  position=POS) %>%
    dplyr::select(variant_id, chromosome, position,
                  REF, ALT, indel_length, indel_class,
                  id, generation,
                  AD, DP, GQ, GT)
  
  stopifnot(!any(grepl(",", out$ALT)))
  
  saveRDS(out, output_file)
  
} else {
  
  out <- readRDS(output_file)
  
}

# Sanity check: the key must be unique within an individual and generation.
stopifnot(anyDuplicated(out[, c("variant_id", "id", "generation")]) == 0L)

#--------------------------------------------------------
# Subsets
#--------------------------------------------------------
out$case <- with(out, paste(variant_id, id, sep="_"))

# Allele frequency information
annot <- out %>%
  dplyr::filter(generation == "M2") %>%
  dplyr::mutate(n_ref=n_ref_alleles(GT)) %>%
  dplyr::group_by(variant_id) %>%
  dplyr::summarise(n_called=sum(!is.na(n_ref)),
                   ref_freq=ifelse(n_called > 0,
                                   sum(n_ref, na.rm=TRUE) / (2 * n_called),
                                   NA_real_),
                   .groups="drop")

ALT_variants <- annot$variant_id[!is.na(annot$ref_freq) & annot$ref_freq > 0.5]
REF_variants <- annot$variant_id[!is.na(annot$ref_freq) & annot$ref_freq <= 0.5]

cat("variants with ALT = minor (as expected):", length(ALT_variants), "\n")
cat("variants with REF = minor:", length(REF_variants), "\n")

# Only variants at M2
CALLED <- function(gt) !is.na(gt) & !gt %in% c("./.", ".|.", ".", "")

ALT_cases <- with(out[out$variant_id %in% ALT_variants, ],
                  case[generation == "M2" & CALLED(GT) & (! GT %in% HOM_REF)]) %>%
  unique()

REF_cases <- with(out[out$variant_id %in% REF_variants, ],
                  case[generation == "M2" & CALLED(GT) & (! GT %in% HOM_ALT)]) %>%
  unique()

out <- out[out$case %in% c(ALT_cases, REF_cases), ] %>%
  dplyr::arrange(chromosome, position, REF, ALT, id)
gc()

saveRDS(out, variant_file)

# Singletons at M2
M2_counts <- table(out[out$generation == "M2", "variant_id"])
singletons <- names(M2_counts)[M2_counts == 1]

out <- out[out$variant_id %in% singletons, ]
gc()

saveRDS(out, singleton_file)

cat("M2 singleton indels:", length(singletons), "\n")
print(table(out$indel_class[out$generation == "M2"]))
print(table(cut(out$indel_length[out$generation == "M2"],
                breaks=c(-Inf, -10, -5, -2, -1, 1, 2, 5, 10, Inf))))

# Only heterozygotes at M2
het_cases <- with(out,
                  case[generation == "M2" & GT %in% HET]) %>%
  unique()

out <- out[out$case %in% het_cases, ]
gc()


het <- data.table::setDT(out) %>%
  data.table::dcast(variant_id + chromosome + position + REF + ALT +
                      indel_length + indel_class + id ~ generation,
                    value.var=c("GT", "GQ", "DP", "AD"), sep=".") %>%
  as.data.frame()

saveRDS(het, het_file)
