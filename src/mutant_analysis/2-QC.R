# QC
# Objective: Select high-quality SNPs and reliable samples
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/18/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("/home/ramstein/sieve/WP0/DATA")

prefix <- "genotypes/snps.combined"

# Input
VCF_file <- paste0(prefix, ".vcf.gz")
GDS_file <- paste0(prefix, ".gds")
info_file <- paste0(prefix, ".info.M2_singletons.rds")

missingness_ceiling <- 0.05

GQ_threshold <- 20
DP_threshold <- 6
DP_ceiling <- 80
AD_threshold <- 2

batch_info <- rbind(
  data.frame(batch=1,
             ID=c(paste0("M", sprintf("%04d", 1:452)),
                  paste0("C", sprintf("%02d", 1:24)))),
  data.frame(batch=2,
             ID=c(paste0("M", sprintf("%04d", 453:904)),
                  paste0("C", sprintf("%02d", 25:48)))),
  data.frame(batch=3,
             ID=c(paste0("M", sprintf("%04d", 905:1356)),
                  paste0("C", sprintf("%02d", 49:72)))),
  data.frame(batch=4,
             ID=c(paste0("M", sprintf("%04d", 1357:1808)),
                  paste0("C", sprintf("%02d", 73:96))))
)

# Output
annot_file <- "annot.rds"
annot.filtered_file <- "annot.filtered.rds"

GRM_file <- "GRM.rds"

QC_file <- "QC.rds"

X.M2_file <- "genotypes/M2_genotypes.rds"

#-------------------------------------------------
# Functions
#-------------------------------------------------
library(tidyverse)
library(MASS)
library(Matrix)

library(data.table)
library(foreach)

library(SNPRelate)

mode_impute <- function(m) {
  
  for (j in seq_len(ncol(m))) {
    
    na_j <- is.na(m[, j])
    
    if (!any(na_j)) next
    
    tab <- tabulate(m[!na_j, j] + 1L, nbins = 3L) 
    
    m[na_j, j] <- if (sum(tab) == 0L) 2L else which.max(tab) - 1L
    
  }
  
  return(m)
  
}

HOM_REF <- c("0/0", "0|0")
HET     <- c("0/1", "0|1", "1/0", "1|0")
HOM_ALT <- c("1/1", "1|1")

#-------------------------------------------------
# Genotypic data
#-------------------------------------------------
# GDS file
if (! file.exists(GDS_file)) {
  
  snpgdsVCF2GDS(VCF_file, GDS_file)
  
}

geno <- snpgdsOpen(GDS_file)

# Subsets of samples and SNPs
M2_samples <- snpgdsSummary(geno)$sample.id %>%
  str_subset("^M5_", negate=TRUE)

M2_map <- snpgdsSNPRateFreq(geno, sample.id=M2_samples)

gds_ids <- read.gdsn(index.gdsn(geno, "snp.id"))
snps <- as.character(gds_ids)[which(M2_map$MissingRate <= missingness_ceiling)]

# Genotypic data
X.M2_list <- snpgdsGetGeno(geno,
                           sample.id=M2_samples,
                           snp.id=snps,
                           with.id=TRUE)

X.M2_full <- 2 - X.M2_list$genotype
rownames(X.M2_full) <- X.M2_list$sample.id
colnames(X.M2_full) <- X.M2_list$snp.id

annot_full <- snpgdsSNPList(geno, sample.id=M2_samples) %>%
  dplyr::mutate(snp.id=as.character(snp.id))
annot_full <- annot_full[match(snps, annot_full$snp.id), ]

stopifnot(identical(as.character(annot_full$snp.id), colnames(X.M2_full)))

# Genotypic data at singletons
min_called <- nrow(X.M2_full) * (1 - missingness_ceiling)

n_called  <- colSums(!is.na(X.M2_full))
major     <- pmax(colSums(X.M2_full == 0, na.rm=TRUE),
                  colSums(X.M2_full == 2, na.rm=TRUE))
is_singleton <- major == (n_called - 1) & n_called >= min_called

X.M2 <- X.M2_full[, is_singleton, drop=FALSE]

# SNP annotation at singletons
SNP_annot <- annot_full[is_singleton, ]

alleles <- do.call(rbind, strsplit(SNP_annot$allele, "/"))
SNP_annot$REF <- alleles[, 1]
SNP_annot$ALT <- alleles[, 2]

SNP_info <- readRDS(info_file) %>%
  dplyr::filter(generation == "M2")

snps <- SNP_annot$snp.id
SNP_annot <- merge(SNP_annot,
                   SNP_info,
                   sort=FALSE,
                   by=c("chromosome", "position", "REF", "ALT"))

SNP_annot <- SNP_annot[match(snps, SNP_annot$snp.id), ]

stopifnot(identical(SNP_annot$snp.id, snps),
          identical(SNP_annot$snp.id, colnames(X.M2)))

# Depth information
stopifnot(!any(is.na(SNP_annot$AD)),
          all(lengths(strsplit(SNP_annot$AD, ",")) == 2))

AD_split <- do.call(rbind, strsplit(SNP_annot$AD, ","))
class(AD_split) <- "integer"

SNP_annot$min_AD <- apply(AD_split, 1, min)
SNP_annot$variant_DP <- apply(AD_split, 1, sum)

saveRDS(SNP_annot, annot_file)

# Filtering singletons by genotype quality and variant type
quality_passed <- SNP_annot$GQ >= GQ_threshold & 
  SNP_annot$variant_DP >= DP_threshold & 
  SNP_annot$DP < DP_ceiling &
  (SNP_annot$GT %in% c(HOM_ALT, HOM_REF) | (SNP_annot$GT %in% HET & SNP_annot$min_AD >= AD_threshold))

frequency_passed <- SNP_annot$afreq > 0.5

transition_passed <- SNP_annot$allele %in% c("C/T", "G/A")

filtered <- which(quality_passed & frequency_passed & transition_passed)

X.M2 <- X.M2[, filtered, drop = FALSE]
X.M2 <- mode_impute(X.M2)

SNP_annot <- SNP_annot[filtered, ]

#-------------------------------------------------
# Selecting samples
#-------------------------------------------------
# Sample information
geno_summary <- snpgdsSummary(geno)

sample_info <- data.frame(
  ID=geno_summary$sample.id,
  generation=ifelse(grepl("M5_", geno_summary$sample.id), "M5", "M2"),
  line=sub("M5_", "", geno_summary$sample.id)
)

M2_samples <- with(sample_info, ID[generation == "M2"])
M5_samples <- intersect(paste0("M5_", M2_samples),
                        with(sample_info, ID[generation == "M5"]))

# Genotype matrix
samples <- c(M2_samples, M5_samples)

gds_ids <- read.gdsn(index.gdsn(geno, "snp.id"))
snps <- as.character(gds_ids)[as.character(gds_ids) %in% SNP_annot$snp.id]

X_map <- snpgdsSNPRateFreq(geno,
                           sample.id=samples,
                           snp.id=snps)

keep  <- X_map$MissingRate <= missingness_ceiling
selected_snps <- snps[keep]
REF_is_major  <- X_map$AlleleFreq[keep] > 0.5

X_list <- snpgdsGetGeno(geno,
                        sample.id=samples,
                        snp.id=selected_snps,
                        with.id=TRUE)

stopifnot(identical(as.character(X_list$snp.id), selected_snps))

X <- X_list$genotype
X[, REF_is_major] <- 2 - X[, REF_is_major] # polarize by counting minor allele

rownames(X) <- X_list$sample.id
colnames(X) <- X_list$snp.id

rm(X_list)
gc()

# Genomic relationships based on all variants
GRM_list <- snpgdsGRM(geno,
                      sample.id=rownames(X),
                      method="EIGMIX",
                      missing.rate=missingness_ceiling,
                      autosome.only=FALSE)

GRM <- GRM_list$grm
rownames(GRM) <- colnames(GRM) <- GRM_list$sample.id

# Genome-wide relationships between lines
G_lines <- GRM
diag(G_lines) <- -Inf

selected_lines <- with(sample_info,
                       intersect(line[generation == "M2"],
                                 line[generation == "M5"]))

for (selected_line in selected_lines) {
  G_lines[selected_line, paste0("M5_", selected_line)] <- -Inf
  G_lines[paste0("M5_", selected_line), selected_line] <- -Inf
}

G.max <- list()
G.max$M2 <- apply(G_lines[M2_samples, M2_samples], 1, max)
G.max$across <- apply(G_lines[selected_lines, paste0("M5_", selected_lines)], 1, max)
G.max$M5 <- setNames(apply(G_lines[M5_samples, M5_samples], 1, max),
                     sub("^M5_", "", M5_samples))

# Concordance of singletons in M5
Z <- mode_impute(X) > 0
class(Z) <- "numeric"

denom <- rowSums(Z[M5_samples, ])
stopifnot(all(denom > 0))

K <- lapply(list("across"=selected_lines,
                 "M5"=paste0("M5_", selected_lines)),
            function(test_samples) {
              
              out <- tcrossprod(Z[test_samples, ], Z[M5_samples, ] / denom)
              rownames(out) <- sub("^M5_", "", rownames(out))
              colnames(out) <- sub("^M5_", "", colnames(out))
              
              out <- out[selected_lines, selected_lines]
              
              return(out)
              
            })

K.max <- lapply(K, function(mat) {
  diag(mat) <- -Inf
  apply(mat, 2, max)
})

# QC
QC <- foreach(ID = M2_samples, .combine = rbind) %do% {
  
  M2 <- X[ID, ]
  M5 <- if (paste0("M5_", ID) %in% rownames(X)) X[paste0("M5_", ID), ] else rep(NA_real_, ncol(X))
  
  ref_idx <- which(M2 == 0)
  het_idx <- which(M2 == 1)
  hom_idx <- which(M2 == 2)
  
  data.frame(batch=batch_info$batch[match(ID, batch_info$ID)],
             line=ID,
             trt=substr(ID, 1, 1),
             m_M2=sum(M2 > 0, na.rm = TRUE),
             m_M5=sum(M5 > 0, na.rm = TRUE),
             hom=length(hom_idx),
             het=length(het_idx),
             n_het_paired=sum(!is.na(M5[het_idx])),
             n_hom_paired=sum(!is.na(M5[hom_idx])),
             fixed0=sum(M5[het_idx] == 0, na.rm = TRUE),
             fixed2=sum(M5[het_idx] == 2, na.rm = TRUE),
             homozygosity=mean(M5[het_idx] != 1, na.rm = TRUE),
             transmission_rate=mean(M5[hom_idx] == 2, na.rm = TRUE),
             new=sum(M5[ref_idx] > 0, na.rm = TRUE))
} %>%
  mutate(segregation_ratio=fixed2/fixed0)

QC$K.across <- diag(K$across)[QC$line]

#--------------------------------------------------------
# Discarding lines
#--------------------------------------------------------
# Outcrossing lines
related_lines <- Reduce(union, list(
  names(G.max$M2)[G.max$M2 > 0.1],
  names(G.max$across)[G.max$across > 0.1],
  names(G.max$M5)[G.max$M5 > 0.1],
  names(K.max$across)[K.max$across > 0.01],
  names(K.max$M5)[K.max$M5 > 0.01]
))

outcrossing <- QC$line[which(QC$line %in% related_lines & QC$trt == "M")]

# Discordant lines
discordant_lines <- Reduce(union, list(
  QC$line[QC$K.across < 0.90],
  QC$line[QC$transmission_rate < 0.95]
))

discordant <- QC$line[which(QC$line %in% discordant_lines & QC$trt == "M")]

# Outliers for number of de novo mutations
z_score <- scale(log(QC$new),
                 center=median(log(QC$new), na.rm=TRUE),
                 scale=mad(log(QC$new), na.rm=TRUE))
p_value <- pnorm(z_score, lower.tail=FALSE)

outlier <- QC$line[which(p_value < 0.05/nrow(QC))]

# Selected lines
discarded_lines <- unique(c(outcrossing, discordant, outlier))
QC$selected <- ! QC$line %in% discarded_lines

#--------------------------------------------------------
# Output
#--------------------------------------------------------
# SNP annotations
saveRDS(SNP_annot, annot.filtered_file)

# Singleton genotypes
saveRDS(X.M2, X.M2_file)

# Genomic relationships
saveRDS(GRM_list, GRM_file)

# QC file
saveRDS(QC, QC_file)
